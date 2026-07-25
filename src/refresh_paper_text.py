"""Re-run extract_sections.find_section() against already-cached XML for
every paper in gold.db, and update papers.paragraph_text where the text
changed.

Exists because extract_sections.py's table handling improved (referenced
tables are now inlined as markdown instead of a bare "see Table N"
pointer) after gold.db's 100 entries were already sampled/curated.
paragraph_text is a read-only evidence field populated at sampling time,
never hand-edited -- refreshing it is safe and doesn't touch entries/
components/flags. Also rewrites data/derived/sections/{pmcid}.txt to match,
since that's extract_sections.py's own on-disk output and sample_gold.py's
source of truth for future --append runs.

Usage:
    uv run src/refresh_paper_text.py            # apply
    uv run src/refresh_paper_text.py --dry-run   # just report what would change
"""

import argparse
import shutil
import sqlite3
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import extract_sections as es

DB = Path("data/derived/gold.db")
CACHE = Path(".cache_fulltext")
SECTIONS_DIR = Path("data/derived/sections")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DB)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    conn = sqlite3.connect(args.db)
    conn.row_factory = sqlite3.Row
    papers = conn.execute(
        "SELECT paper_id, pmcid, doi, year, paragraph_text FROM papers ORDER BY paper_id"
    ).fetchall()

    changed = []
    unchanged = []
    failed = []

    for p in papers:
        xml_path = CACHE / f"{p['pmcid']}.xml"
        if not xml_path.exists():
            failed.append((p["pmcid"], "no cached XML"))
            continue
        try:
            root = ET.fromstring(xml_path.read_text())
        except ET.ParseError as exc:
            failed.append((p["pmcid"], f"parse error: {exc}"))
            continue

        status, sec_title, paras = es.find_section(root)
        if not paras:
            failed.append((p["pmcid"], f"find_section returned no paragraphs (status={status})"))
            continue

        new_text = "\n\n".join(paras)
        old_text = p["paragraph_text"] or ""

        if new_text != old_text:
            changed.append((p["paper_id"], p["pmcid"], p["doi"], status, sec_title, new_text))
        else:
            unchanged.append(p["pmcid"])

    print(f"{len(papers)} papers checked")
    print(f"  changed:   {len(changed)}")
    print(f"  unchanged: {len(unchanged)}")
    print(f"  failed:    {len(failed)}")
    for pmcid, reason in failed:
        print(f"    ! {pmcid}: {reason}")

    if not changed:
        print("\nnothing to update.")
        return

    print("\nchanged papers:")
    for paper_id, pmcid, doi, status, sec_title, new_text in changed:
        added = "table content now inlined" if "```" in new_text or "|" in new_text else "text changed"
        print(f"  paper {paper_id:3d} {pmcid}  {doi}  ({added})")

    if args.dry_run:
        print("\n--dry-run: no changes written.")
        return

    backup = args.db.with_suffix(".bak")
    shutil.copy(args.db, backup)
    print(f"\nbacked up {args.db} -> {backup}")

    SECTIONS_DIR.mkdir(parents=True, exist_ok=True)
    for paper_id, pmcid, doi, status, sec_title, new_text in changed:
        conn.execute(
            "UPDATE papers SET paragraph_text=?, section_status=?, section_title=? WHERE paper_id=?",
            (new_text, status, sec_title, paper_id),
        )
        year = conn.execute("SELECT year FROM papers WHERE paper_id=?", (paper_id,)).fetchone()[0]
        out = SECTIONS_DIR / f"{pmcid}.txt"
        out.write_text(f"# {pmcid}  doi:{doi}  {year}\n# section: {sec_title}   [{status}]\n\n{new_text}\n")

    conn.commit()
    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    conn.close()
    print(f"\nupdated {len(changed)} papers.paragraph_text rows and rewrote their sections/*.txt files.")


if __name__ == "__main__":
    main()
