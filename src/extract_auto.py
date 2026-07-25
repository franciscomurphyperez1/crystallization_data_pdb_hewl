#!/usr/bin/env python3
"""
extract_auto.py -- stage 5: automatic paper-side crystallization extractor.

There is no ANTHROPIC_API_KEY in this environment, so this script does not
call an LLM itself. It has two jobs instead:

  prompts   build one self-contained extraction prompt per entry (title +
            paper paragraph_text, now with tables inlined via
            extract_sections.table_as_text() + anchor_text for multi-
            structure disambiguation + the extraction rules) and write it
            to a file. Actual extraction happens by dispatching each prompt
            file to a fresh Claude Code Agent subagent with no tool access
            beyond reading its own prompt file -- same protocol proven on
            the 100-entry gold-set evaluation (91.7% pilot recall on
            components, 82.6% full-run once scorer synonym gaps and the
            table-inlining fix are accounted for -- see
            data/derived/score_auto_extract_*.md).

            Concentration values are OUT OF SCOPE, on purpose. The 100-entry
            evaluation's real misses (8WZR, 9RV6, 7BHK/L/M/N) all traced to
            the same thing: batch-mixing pre-/post-mix dilution math that
            genuinely can't be resolved from the paper's text alone, and
            checking pdbx_details didn't reliably settle it either --
            CLAUDE.md's own rule 7 already documents this varying paper to
            paper. This extractor reports only which chemicals were
            present, in what role, at what stage -- not how much. That's
            also the only thing the actual downstream use (a Bnet-vs-
            category boxplot, and stage 4's heavy-atom-presence comparison)
            needs.

  ingest    load the JSON files those subagents write back into
            data/derived/auto_extract.db.

The candidate population is the same "usable paper text" bar
sample_gold.py uses (status in cryst_sec/methods_filtered AND has_conc) --
not all 1320 entries. Run `prompts` with no --entries filter to see the
current count; the rest of the 1320 corpus has no extractable text and is
skipped, not guessed.

Usage:
    uv run src/extract_auto.py prompts
    uv run src/extract_auto.py prompts --entries 9ORV,9ORW --outdir /tmp/x
    uv run src/extract_auto.py ingest --results-dir /tmp/x/results
    uv run src/extract_auto.py ingest --results-dir /tmp/x/results --dry-run
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from sample_gold import (
    anchor_text_for,
    build_population,
    clean,
    load_anchors,
    load_hewl_entries,
    load_manifest,
    read_paragraph,
)

DB = Path("data/derived/auto_extract.db")
ENTRIES_JSON = Path("data/raw/hewl_entries.json")
MANIFEST = Path("data/derived/sections_manifest.csv")
ANCHORS = Path("data/derived/entry_anchors.csv")
SECTIONS_DIR = Path("data/derived/sections")
PROMPTS_DIR = Path("data/derived/auto_extract/prompts")

VALID_ROLES = {"buffer", "precipitant", "ligand", "additive",
               "cryoprotectant", "scavenger", "ligand_solvent"}
VALID_REPORTED_AS = {"drop", "mother_liquor", "protein_stock",
                      "harvesting", "cryo_soak", "ligand_soak", "unspecified"}

RULES = """
You are extracting crystallization-condition data from a paper's Methods
text, for hen egg-white lysozyme (HEWL). Concentration values are
DELIBERATELY OUT OF SCOPE -- do not report conc_low/conc_high/units for
anything. Batch-mixing pre-/post-mix dilution math turned out to be
genuinely unresolvable from text alone in a meaningful fraction of cases
(the paper's own wording is often ambiguous about whether a stated
composition is a pre-mix stock or the final reported value), so this
extractor reports only WHICH chemicals were present, in what ROLE, and at
WHAT STAGE -- not how much. Follow these rules exactly:

1. CURATED MEANS PAPER-ONLY. Only extract what THIS paper's text states a
   component was present. If the paper doesn't mention a component at all,
   leave it out entirely -- do not fill gaps from general knowledge, from
   what the PDB entry might typically look like, or from what similar
   papers usually say. A citation like "as described previously (ref)" or
   "following the method of X" does NOT count as this paper stating it --
   if the component isn't named in THIS paper's own text, leave it out.

2. EVERY COMPONENT NEEDS THE SENTENCE IT CAME FROM. Include an "evidence"
   field with the verbatim sentence (or close paraphrase) that names this
   component.

3. IDENTITY: use the name as the paper writes it for name_raw. If you
   recognize a buffer family (acetate, citrate, phosphate, HEPES, Tris,
   MES, etc.), also set "system" to that family name; leave it blank if
   unsure. Polydisperse polymers (PEG, Jeffamine, etc.) get a "polymer_mw"
   field with the nominal molecular weight number if stated (e.g. "PEG
   6000" -> polymer_mw="6000") -- polymers never get a resolved identity
   beyond this, that's fine, don't flag it as a problem.

4. STAGE MATTERS FOR PRESENCE, NOT JUST GROWTH. A crystal's chemistry
   reflects every solution it spent meaningful time in -- growth AND any
   later soak/harvesting/cryo step, each is its own component row via
   reported_as, even for the same chemical at more than one stage (e.g. a
   buffer present at growth and again in a later soak). A brief cryo-dip
   (seconds to a couple minutes) still counts as presence -- record it,
   just tag it reported_as="cryo_soak" rather than folding it into the
   growth-stage row.

5. reported_as must be one of: drop, mother_liquor, protein_stock,
   harvesting, cryo_soak, ligand_soak, unspecified. Never "reservoir" --
   a crystal is never physically in the reservoir, only the drop/mother
   liquor that equilibrates toward it. For a straightforward vapor-
   diffusion setup with no separate stage described, use "drop".

6. role must be one of: buffer, precipitant, cryoprotectant, ligand,
   additive, scavenger, ligand_solvent.

7. If the paper states a pH value for the crystallization/growth
   condition, include it as top-level "ph". If not stated, omit it
   (do not guess or default it). If more than one pH is stated for
   different stages (e.g. protein-stock pH vs. a later soak pH), prefer
   the pH of the LAST stage the crystal had meaningful time in, same
   reasoning as rule 4.

8. If the paper genuinely does not describe HEWL crystallization
   conditions AT ALL (e.g. it's actually about a different protein, or
   the methods text is entirely about something else), return an empty
   "components" list and explain why in a top-level "note" field. Do NOT
   invent components to avoid an empty answer.

9. If an "ANCHOR TEXT" section is given below, it contains sentences or
   table cells specifically about THIS entry_id, pulled from anywhere in
   the paper (not just the Methods section) -- use it to figure out which
   of several structures/conditions in the paper belongs to this specific
   entry when the paper describes more than one.

Output ONLY a JSON object with this exact shape, no other text:
{
  "entry_id": "<the entry ID given below>",
  "ph": <number or omit the key>,
  "components": [
    {
      "role": "...", "name_raw": "...", "system": "..." (optional),
      "polymer_mw": "..." (optional), "reported_as": "...",
      "evidence": "..."
    }
  ],
  "note": "..." (optional, only if something is worth flagging)
}
""".strip()

TASK_FOOTER = """
=== TASK ===
Read the paper text above and extract HEWL's crystallization components
per the rules above. Output ONLY the JSON object, nothing else -- no
markdown code fences, no explanation before or after.

IMPORTANT: Do not use any tools -- no file reading, no Bash, no search, no
web access. Answer using ONLY the paper text provided in this prompt. Do
not look for or reference any external database, gold-standard answer key,
or curated dataset -- there is no such file relevant to this task, and
this is testing extraction from the text alone.
""".strip()


def build_prompt(entry_id: str, pdb: dict, paper_row: dict, anchors: dict) -> str:
    title = clean((pdb.get("struct") or {}).get("title"))
    paragraph = read_paragraph(paper_row["txt_path"], SECTIONS_DIR)
    anchor_text = anchor_text_for(entry_id, anchors)

    parts = [
        RULES,
        "\n=== ENTRY ===",
        f"entry_id: {entry_id}",
        f"PDB title: {title}",
    ]
    if anchor_text:
        parts.append("\n=== ANCHOR TEXT (mentions of this specific entry elsewhere in the paper) ===")
        parts.append(anchor_text)
    parts.append(
        f"\n=== PAPER TEXT (paragraph_text, section: {paper_row['sec_title']!r} "
        f"[{paper_row['status']}]) ==="
    )
    parts.append(paragraph)
    parts.append("\n" + TASK_FOOTER)
    return "\n".join(parts)


# --------------------------------------------------------------------------
# prompts
# --------------------------------------------------------------------------

def cmd_prompts(args: argparse.Namespace) -> None:
    manifest = load_manifest(args.manifest)
    population = build_population(manifest)
    hewl = load_hewl_entries(args.entries_json)
    anchors = load_anchors(args.anchors)

    wanted = set(args.entries.split(",")) if args.entries else None

    args.outdir.mkdir(parents=True, exist_ok=True)
    written, skipped_not_usable, skipped_no_pdb = [], [], []

    for entry_id, paper_row in sorted(population.items()):
        if wanted is not None and entry_id not in wanted:
            continue
        pdb = hewl.get(entry_id)
        if pdb is None:
            skipped_no_pdb.append(entry_id)
            continue
        prompt = build_prompt(entry_id, pdb, paper_row, anchors)
        (args.outdir / f"{entry_id}.txt").write_text(prompt)
        written.append(entry_id)

    if wanted is not None:
        for entry_id in wanted - set(population):
            skipped_not_usable.append(entry_id)

    print(f"usable population: {len(population)} entries across "
          f"{len({r['pmcid'] for r in population.values()})} papers")
    print(f"prompts written:   {len(written)} -> {args.outdir}")
    if skipped_no_pdb:
        print(f"skipped (no hewl_entries.json match): {len(skipped_no_pdb)} -> {skipped_no_pdb}")
    if skipped_not_usable:
        print(f"skipped (not in usable population): {len(skipped_not_usable)} -> {skipped_not_usable}")


# --------------------------------------------------------------------------
# ingest
# --------------------------------------------------------------------------

def init_db(db: Path) -> sqlite3.Connection:
    conn = sqlite3.connect(db)
    conn.executescript("""
        PRAGMA foreign_keys = ON;
        CREATE TABLE IF NOT EXISTS entries (
            entry_id      TEXT PRIMARY KEY,
            title         TEXT,
            ph            REAL,
            note          TEXT,
            extracted_at  TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS components (
            component_id  INTEGER PRIMARY KEY AUTOINCREMENT,
            entry_id      TEXT NOT NULL REFERENCES entries(entry_id) ON DELETE CASCADE,
            role          TEXT NOT NULL,
            name_raw      TEXT NOT NULL,
            system        TEXT,
            polymer_mw    TEXT,
            reported_as   TEXT,
            evidence      TEXT,
            source        TEXT NOT NULL DEFAULT 'auto'
        );
        CREATE INDEX IF NOT EXISTS idx_auto_components_entry ON components(entry_id);
    """)
    return conn


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def validate(data: dict) -> list[str]:
    problems = []
    for c in data.get("components", []):
        if c.get("role") not in VALID_ROLES:
            problems.append(f"bad role {c.get('role')!r}")
        if c.get("reported_as") not in VALID_REPORTED_AS:
            problems.append(f"bad reported_as {c.get('reported_as')!r}")
        if not c.get("name_raw"):
            problems.append("missing name_raw")
    return problems


def cmd_ingest(args: argparse.Namespace) -> None:
    files = sorted(args.results_dir.glob("*.json"))
    if not files:
        sys.exit(f"no .json files found in {args.results_dir}")

    conn = None if args.dry_run else init_db(args.db)

    n_ok, n_bad, n_components = 0, 0, 0
    problems_by_entry: dict[str, list[str]] = {}

    for f in files:
        entry_id = f.stem
        try:
            data = json.loads(f.read_text())
        except json.JSONDecodeError as exc:
            problems_by_entry[entry_id] = [f"JSON parse error: {exc}"]
            n_bad += 1
            continue

        problems = validate(data)
        if problems:
            problems_by_entry[entry_id] = problems
            n_bad += 1
            continue

        n_ok += 1
        n_components += len(data.get("components", []))
        if args.dry_run:
            continue

        conn.execute(
            "INSERT INTO entries (entry_id, title, ph, note, extracted_at) "
            "VALUES (?,?,?,?,?) "
            "ON CONFLICT(entry_id) DO UPDATE SET "
            "title=excluded.title, ph=excluded.ph, note=excluded.note, "
            "extracted_at=excluded.extracted_at",
            (entry_id, data.get("title"), data.get("ph"), data.get("note"), now()),
        )
        conn.execute("DELETE FROM components WHERE entry_id=?", (entry_id,))
        for c in data.get("components", []):
            conn.execute(
                "INSERT INTO components "
                "(entry_id, role, name_raw, system, polymer_mw, reported_as, evidence, source) "
                "VALUES (?,?,?,?,?,?,?,'auto')",
                (entry_id, c.get("role"), c.get("name_raw"), c.get("system"),
                 c.get("polymer_mw"), c.get("reported_as"), c.get("evidence")),
            )

    if conn is not None:
        conn.commit()
        conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
        conn.close()

    print(f"{len(files)} result files")
    print(f"  ingested OK: {n_ok}  ({n_components} components total)")
    print(f"  rejected:    {n_bad}")
    for entry_id, problems in problems_by_entry.items():
        print(f"    ! {entry_id}: {'; '.join(problems)}")
    if args.dry_run:
        print("\n--dry-run: no database writes made.")
    else:
        print(f"\nwrote {args.db}")


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_prompts = sub.add_parser("prompts", help="write extraction prompts for the usable population")
    p_prompts.add_argument("--manifest", type=Path, default=MANIFEST)
    p_prompts.add_argument("--entries-json", type=Path, default=ENTRIES_JSON)
    p_prompts.add_argument("--anchors", type=Path, default=ANCHORS)
    p_prompts.add_argument("--outdir", type=Path, default=PROMPTS_DIR)
    p_prompts.add_argument("--entries", type=str, default=None,
                            help="comma-separated entry_ids to restrict to (default: whole usable population)")
    p_prompts.set_defaults(func=cmd_prompts)

    p_ingest = sub.add_parser("ingest", help="load extraction result JSONs into auto_extract.db")
    p_ingest.add_argument("--results-dir", type=Path, required=True)
    p_ingest.add_argument("--db", type=Path, default=DB)
    p_ingest.add_argument("--dry-run", action="store_true")
    p_ingest.set_defaults(func=cmd_ingest)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
