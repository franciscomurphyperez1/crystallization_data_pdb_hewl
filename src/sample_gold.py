#!/usr/bin/env python3
"""
sample_gold.py -- stage 3a: randomly sample entries for the gold set.

Replaces migrate_gold.py. There is no more hand-typed spreadsheet: this
script builds the curation seed directly from data already on disk (PDB
metadata + fetched paper text) and writes it straight into a SQLite database
that curate.py then fills in interactively.

The candidate population is NOT all 1320 HEWL entries. This database's whole
point is comparing paper vs. pdbx_details, so an entry needs USABLE paper
text to be worth curating -- that means the paper whose crystallization
paragraph was extracted (data/derived/sections/{pmcid}.txt) and which
contains a real concentration (extract_sections.py's own "usable" bar:
status in cryst_sec/methods_filtered AND has_conc). As of stage 2 that is
~82 papers / 215 entries out of 1320.

Usage:
    uv run src/sample_gold.py --fraction 0.075 --seed 1337
    uv run src/sample_gold.py --n 20 --seed 1337
    uv run src/sample_gold.py --n 10 --seed 1 --db data/derived/gold_smoke.db --force
    uv run src/sample_gold.py --n 15 --seed 7 --append

Stdlib only (sqlite3, json, csv, random).
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = Path(__file__).parent / "db_schema.sql"

ANCHOR_KIND_PRIORITY = {"table": 0, "frontmatter": 1, "paragraph": 2, "caption": 3}


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------

def clean(s: str | None) -> str:
    return (s or "").strip().strip('"').strip()


def norm_doi(s: str) -> str:
    s = clean(s).lower()
    for prefix in ("https://doi.org/", "http://doi.org/", "doi:"):
        if s.startswith(prefix):
            s = s[len(prefix):]
    return s


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def first(lst) -> dict:
    return (lst or [{}])[0] or {}


# --------------------------------------------------------------------------
# population
# --------------------------------------------------------------------------

def load_manifest(path: Path) -> list[dict]:
    with path.open() as fh:
        return list(csv.DictReader(fh))


def usable_papers(manifest: list[dict]) -> list[dict]:
    """A paper is usable if crystallization/methods text was found at all.

    has_conc is NOT required: it was a proxy for "has real crystallization
    detail" back when the extractor reported concentrations. The production
    extractor (extract_auto.py) deliberately drops conc_low/conc_high --
    role/name/reported_as don't need a stated concentration to exist in the
    text -- so a paper that names a component without a number (e.g. "NaCl
    was used as precipitant") is still usable and was wrongly excluded.
    """
    return [
        row for row in manifest
        if row["status"] in ("cryst_sec", "methods_filtered")
    ]


def build_population(manifest: list[dict]) -> dict[str, dict]:
    """entry_id -> owning manifest row, for every entry in a usable paper."""
    out: dict[str, dict] = {}
    for row in usable_papers(manifest):
        for entry_id in row["entry_ids"].split():
            out[entry_id] = row
    return out


def existing_entry_ids(db: Path) -> set[str]:
    if not db.exists():
        return set()
    conn = sqlite3.connect(db)
    try:
        return {r[0] for r in conn.execute("SELECT entry_id FROM entries")}
    except sqlite3.OperationalError:
        return set()
    finally:
        conn.close()


# --------------------------------------------------------------------------
# per-entry seed assembly
# --------------------------------------------------------------------------

def load_hewl_entries(path: Path) -> dict[str, dict]:
    return {r["identifier"]: r["data"] for r in json.loads(path.read_text())}


def load_anchors(path: Path) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    if not path.exists():
        return out
    with path.open() as fh:
        for row in csv.DictReader(fh):
            out.setdefault(row["entry_id"], []).append(row)
    return out


def anchor_text_for(entry_id: str, anchors: dict[str, list[dict]]) -> str:
    rows = anchors.get(entry_id, [])
    rows = sorted(rows, key=lambda r: ANCHOR_KIND_PRIORITY.get(r["kind"], 9))
    lines = []
    for r in rows:
        if r["kind"] == "table" and r["label"]:
            lines.append(f"[table] {r['label']}: {r['text']}")
        else:
            lines.append(f"[{r['kind']}] {r['text']}")
    return "\n".join(lines)


def read_paragraph(txt_path: str, sections_dir: Path) -> str:
    p = Path(txt_path) if txt_path else None
    if not p or not p.exists():
        # fall back to sections_dir in case txt_path was written with a
        # different cwd than this run
        return ""
    body = p.read_text()
    return "\n".join(l for l in body.splitlines() if not l.startswith("#")).strip()


def entry_seed(entry_id: str, pdb: dict, paper_row: dict, anchors: dict) -> dict:
    growth = first(pdb.get("exptl_crystal_grow"))
    source = first(pdb.get("diffrn_source"))
    refine = first(pdb.get("refine"))
    citation = pdb.get("rcsb_primary_citation") or {}
    symmetry = pdb.get("symmetry") or {}
    entry_info = pdb.get("rcsb_entry_info") or {}
    resolution = refine.get("ls_d_res_high")
    if resolution is None:
        combined = entry_info.get("resolution_combined") or []
        resolution = combined[0] if combined else None

    return dict(
        entry_id=entry_id,
        title=clean((pdb.get("struct") or {}).get("title")),
        doi=norm_doi(citation.get("pdbx_database_id_DOI") or ""),
        pmid=str(citation.get("pdbx_database_id_PubMed") or ""),
        year=citation.get("year"),
        pdb_ph=growth.get("pH"),
        pdb_ph_range=growth.get("pdbx_pH_range"),
        pdb_details=growth.get("pdbx_details") or "",
        pdb_growth_temp=growth.get("temp"),
        pdb_source=source.get("source") or "",
        space_group=symmetry.get("space_group_name_H_M") or "",
        resolution=resolution,
        anchor_text=anchor_text_for(entry_id, anchors),
        sampled_at=now(),
    )


def ligand_rows(entry_id: str, pdb: dict) -> list[dict]:
    out = []
    for ent in (pdb.get("nonpolymer_entities") or []):
        comp = ((ent.get("nonpolymer_comp") or {}).get("chem_comp")) or {}
        desc = ((ent.get("nonpolymer_comp") or {}).get("rcsb_chem_comp_descriptor")) or {}
        npe = ent.get("rcsb_nonpolymer_entity") or {}
        ids = ent.get("rcsb_nonpolymer_entity_container_identifiers") or {}
        if not comp.get("id"):
            continue
        out.append(dict(
            entry_id=entry_id,
            entity_id=ids.get("entity_id") or comp["id"],
            comp_id=comp.get("id"),
            name=comp.get("name"),
            formula=comp.get("formula"),
            formula_weight=comp.get("formula_weight"),
            inchikey=desc.get("InChIKey"),
            smiles=desc.get("SMILES"),
            n_molecules=npe.get("pdbx_number_of_molecules"),
        ))
    return out


# --------------------------------------------------------------------------
# db
# --------------------------------------------------------------------------

def init_db(db: Path) -> sqlite3.Connection:
    conn = sqlite3.connect(db)
    conn.execute("PRAGMA foreign_keys = ON")
    conn.executescript(SCHEMA.read_text())
    return conn


def upsert_paper(conn: sqlite3.Connection, row: dict, sections_dir: Path) -> int:
    doi = norm_doi(row["doi"])
    cur = conn.execute("SELECT paper_id FROM papers WHERE doi = ?", (doi,))
    existing = cur.fetchone()
    if existing:
        return existing[0]

    paragraph = read_paragraph(row["txt_path"], sections_dir)
    cur = conn.execute(
        """INSERT INTO papers
           (doi, pmcid, pmid, year, n_entries_in_corpus, section_status,
            section_title, paragraph_text, defers_flag)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (doi, row["pmcid"], row["pmid"], int(row["year"]) if row["year"] else None,
         int(row["n_entries"]), row["status"], row["sec_title"], paragraph,
         1 if row["defers"] == "True" else 0),
    )
    return cur.lastrowid


def insert_entry(conn: sqlite3.Connection, seed: dict, paper_id: int, seed_val: int) -> None:
    conn.execute(
        """INSERT INTO entries
           (entry_id, title, doi, pmid, year, pdb_ph, pdb_ph_range, pdb_details,
            pdb_growth_temp, pdb_source, space_group, resolution, paper_id,
            anchor_text, status, sampled_at, sample_seed)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'not_started', ?, ?)""",
        (seed["entry_id"], seed["title"], seed["doi"], seed["pmid"], seed["year"],
         seed["pdb_ph"], seed["pdb_ph_range"], seed["pdb_details"],
         seed["pdb_growth_temp"], seed["pdb_source"], seed["space_group"],
         seed["resolution"], paper_id, seed["anchor_text"], seed["sampled_at"], seed_val),
    )


def insert_ligands(conn: sqlite3.Connection, rows: list[dict]) -> None:
    for r in rows:
        conn.execute(
            """INSERT OR IGNORE INTO pdb_ligands
               (entry_id, entity_id, comp_id, name, formula, formula_weight,
                inchikey, smiles, n_molecules)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (r["entry_id"], r["entity_id"], r["comp_id"], r["name"], r["formula"],
             r["formula_weight"], r["inchikey"], r["smiles"], r["n_molecules"]),
        )


def insert_flag(conn: sqlite3.Connection, entry_id: str, field: str, text: str) -> None:
    conn.execute(
        """INSERT INTO flags (entry_id, component_id, field, flag_text, origin, created_at)
           VALUES (?, NULL, ?, ?, 'auto', ?)""",
        (entry_id, field, text, now()),
    )


def auto_flags(conn: sqlite3.Connection, entry_id: str, paper_row: dict) -> int:
    n = 0
    n_entries = int(paper_row["n_entries"])
    if n_entries > 1 and not anchor_text_for(entry_id, ANCHORS_CACHE):
        insert_flag(conn, entry_id, "multi_structure",
                    f"paper covers {n_entries} PDB entries; no anchor text singles "
                    f"out {entry_id} -- verify against Table 1 / PDB reference block "
                    f"before assuming these conditions are entry-specific")
        n += 1
    if paper_row["defers"] == "True":
        insert_flag(conn, entry_id, "defers",
                    "paper's crystallization text matches an 'as described "
                    "previously' pattern -- verify it isn't silently deferring "
                    "to a cited paper's numbers")
        n += 1
    return n


ANCHORS_CACHE: dict[str, list[dict]] = {}


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--entries", type=Path, default=Path("data/raw/hewl_entries.json"))
    ap.add_argument("--manifest", type=Path, default=Path("data/derived/sections_manifest.csv"))
    ap.add_argument("--sections", type=Path, default=Path("data/derived/sections"))
    ap.add_argument("--anchors", type=Path, default=Path("data/derived/entry_anchors.csv"))
    ap.add_argument("--db", type=Path, default=Path("data/derived/gold.db"))
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--fraction", type=float, default=None)
    group.add_argument("--n", type=int, default=None)
    ap.add_argument("--seed", type=int, default=1337)
    ap.add_argument("--append", action="store_true",
                    help="only sample entries not already in --db")
    ap.add_argument("--force", action="store_true",
                    help="overwrite an existing --db instead of erroring")
    ap.add_argument("--dry-run", action="store_true",
                    help="print the sampled ids and exit without writing")
    args = ap.parse_args()

    if args.fraction is None and args.n is None:
        args.fraction = 0.075

    for req in (args.entries, args.manifest):
        if not req.exists():
            sys.exit(f"not found: {req}")

    if args.db.exists() and not args.append and not args.force and not args.dry_run:
        sys.exit(f"{args.db} already exists. Use --append to add to it, "
                 f"--force to overwrite it, or point --db elsewhere.")

    manifest = load_manifest(args.manifest)
    population = build_population(manifest)
    print(f"candidate population: {len(population)} entries "
          f"({sum(1 for r in usable_papers(manifest))} usable papers)")

    if args.append:
        already = existing_entry_ids(args.db)
        population = {k: v for k, v in population.items() if k not in already}
        print(f"  {len(already)} already in {args.db}, "
              f"{len(population)} eligible to sample from")

    n = args.n if args.n is not None else round(args.fraction * len(population))
    n = min(n, len(population))

    pool = sorted(population)   # sort first: index-stability, not API return order
    sampled = random.Random(args.seed).sample(pool, n)
    print(f"sampled {n} entries (seed={args.seed})")

    if args.dry_run:
        print("\n".join(sampled))
        return

    if args.db.exists() and args.force and not args.append:
        args.db.unlink()
        print(f"  removed existing {args.db} (--force)")
    args.db.parent.mkdir(parents=True, exist_ok=True)

    conn = init_db(args.db)

    global ANCHORS_CACHE
    ANCHORS_CACHE = load_anchors(args.anchors)
    hewl = load_hewl_entries(args.entries)

    n_ligands = 0
    n_flags = 0
    n_with_ph = 0
    n_multi = 0
    n_defers = 0

    for entry_id in sampled:
        paper_row = population[entry_id]
        pdb = hewl.get(entry_id)
        if pdb is None:
            print(f"  ! {entry_id} in manifest but not in {args.entries}, skipping",
                  file=sys.stderr)
            continue

        paper_id = upsert_paper(conn, paper_row, args.sections)
        seed = entry_seed(entry_id, pdb, paper_row, ANCHORS_CACHE)
        insert_entry(conn, seed, paper_id, args.seed)

        ligs = ligand_rows(entry_id, pdb)
        insert_ligands(conn, ligs)
        n_ligands += len(ligs)

        n_flags += auto_flags(conn, entry_id, paper_row)
        if seed["pdb_ph"] is not None:
            n_with_ph += 1
        if int(paper_row["n_entries"]) > 1:
            n_multi += 1
        if paper_row["defers"] == "True":
            n_defers += 1

        conn.commit()

    for k, v in (("seed", args.seed), ("n_sampled", n), ("sampled_at", now()),
                 ("entries_source", str(args.entries)), ("manifest_source", str(args.manifest))):
        conn.execute("INSERT OR REPLACE INTO sample_meta (key, value) VALUES (?, ?)",
                     (k, str(v)))
    conn.commit()
    conn.close()

    print(f"\nwrote {args.db}")
    print(f"\n{'=' * 54}")
    print(f"entries sampled                    {n:5d}")
    print(f"  with a PDB pH value               {n_with_ph:5d}  ({100 * n_with_ph / n:5.1f}%)")
    print(f"  from a multi-structure paper      {n_multi:5d}  ({100 * n_multi / n:5.1f}%)")
    print(f"  paper defers to earlier work      {n_defers:5d}  ({100 * n_defers / n:5.1f}%)")
    print(f"  pdb_ligands rows written          {n_ligands:5d}")
    print(f"  auto flags written                {n_flags:5d}")
    print("=" * 54)


if __name__ == "__main__":
    main()
