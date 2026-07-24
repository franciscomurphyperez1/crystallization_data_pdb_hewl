#!/usr/bin/env python3
"""
compare_paper_pdb_soft.py -- stage 4, soft pass.

The strict pass (compare_paper_pdb_strict.py) requires identity AND
concentration to agree, and only looks at pdbx_details. This pass relaxes
both, per explicit user request after reviewing the strict results:

  - identity only, no concentration check (cryoprotectant/precipitant
    concentrations are frequently unstated or diluted differently on each
    side -- that's a separate, already-answered question, not what this
    pass is for)
  - the cryoprotectant bucket is dropped entirely: PEG (any MW), Paratone-N,
    glycerol and ethylene glycol are C/H/O only, never heavy-atom-bearing,
    so they don't inform the heavy-atom question this whole exercise is
    ultimately in service of
  - two more PDB-side evidence sources beyond pdbx_details: the entry's own
    title (heavy-atom soaks are routinely named in the title even when
    absent from pdbx_details -- "decavanadate/lysozyme adduct", "...Mn
    carbonyl complex...") and pdb_ligands (the deposited structural model's
    own HETATM chemical-component records, comp_id/name/formula -- an
    authoritative, structured source for heavy-atom presence, better than
    regex-on-name: formula strings like "C4 H8 O10 V2" parse trivially)

See compare_paper_pdb_soft.md for the results and interpretation.

Usage:
    uv run src/compare_paper_pdb_soft.py
"""

from __future__ import annotations

import argparse
import csv
import re
import sqlite3
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import chem_identity  # noqa: E402
from compare_paper_pdb_strict import (  # noqa: E402
    NAME_SYNONYMS, ROLE_BUCKET, synonym_hit,
)

# --------------------------------------------------------------------------
# heavy-atom detection from a structured chemical formula
#
# pdb_ligands.formula looks like "C4 H8 O10 V2" -- trivially parseable, and
# authoritative (RCSB's own Chemical Component Dictionary), unlike guessing
# from a free-text name.
# --------------------------------------------------------------------------

FORMULA_ELEMENT = re.compile(r"([A-Z][a-z]?)(\d*)")
LIGHT_ELEMENTS = {"H", "C", "N", "O"}  # Z <= 8, never "heavy" here


def heavy_elements_in_formula(formula: str) -> list[str]:
    if not formula:
        return []
    out = []
    for sym, _count in FORMULA_ELEMENT.findall(formula):
        if sym and sym not in LIGHT_ELEMENTS and sym not in out:
            out.append(sym)
    return out


# --------------------------------------------------------------------------
# identity-only matching against multiple PDB-side text sources
# --------------------------------------------------------------------------

def name_appears(curated_name: str, curated_system: str, haystacks: list[str]) -> str | None:
    """Return which haystack (by label) the curated substance's identity
    appears in, or None. Checked in order: pdbx_details, title, ligand
    names/comp_ids -- first hit wins, but we report which source it was."""
    cn = curated_name.lower()
    words = [w for w in re.split(r"\W+", cn) if len(w) > 3
             and w not in ("sodium", "acid", "buffer", "complex")]
    sys_pat = None
    if curated_system:
        for sysname, pat in chem_identity.SYSTEM_MAP:
            if sysname == curated_system:
                sys_pat = pat
                break

    for label, text in haystacks:
        if not text:
            continue
        t = text.lower()
        if cn and cn in t:
            return label
        if synonym_hit(cn, t):
            return label
        if any(w in t for w in words):
            return label
        if sys_pat and sys_pat.search(t):
            return label
    return None


def compare_entry(conn: sqlite3.Connection, entry_id: str) -> list[dict]:
    entry = conn.execute(
        "SELECT pdb_details, title FROM entries WHERE entry_id=?", (entry_id,)
    ).fetchone()
    pdb_details, title = entry[0] or "", entry[1] or ""

    ligand_rows = conn.execute(
        "SELECT comp_id, name, formula FROM pdb_ligands WHERE entry_id=?", (entry_id,)
    ).fetchall()
    ligand_text = " ; ".join(
        f"{comp_id} {name or ''}" for comp_id, name, _f in ligand_rows
    )
    ligand_heavy = set()
    for _c, _n, formula in ligand_rows:
        ligand_heavy.update(heavy_elements_in_formula(formula or ""))

    comps = conn.execute(
        "SELECT role, name_raw, system FROM components "
        "WHERE entry_id=? AND source='paper' AND role != 'cryoprotectant'",
        (entry_id,),
    ).fetchall()

    haystacks = [("pdbx_details", pdb_details), ("title", title), ("pdb_ligands", ligand_text)]

    rows = []
    for role, name_raw, system in comps:
        bucket = ROLE_BUCKET.get(role, "ligand/other")
        hit = name_appears(name_raw, system or "", haystacks)
        rows.append({
            "entry_id": entry_id, "role": role, "bucket": bucket,
            "name_raw": name_raw,
            "status": "match" if hit else "pdb_silent",
            "matched_in": hit or "",
        })
    return rows, bool(ligand_heavy), sorted(ligand_heavy)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=Path("data/derived/gold.db"))
    ap.add_argument("--csv", type=Path, default=Path("data/derived/paper_pdb_comparison_soft.csv"))
    args = ap.parse_args()

    conn = sqlite3.connect(args.db)
    entry_ids = [r[0] for r in conn.execute(
        "SELECT entry_id FROM entries WHERE status='done' ORDER BY entry_id"
    ).fetchall()]

    all_rows = []
    entries_with_ligand_heavy = 0
    ligand_elem_counts = Counter()
    entries_missing_ligands = 0
    for eid in entry_ids:
        rows, has_heavy, elems = compare_entry(conn, eid)
        all_rows.extend(rows)
        if has_heavy:
            entries_with_ligand_heavy += 1
            ligand_elem_counts.update(elems)
        n_lig = conn.execute("SELECT COUNT(*) FROM pdb_ligands WHERE entry_id=?", (eid,)).fetchone()[0]
        if n_lig == 0:
            entries_missing_ligands += 1

    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    status_counts = Counter(r["status"] for r in all_rows)
    n_rows = len(all_rows)
    print("=" * 70)
    print(f"components compared (source=paper, non-cryo, {len(entry_ids)} done entries): {n_rows}")
    print("-" * 70)
    for status in ("match", "pdb_silent"):
        n = status_counts.get(status, 0)
        print(f"  {status:16s} {n:4d}  ({n/n_rows*100:5.1f}%)")
    print("=" * 70)

    print("\nby bucket:")
    bucket_status = Counter((r["bucket"], r["status"]) for r in all_rows)
    buckets = sorted({r["bucket"] for r in all_rows})
    for b in buckets:
        total_b = sum(v for (bb, s), v in bucket_status.items() if bb == b)
        matched = bucket_status.get((b, "match"), 0)
        print(f"  {b:16s} {matched:4d}/{total_b:<4d} match  ({matched/total_b*100:5.1f}%)")

    print("\nby evidence source (of the matches found):")
    src_counts = Counter(r["matched_in"] for r in all_rows if r["status"] == "match")
    for src, n in src_counts.most_common():
        print(f"  {src:16s} {n:4d}")

    print("\nheavy-atom presence, from pdb_ligands (deposited structural model), "
          "independent of curated paper text:")
    print(f"  entries with >=1 heavy-atom-bearing modeled ligand: "
          f"{entries_with_ligand_heavy}/{len(entry_ids)} "
          f"({entries_with_ligand_heavy/len(entry_ids)*100:.1f}%)")
    print(f"  entries with zero pdb_ligands rows at all: {entries_missing_ligands}/{len(entry_ids)}")
    for elem, n in ligand_elem_counts.most_common():
        print(f"    {elem:4s} {n:4d}")

    print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()
