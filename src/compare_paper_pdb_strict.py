#!/usr/bin/env python3
"""
compare_paper_pdb.py -- stage 4: does gold.db's paper-curated data match
pdbx_details?

For each of the 100 gold-set entries, for each curated (source='paper')
component, check whether pdbx_details independently states the same
substance at the same concentration. This is the actual comparison this
whole project exists to make (CLAUDE.md rule 1) -- stage 4 and 5 are one
comparison, not two pipelines (see CLAUDE.md Conventions).

pdbx_details is one short sentence per entry -- a rules-based parser is
enough here, no LLM needed (that's for stage 5, extracting from full papers
at scale).

Usage:
    uv run src/compare_paper_pdb.py
    uv run src/compare_paper_pdb.py --csv data/derived/paper_pdb_comparison.csv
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

# --------------------------------------------------------------------------
# pdbx_details parsing
# --------------------------------------------------------------------------

# Same shape as extract_sections.py's CONC, plus a captured value for
# numeric comparison. Order matters: mM before M, M(?![a-zA-Z]) stops
# "mg"/"min" matching (see extract_sections.py's own note on this).
CONC = re.compile(
    r"(\d+(?:\.\d+)?)\s*"
    r"(%\s*\([wv]/[wv]\)|%|mM|[µμu]M|nM|M(?![a-zA-Z])|mg\s*/\s*m[lL])",
    re.I,
)

# Common salt/molecule name fragments -> (element symbol, atomic number).
# Z>8 = heavier than oxygen, RADDOSE-3D's own cutoff (README "Why" section).
# This is deliberately broad: ordinary crystallization salts (Na, Cl, K, Mg,
# Ca, P, S) all clear Z>8 -- that's the literal, stated cutoff, not a
# mistake. Whether that makes "heavy atom" a near-universal category is
# itself part of what the thesis boxplot will show.
ELEMENT_HINTS: list[tuple[re.Pattern, tuple[str, int]]] = [
    (r"\bsodium\b|\bnaoac\b|\bnacl\b|\bnano3\b|\bna2", ("Na", 11)),
    (r"\bpotassium\b|\bkcl\b|\bkoac\b|\bkh2po4\b", ("K", 19)),
    (r"\bmagnesium\b|\bmgcl2\b|\bmgso4\b", ("Mg", 12)),
    (r"\bcalcium\b|\bcacl2\b", ("Ca", 20)),
    (r"\bchloride\b|\bcl2\b|\bnacl\b|\bcacl2\b|\bmgcl2\b|\bkcl\b", ("Cl", 17)),
    (r"\bphosphate\b|\bpo4\b|\bh2po4\b|\bhpo4\b", ("P", 15)),
    (r"\bsulfate\b|\bsulphate\b|\bso4\b|\bammonium\s+sulfate\b", ("S", 16)),
    (r"\bzinc\b|\bzncl2\b|\bznso4\b|\bznac", ("Zn", 30)),
    (r"\bmanganese\b|\bmncl2\b|\bmn\(", ("Mn", 25)),
    (r"\bcesium\b|\bcscl\b|\bcs2\b", ("Cs", 55)),
    (r"\bvanadi|\bv\d*o\d+\b|\[v\d*o|\bvo\d?\b", ("V", 23)),
    (r"\bbromide\b|\bbromine\b", ("Br", 35)),
    (r"\biodide\b|\biodine\b", ("I", 53)),
    (r"\brhenium\b|\bre\(co\)|\[re\(", ("Re", 75)),
    (r"\bplatinum\b", ("Pt", 78)),
    (r"\bgold\b(?!en)", ("Au", 79)),
    (r"\bmercury\b", ("Hg", 80)),
    (r"\bnickel\b|\bnicl2\b", ("Ni", 28)),
    (r"\bcopper\b|\bcucl2\b|\bcuso4\b", ("Cu", 29)),
    (r"\biron\b|\bfecl", ("Fe", 26)),
    (r"\bfluorine\b|\bfluoride\b", ("F", 9)),
    (r"\bselenium\b|\bseleno", ("Se", 34)),
    (r"\bbarium\b|\bbacl2\b", ("Ba", 56)),
    (r"\bstrontium\b|\bsrcl2\b", ("Sr", 38)),
    (r"\btungsten\b", ("W", 74)),
    (r"\buran", ("U", 92)),
    (r"\blanthan", ("La", 57)),
    (r"\bgadolinium\b|\bgd\(", ("Gd", 64)),
    (r"\bterbium\b|\btb\(", ("Tb", 65)),
    (r"\bytterbium\b|\byb\(", ("Yb", 70)),
    (r"\bsamarium\b|\bsm\(", ("Sm", 62)),
    (r"\bosmium\b", ("Os", 76)),
    (r"\biridium\b", ("Ir", 77)),
    (r"\bcadmium\b|\bcdcl2\b", ("Cd", 48)),
    (r"\bcobalt\b|\bcocl2\b", ("Co", 27)),
    (r"\bsilver\b|\bagno3\b", ("Ag", 47)),
    (r"\bruthenium\b", ("Ru", 44)),
    (r"\brhodium\b", ("Rh", 45)),
    (r"\bpalladium\b", ("Pd", 46)),
    (r"\bthallium\b", ("Tl", 81)),
    (r"\blead\b|\bpb\(", ("Pb", 82)),
]
ELEMENT_HINTS = [(re.compile(p, re.I), el) for p, el in ELEMENT_HINTS]


def detect_heavy_all(name: str) -> list[tuple[str, int]]:
    """Every heavy element (Z>8) named in a substance string -- a formula
    like 'Cs2[V2O4(mal)2]' names two, and only checking the first match
    (as an earlier version of this function did) silently dropped whichever
    element's pattern came later in ELEMENT_HINTS."""
    found = []
    seen = set()
    for pat, elem in ELEMENT_HINTS:
        if elem[0] not in seen and pat.search(name):
            found.append(elem)
            seen.add(elem[0])
    return found


def detect_heavy(name: str) -> tuple[str, int] | tuple[None, None]:
    """Single representative heavy element, for the simple per-component
    display column -- use detect_heavy_all for a complete breakdown."""
    all_hits = detect_heavy_all(name)
    return all_hits[0] if all_hits else (None, None)


# Common abbreviation <-> full-name pairs. Curators write "sodium acetate",
# pdbx_details/papers alike often abbreviate ("NaOAc", "NaCl") -- these are
# genuinely the same substance, not a fuzzy-match judgment call (rule 7 is
# about not hand-maintaining a synonym table for IDENTITY resolution, but a
# handful of universal salt abbreviations is a much smaller, closed set,
# same spirit as MANUAL_INCHIKEY in chem_identity.py).
NAME_SYNONYMS = {
    "sodium acetate": ["naoac", "naac", "na-acetate", "na acetate", "na-ac"],
    "sodium chloride": ["nacl"],
    "potassium chloride": ["kcl"],
    "potassium acetate": ["koac", "k-acetate"],
    "magnesium chloride": ["mgcl2"],
    "calcium chloride": ["cacl2"],
    "ammonium sulfate": ["ammonium sulphate", "(nh4)2so4"],
    "sodium phosphate": ["naphosphate", "na-phosphate"],
    "polyethylene glycol": ["peg"],
    "ethylene glycol": ["eg"],
    "2-methyl-2,4-pentanediol": ["mpd"],
    "dimethyl sulfoxide": ["dmso"],
    "cesium chloride": ["cscl"],
    "sodium malonate": ["na-malonate", "na malonate"],
}


def synonym_hit(name: str, window: str) -> bool:
    for full, abbrevs in NAME_SYNONYMS.items():
        if full in name:
            if any(a in window for a in abbrevs) or full in window:
                return True
        if any(a in name for a in abbrevs):
            if full in window or any(a in window for a in abbrevs):
                return True
    return False


# Buckets: curated `role` values collapse into 4 categories per the user's
# framing (buffer, precipitant, cryoprotectant, ligand/drug/complex-or-other).
ROLE_BUCKET = {
    "buffer": "buffer",
    "precipitant": "precipitant",
    "cryoprotectant": "cryoprotectant",
    "ligand": "ligand/other",
    "additive": "ligand/other",
    "scavenger": "ligand/other",
    "ligand_solvent": "ligand/other",
}


def parse_pdbx_details(text: str) -> list[dict]:
    """
    Extract (name_window, value, unit) triples from a pdbx_details string.

    Both pdbx_details and papers overwhelmingly write "VALUE UNIT NAME"
    ("800 mM NaCl", "50 mM sodium acetate"), not the reverse -- so the
    substance name is the text AFTER the number, up to the next
    comma/period/semicolon. Also check a short window before, in case of
    the less common "NAME, VALUE UNIT" phrasing.

    No role bucketing here -- pdbx_details is one flowing sentence, it
    rarely labels "this is the cryoprotectant" the way a curator does.
    Matching happens by substance identity, not by role.
    """
    if not text:
        return []
    out = []
    for m in CONC.finditer(text):
        value, unit = m.group(1), m.group(2)
        after = text[m.end():m.end() + 40]
        after = re.split(r"[,.;]", after)[0].strip()
        before = text[max(0, m.start() - 30):m.start()]
        before = re.split(r"[,.;]", before)[-1].strip()
        window = f"{before} {after}".strip()
        out.append({"window": window, "value": float(value), "unit": unit,
                     "raw": m.group(0)})
    return out


def names_match(curated_name: str, curated_system: str, pdb_window: str) -> bool:
    """Cheap identity check: does the pdbx_details window plausibly name the
    same substance as the curated component? System-level match (e.g. both
    'acetate') counts -- rule 7's identity-by-resolver principle, not string
    equality."""
    cn = curated_name.lower()
    pw = pdb_window.lower()
    if cn and cn in pw:
        return True
    if synonym_hit(cn, pw):
        return True
    # try each significant word in the curated name (skip short/common ones)
    words = [w for w in re.split(r"\W+", cn) if len(w) > 3
             and w not in ("sodium", "acid", "buffer")]
    if any(w in pw for w in words):
        return True
    if curated_system:
        sys_pat, _ = None, None
        for sysname, pat in chem_identity.SYSTEM_MAP:
            if sysname == curated_system:
                sys_pat = pat
                break
        if sys_pat and sys_pat.search(pw):
            return True
    return False


def conc_compatible(curated_low: float | None, curated_high: float | None,
                     curated_unit: str, pdb_value: float, pdb_unit: str) -> bool | None:
    """True/False if comparable, None if units aren't directly comparable
    (no forced mM<->M conversion beyond simple factor-of-1000)."""
    if curated_low is None:
        return None
    cu = (curated_unit or "").strip().lower()
    pu = (pdb_unit or "").strip().lower()

    def norm(val, unit):
        if unit in ("mm",):
            return val, "M"
        if unit == "m":
            return val * 1000, "M"
        if unit.startswith("%"):
            return val, "%"
        return val, unit

    cval, cbase = norm(curated_low, cu)
    pval, pbase = norm(pdb_value, pu)
    if cbase != pbase:
        return None
    # tolerance: 5% relative, or the curated range itself
    hi = curated_high if curated_high is not None else curated_low
    if cval <= pval <= hi:
        return True
    tol = max(cval, pval) * 0.05
    return abs(cval - pval) <= tol


# --------------------------------------------------------------------------
# main comparison
# --------------------------------------------------------------------------

def compare_entry(conn: sqlite3.Connection, entry_id: str) -> list[dict]:
    entry = conn.execute(
        "SELECT pdb_details FROM entries WHERE entry_id=?", (entry_id,)
    ).fetchone()
    pdb_text = entry[0] or ""
    pdb_terms = parse_pdbx_details(pdb_text)

    comps = conn.execute(
        "SELECT role, name_raw, system, conc_low, conc_high, conc_unit "
        "FROM components WHERE entry_id=? AND source='paper'",
        (entry_id,),
    ).fetchall()

    rows = []
    for role, name_raw, system, conc_low, conc_high, conc_unit in comps:
        bucket = ROLE_BUCKET.get(role, "ligand/other")
        heavy_all = detect_heavy_all(name_raw)
        elem, z = (heavy_all[0] if heavy_all else (None, None))
        best = None
        for term in pdb_terms:
            if names_match(name_raw, system or "", term["window"]):
                ok = conc_compatible(conc_low, conc_high, conc_unit,
                                      term["value"], term["unit"])
                if best is None or ok:
                    best = (term, ok)
                if ok:
                    break

        if best is None:
            status = "pdb_silent"
        elif best[1] is True:
            status = "match"
        elif best[1] is False:
            status = "name_match_conc_differs"
        else:
            status = "name_match_conc_unclear"

        rows.append({
            "entry_id": entry_id, "role": role, "bucket": bucket,
            "name_raw": name_raw, "conc_low": conc_low, "conc_unit": conc_unit,
            "heavy_element": elem, "heavy_z": z,
            "heavy_elements_all": ",".join(e for e, _ in heavy_all),
            "status": status,
            "pdb_evidence": best[0]["raw"] if best else None,
        })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=Path("data/derived/gold.db"))
    ap.add_argument("--csv", type=Path, default=Path("data/derived/paper_pdb_comparison.csv"))
    args = ap.parse_args()

    conn = sqlite3.connect(args.db)
    entry_ids = [r[0] for r in conn.execute(
        "SELECT entry_id FROM entries WHERE status='done' ORDER BY entry_id"
    ).fetchall()]

    all_rows = []
    for eid in entry_ids:
        all_rows.extend(compare_entry(conn, eid))

    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    # -------------------- summary --------------------
    status_counts = Counter(r["status"] for r in all_rows)
    n_rows = len(all_rows)
    print("=" * 70)
    print(f"components compared (source=paper, {len(entry_ids)} done entries): {n_rows}")
    print("-" * 70)
    for status in ("match", "name_match_conc_differs", "name_match_conc_unclear", "pdb_silent"):
        n = status_counts.get(status, 0)
        print(f"  {status:28s} {n:4d}  ({n/n_rows*100:5.1f}%)")
    print("=" * 70)

    print("\nby bucket:")
    bucket_status = Counter((r["bucket"], r["status"]) for r in all_rows)
    buckets = sorted({r["bucket"] for r in all_rows})
    for b in buckets:
        total_b = sum(v for (bb, s), v in bucket_status.items() if bb == b)
        matched = bucket_status.get((b, "match"), 0)
        print(f"  {b:16s} {matched:4d}/{total_b:<4d} match  ({matched/total_b*100:5.1f}%)")

    print("\nheavy-atom presence (paper-curated components, source=paper):")
    heavy_rows = [r for r in all_rows if r["heavy_z"]]
    heavy_entries = {r["entry_id"] for r in heavy_rows}
    entries_with_any_component = {r["entry_id"] for r in all_rows}
    n_blank = len(entry_ids) - len(entries_with_any_component)
    print(f"  entries with >=1 heavy-atom-bearing curated component: "
          f"{len(heavy_entries)}/{len(entry_ids)} ({len(heavy_entries)/len(entry_ids)*100:.1f}%)")
    print(f"  entries with zero curated components (paper genuinely silent, "
          f"heavy-atom status undetermined): {n_blank}/{len(entry_ids)}")
    elem_counts = Counter()
    for r in heavy_rows:
        for e in r["heavy_elements_all"].split(","):
            if e:
                elem_counts[e] += 1
    for elem, n in elem_counts.most_common():
        print(f"    {elem:4s} {n:4d}")

    print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()
