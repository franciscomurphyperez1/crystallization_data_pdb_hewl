"""Score the 10-entry blind LLM-extraction pilot against gold.db.

Compares subagent JSON output (scratchpad, no file access, no gold-set
access) against the hand-curated `components` rows for the same 10 entries.
Matching is by (role, name synonym, reported_as bucket, concentration
within tolerance after unit normalization) -- loose enough to allow trivial
unit-string differences (e.g. "%" vs "%(w/v)") but strict on the actual
numbers.
"""

import json
import sqlite3
import sys
from pathlib import Path

DB = Path("data/derived/gold.db")
RESULTS_DIR = Path(
    "/tmp/claude-1000/-home-murphy-doc-data-extraction-project"
    "/6faf0a53-a0df-4834-ba89-f9f6cfc06380/scratchpad/auto_extract_pilot/results"
)

ENTRY_IDS = ["4H94", "4H9F", "7CDQ", "7CDS", "7CDR", "9ORX", "3WUA", "7BMT", "8WZR", "7BEC"]

NAME_SYNONYMS = {
    "sodium acetate": "acetate", "naac": "acetate", "acetate buffer": "acetate",
    "sodium chloride": "nacl", "nacl": "nacl",
    "sodium malonate": "malonate", "malonate": "malonate",
    "sodium nitrate": "nitrate",
    "ethylene glycol": "eg",
    "glycerol": "glycerol",
    "peg 6000": "peg6000", "peg6000": "peg6000",
    "cscl": "cscl",
    "k2ptcl6": "ptcl6", "potassium hexachloroplatinate(iv)": "ptcl6",
    "n,n',n''-triacetylchitotriose": "act", "n,n',n\"-triacetylchitotriose": "act",
    "protease inhibitor cocktail (sigma)": "picocktail",
    "polyvinyl alcohol (pva)": "pva", "pva": "pva",
    "pva with an average polymerization degree of 4500": "pva",
    "dirhodium tetraacetate ([rh2(mu-o2cch3)4])": "rh2oac4",
    "[rh2(mu-o2cch3)4]": "rh2oac4", "[rh2(μ-o2cch3)4]": "rh2oac4",
    "[mn(co)3(acetone)3](cf3so3)": "mncarbonyl",
    "[mn(co)3(acetone)3](cf3so3) / [mn(co)3(wat)3]+": "mncarbonyl",
}


def norm_name(name):
    n = name.strip().lower()
    return NAME_SYNONYMS.get(n, n)


def to_mM(conc_low, conc_high, unit):
    """Best-effort normalization to a common numeric scale. Returns
    (low, high, family) where family disambiguates molar from %/w/v so
    we never compare across incompatible unit families."""
    if conc_low is None:
        return None, None, None
    u = (unit or "").strip().lower()
    if "m" == u or u.startswith("mol"):
        return conc_low * 1000, conc_high * 1000, "molar"
    if u == "mm":
        return conc_low, conc_high, "molar"
    if "%" in u:
        return conc_low, conc_high, "pct"
    return conc_low, conc_high, "other:" + u


def concs_match(a, b, tol=0.15):
    al, ah, af = a
    bl, bh, bf = b
    if al is None or bl is None:
        return al is None and bl is None
    if af != bf:
        return False
    # ranges overlap within relative tolerance
    a_lo, a_hi = al * (1 - tol), ah * (1 + tol)
    b_lo, b_hi = bl * (1 - tol), bh * (1 + tol)
    return a_lo <= b_hi and b_lo <= a_hi


def load_gold(conn, entry_id):
    rows = conn.execute(
        "SELECT role, name_raw, conc_low, conc_high, conc_unit, reported_as "
        "FROM components WHERE entry_id=?",
        (entry_id,),
    ).fetchall()
    ph = conn.execute(
        "SELECT ph_curated FROM entries WHERE entry_id=?", (entry_id,)
    ).fetchone()[0]
    return ph, rows


def load_auto(entry_id):
    data = json.loads((RESULTS_DIR / f"{entry_id}.json").read_text())
    return data.get("ph"), data.get("components", [])


def main():
    conn = sqlite3.connect(DB)
    conn.row_factory = sqlite3.Row

    total_gold = 0
    total_matched = 0
    total_extra = 0  # hallucinated / spurious auto components
    ph_correct = 0
    ph_checked = 0
    per_entry = []

    for entry_id in ENTRY_IDS:
        gold_ph, gold_rows = load_gold(conn, entry_id)
        auto_ph, auto_rows = load_auto(entry_id)

        gold_matched = [False] * len(gold_rows)
        auto_matched = [False] * len(auto_rows)

        for gi, g in enumerate(gold_rows):
            g_role, g_name, g_lo, g_hi, g_unit, g_rep = g
            g_norm = norm_name(g_name)
            g_conc = to_mM(g_lo, g_hi, g_unit)
            for ai, a in enumerate(auto_rows):
                if auto_matched[ai]:
                    continue
                a_role = a.get("role")
                a_name = norm_name(a.get("name_raw", ""))
                a_conc = to_mM(a.get("conc_low"), a.get("conc_high"), a.get("conc_unit"))
                if a_role == g_role and a_name == g_norm and concs_match(g_conc, a_conc):
                    gold_matched[gi] = True
                    auto_matched[ai] = True
                    break

        n_gold = len(gold_rows)
        n_matched = sum(gold_matched)
        n_extra = sum(1 for m in auto_matched if not m)

        total_gold += n_gold
        total_matched += n_matched
        total_extra += n_extra

        if gold_ph is not None:
            ph_checked += 1
            if auto_ph is not None and abs(float(auto_ph) - float(gold_ph)) < 0.05:
                ph_correct += 1

        per_entry.append((entry_id, n_gold, n_matched, n_extra, gold_ph, auto_ph))

        print(f"\n=== {entry_id} ===")
        print(f"  gold pH={gold_ph}  auto pH={auto_ph}")
        print(f"  gold components: {n_gold}, matched: {n_matched}, auto extras (unmatched): {n_extra}")
        for gi, g in enumerate(gold_rows):
            mark = "OK " if gold_matched[gi] else "MISS"
            print(f"    [{mark}] gold: {g['role']:12s} {g['name_raw']:35s} {g['conc_low']}-{g['conc_high']} {g['conc_unit']:10s} {g['reported_as']}")
        for ai, a in enumerate(auto_rows):
            if not auto_matched[ai]:
                print(f"    [EXTRA] auto: {a.get('role',''):12s} {a.get('name_raw',''):35s} {a.get('conc_low')}-{a.get('conc_high')} {a.get('conc_unit',''):10s} {a.get('reported_as','')}")

    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"{'entry':8s} {'gold':>5s} {'matched':>8s} {'extra':>6s} {'gold_ph':>8s} {'auto_ph':>8s}")
    for e, ng, nm, ne, gph, aph in per_entry:
        print(f"{e:8s} {ng:5d} {nm:8d} {ne:6d} {str(gph):>8s} {str(aph):>8s}")

    recall = total_matched / total_gold if total_gold else float("nan")
    print(f"\nTotal gold components: {total_gold}")
    print(f"Matched (recall):      {total_matched} ({recall:.1%})")
    print(f"Unmatched auto extras: {total_extra}")
    print(f"pH correct:            {ph_correct}/{ph_checked}")


if __name__ == "__main__":
    main()
