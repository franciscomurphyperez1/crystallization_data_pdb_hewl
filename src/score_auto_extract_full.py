"""Score the full blind LLM-extraction run against gold.db.

Matching is role + name-synonym, reported_as-agnostic. Concentration is
NOT part of the match: the production extractor (data/derived/auto_extract/
prompts, built by extract_auto.py) deliberately omits conc_low/conc_high --
see its RULES docstring -- so auto rows never carry a concentration to
compare. Scores every gold.db entry with status='done' (currently 100)
against the matching {entry_id}.json in data/derived/auto_extract/results/,
the persistent, git-tracked output of the full-corpus run.
"""

import json
import sqlite3
from pathlib import Path

DB = Path("data/derived/gold.db")
RESULTS_DIR = Path("data/derived/auto_extract/results")

NAME_SYNONYMS = {
    "sodium acetate": "acetate", "naac": "acetate", "acetate buffer": "acetate",
    "sodium acetate buffer": "acetate", "naoac": "acetate",
    "sodium chloride": "nacl", "nacl": "nacl",
    "sodium bromide": "nabr", "nabr": "nabr",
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
    "dirhodium tetraacetate ([rh2(mu-o2cch3)4])": "rh2oac4",
    "[rh2(mu-o2cch3)4]": "rh2oac4", "[rh2(μ-o2cch3)4]": "rh2oac4",
    "[mn(co)3(acetone)3](cf3so3)": "mncarbonyl",
    "naoac": "acetate",
    "cesium chloride": "cscl",
    "hepes": "hepes",
    "sodium formate": "formate",
    "sodium tartrate": "tartrate",
    "peg 3350": "peg3350", "peg3350": "peg3350",
    "peg 400": "peg400", "peg400": "peg400",
    "mpd": "mpd", "2-methyl-2,4-pentanediol": "mpd",
    "ammonium sulfate": "ammoniumsulfate", "(nh4)2so4": "ammoniumsulfate",
    "imidazole": "imidazole",
    "tris": "tris", "tris-hcl": "tris",
    "mes": "mes",
    "citric acid": "citrate", "sodium citrate": "citrate", "citrate": "citrate",
    "phosphate": "phosphate", "sodium phosphate": "phosphate",
    "potassium phosphate": "phosphate",
}


import re

PEG_RE = re.compile(r"(?:polyethylene glycol\s*(?:\(peg\))?|peg)\s*[- ]?(\d+)", re.I)


def norm_name(name):
    n = (name or "").strip().lower()
    m = PEG_RE.search(n)
    if m:
        return f"peg{m.group(1)}"
    return NAME_SYNONYMS.get(n, n)


def to_mM(conc_low, conc_high, unit):
    if conc_low is None:
        return None, None, None
    u = (unit or "").strip().lower()
    if u == "m" or u.startswith("mol"):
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
    path = RESULTS_DIR / f"{entry_id}.json"
    if not path.exists():
        return None, [], "MISSING RESULT FILE"
    try:
        data = json.loads(path.read_text())
    except json.JSONDecodeError as e:
        return None, [], f"JSON PARSE ERROR: {e}"
    return data.get("ph"), data.get("components", []), None


def score_entry(conn, entry_id):
    gold_ph, gold_rows = load_gold(conn, entry_id)
    auto_ph, auto_rows, err = load_auto(entry_id)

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
            # NOTE: the production extractor (data/derived/auto_extract/prompts)
            # deliberately excludes concentrations -- see extract_auto.py's
            # RULES docstring. Matching here is role+name only; concentration
            # comparison would always fail since auto rows never carry one.
            if a_role == g_role and a_name == g_norm:
                gold_matched[gi] = True
                auto_matched[ai] = True
                break

    n_gold = len(gold_rows)
    n_matched = sum(gold_matched)
    n_extra = sum(1 for m in auto_matched if not m)

    ph_ok = None
    if gold_ph is not None:
        if auto_ph is not None:
            ph_ok = abs(float(auto_ph) - float(gold_ph)) < 0.05
        else:
            ph_ok = False

    return {
        "entry_id": entry_id,
        "err": err,
        "n_gold": n_gold,
        "n_matched": n_matched,
        "n_extra": n_extra,
        "gold_ph": gold_ph,
        "auto_ph": auto_ph,
        "ph_ok": ph_ok,
    }


def main():
    conn = sqlite3.connect(DB)
    conn.row_factory = sqlite3.Row
    entry_ids = [r[0] for r in conn.execute(
        "SELECT entry_id FROM entries WHERE status='done' ORDER BY entry_id"
    )]

    results = [score_entry(conn, e) for e in entry_ids]

    errs = [r for r in results if r["err"]]
    total_gold = sum(r["n_gold"] for r in results)
    total_matched = sum(r["n_matched"] for r in results)
    total_extra = sum(r["n_extra"] for r in results)
    ph_checked = [r for r in results if r["gold_ph"] is not None]
    ph_correct = sum(1 for r in ph_checked if r["ph_ok"])

    # per-entry recall for entries with at least 1 gold component
    entries_with_gold = [r for r in results if r["n_gold"] > 0]
    perfect_entries = sum(1 for r in entries_with_gold if r["n_matched"] == r["n_gold"])
    zero_recall_entries = [r for r in entries_with_gold if r["n_matched"] == 0]

    print(f"{'entry':8s} {'gold':>5s} {'matched':>8s} {'recall':>7s} {'extra':>6s} {'gold_ph':>8s} {'auto_ph':>8s} {'ph_ok':>6s}")
    for r in results:
        recall = f"{r['n_matched']}/{r['n_gold']}" if r['n_gold'] else "-"
        ph_ok_str = "" if r["ph_ok"] is None else ("Y" if r["ph_ok"] else "N")
        print(f"{r['entry_id']:8s} {r['n_gold']:5d} {r['n_matched']:8d} {recall:>7s} {r['n_extra']:6d} {str(r['gold_ph']):>8s} {str(r['auto_ph']):>8s} {ph_ok_str:>6s}")

    print("\n" + "=" * 78)
    print("SUMMARY (100-entry gold set)")
    print("=" * 78)
    if errs:
        print(f"Entries with errors/missing files: {len(errs)}")
        for r in errs:
            print(f"  {r['entry_id']}: {r['err']}")
    recall = total_matched / total_gold if total_gold else float("nan")
    print(f"Total gold components:        {total_gold}")
    print(f"Matched (recall):             {total_matched} ({recall:.1%})")
    print(f"Unmatched auto extras:        {total_extra}")
    print(f"pH correct:                   {ph_correct}/{len(ph_checked)} ({ph_correct/len(ph_checked):.1%})")
    print(f"Entries with 100% recall:     {perfect_entries}/{len(entries_with_gold)} ({perfect_entries/len(entries_with_gold):.1%})")
    print(f"Entries with 0% recall:       {len(zero_recall_entries)} -> {[r['entry_id'] for r in zero_recall_entries]}")


if __name__ == "__main__":
    main()
