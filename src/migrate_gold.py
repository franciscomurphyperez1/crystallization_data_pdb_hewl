#!/usr/bin/env python3
"""
migrate_gold.py -- reshape the hand-curated CSV into the component schema.

Input : manual_data_for_sampling.csv  (one row per PDB entry, wide)
Output: three tables

  gold_entries.csv     one row per PDB entry -- pH comparison, doi, note
  gold_papers.csv      one row per paper     -- the evidence spans, deduplicated
  gold_components.csv  one row per component -- THE table

Three changes over the wide format:

  1. `solution` is per-component, so the table goes long. A cryoprotectant and a
     precipitant in the same experiment came from different solutions; the wide
     format had nowhere to say so and it ended up in free-text notes.
  2. concentrations become conc_low / conc_high / conc_text instead of a
     midpoint. "2-6% NaCl" stored as 4% is a number that never existed.
  3. `inchikey` column, resolved from name (--resolve hits PubChem, cached).

Nothing is silently guessed: anything inferred from the Note column is marked
in `needs_review` with the reason.

Usage:
    uv run src/migrate_gold.py --in data/derived/manual_data_for_sampling.csv
    uv run src/migrate_gold.py --in ... --resolve --email you@example.org
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from dataclasses import dataclass, asdict, fields
from pathlib import Path

# --------------------------------------------------------------------------
# the wide columns, mapped to roles
# --------------------------------------------------------------------------

ROLE_COLUMNS = [
    # (role,             name column,            concentration column)
    ("buffer",           "Buffer",               "Buffer_conc_mM"),
    ("precipitant",      "Precipitating_agent",  "pa_conc_mM"),
    ("ligand",           "ligand",               "ligand_conc_mM"),
    ("additive",         "additive",             "additive_conc_mM"),
    ("cryoprotectant",   "cryoprotectant",       "cryo_conc_mM"),
    ("scavenger",        "scavenger",            "scavenger_conc_mM"),
]

# What the PAPER said the solution was. Not an interpretation of where the
# molecule ended up -- papers report reservoir, drop, mother liquor or protein
# stock interchangeably, and those are different numbers. Default is
# "unspecified": most papers genuinely do not say, and guessing "reservoir"
# would be an assumption stored as if it were data.
REPORTED_AS = ["reservoir", "drop", "mother_liquor", "protein_stock",
               "cryo_soak", "ligand_soak", "unspecified"]

DEFAULT_REPORTED_AS = {
    "buffer": "unspecified",
    "precipitant": "unspecified",
    "ligand": "unspecified",
    "additive": "unspecified",
    "cryoprotectant": "cryo_soak",     # the role itself implies this one
    "scavenger": "unspecified",
}

# Authors write names, curators write formulae. Search for both.
SYNONYMS = {
    "nacl":       ["sodium chloride", "NaCl"],
    "nabr":       ["sodium bromide", "NaBr"],
    "nano3":      ["sodium nitrate", "NaNO3"],
    "nai":        ["sodium iodide", "NaI"],
    "nach3coo":   ["sodium acetate", "acetate", "NaOAc", "CH3COONa"],
    "mpd":        ["MPD", "2-methyl-2,4-pentanediol", "methylpentanediol"],
    "peg":        ["PEG", "polyethylene glycol"],
    "urea":       ["urea"],
    "glycerol":   ["glycerol"],
    "ethylene glycol": ["ethylene glycol", "EDO"],
}

# Anything grouped by buffer system can be searched by the system name too.
SYSTEM_SYNONYMS = {
    "acetate":  ["sodium acetate", "acetate", "acetic acid"],
    "citrate":  ["sodium citrate", "citrate", "citric acid"],
    "phosphate": ["phosphate"],
    "formate":  ["formate", "formic acid"],
}


def search_terms(name: str, system: str) -> list[str]:
    """Every string worth looking for when hunting the verbatim value."""
    terms = [name]
    terms += SYNONYMS.get(name.lower().strip(), [])
    terms += SYSTEM_SYNONYMS.get(system, [])
    m = POLYMER.search(name)
    if m:
        terms += ["PEG", "polyethylene glycol"]
    # longest first: "sodium acetate" should win over "acetate"
    return sorted({t for t in terms if t and len(t) > 1}, key=len, reverse=True)

# --------------------------------------------------------------------------
# buffer systems
#
# InChIKey gives molecular identity; it does NOT group "citric acid" with
# "sodium citrate", because they are genuinely different molecules. But both
# are the citrate buffer system, and the system is what you want to group on.
# Small controlled vocabulary, chemical rather than orthographic -- this is not
# a spelling-variant dictionary.
# --------------------------------------------------------------------------

SYSTEM_MAP = [
    ("acetate",     r"acetate|acetic\s*acid|ch3coo|c2h3o2|\bnaoac\b|\bkoac\b"),
    ("citrate",     r"citrate|citric\s*acid"),
    ("phosphate",   r"phosphate|\bh2po4\b|\bhpo4\b|\bpo4\b"),
    ("HEPES",       r"\bhepes\b"),
    ("Tris",        r"\btris\b(?!odium)|tris[-\s]?hcl|trizma"),
    ("MES",         r"\bmes\b"),
    ("bis-Tris",    r"bis[-\s]?tris"),
    ("MOPS",        r"\bmops\b"),
    ("PIPES",       r"\bpipes\b"),
    ("CAPS",        r"\bcaps\b"),
    ("CHES",        r"\bches\b"),
    ("imidazole",   r"imidazol"),
    ("cacodylate",  r"cacodylate"),
    ("succinate",   r"succinate|succinic\s*acid"),
    ("malate",      r"\bmalate\b|malic\s*acid"),
    ("maleate",     r"maleate|maleic\s*acid"),
    ("borate",      r"borate|boric\s*acid"),
    ("glycine",     r"\bglycine\b"),
    ("formate",     r"formate|formic\s*acid"),
    ("Tricine",     r"tricine"),
    ("Bicine",      r"bicine"),
    ("ammonium",    r"ammonium\s+(sulfate|sulphate)"),
]
SYSTEM_MAP = [(name, re.compile(pat, re.I)) for name, pat in SYSTEM_MAP]

# Polydisperse polymers have no single InChIKey. Capture the nominal MW instead,
# which is the number that actually matters for a precipitant.
POLYMER = re.compile(
    r"\b(peg|polyethylene\s*glycol|ppg|polypropylene\s*glycol|jeffamine|"
    r"peg\s*mme|pluronic)\b[\s,]*(?:mme\s*)?([\d]{2,5})\s*(k)?",
    re.I,
)


def classify(name: str) -> tuple[str, str]:
    """Return (buffer_system, polymer_mw). Either may be empty."""
    system = ""
    for sysname, pat in SYSTEM_MAP:
        if pat.search(name):
            system = sysname
            break

    mw = ""
    m = POLYMER.search(name)
    if m:
        mw = m.group(2)
        if m.group(3):                    # "PEG 8K"
            mw = str(int(mw) * 1000)
    return system, mw


# --------------------------------------------------------------------------
# note-driven overrides
#
# These patterns were written by reading the existing Note column. They set the
# solution AND flag the row, because a regex over free text is a starting point
# for a human, not a substitute for one.
# --------------------------------------------------------------------------

NOTE_RULES = [
    (re.compile(r"from\s+soaking\s+solution.*not\s+in\s+(the\s+)?crystalli", re.I),
     "soak", "note says soaking solution, not the drop"),
    (re.compile(r"cryoprotectant\s+dip.*not\s+in\s+(the\s+)?crystalli", re.I),
     "cryo", "note says cryoprotectant dip, not the drop"),
    (re.compile(r"\bsoak(ed|ing)?\b", re.I),
     "soak", "note mentions soaking"),
    (re.compile(r"dissolved\s+in\s+[\d.]+\s*\S*\s*(DMSO|MeOH|methanol|ethanol)", re.I),
     "", "note says compound was dissolved in an organic solvent first"),
]

MIDPOINT = re.compile(r"midpoint\s+of\s+(the\s+)?reported\s+range", re.I)
NOT_STATED = re.compile(r"pH\s+not\s+stated\s+in\s+(the\s+)?paper", re.I)
DEHYDRATED = re.compile(r"dehydrat", re.I)
HEAVY_WATER = re.compile(r"\bpD\b|D2O", re.I)


# --------------------------------------------------------------------------
# records
# --------------------------------------------------------------------------

@dataclass
class Entry:
    entry_id: str = ""
    title: str = ""
    pdb_ph: str = ""
    paper_ph: str = ""
    ph_agrees: str = ""          # yes | no | uncomparable
    ph_is_pd: str = ""           # heavy water: pD, not pH
    doi: str = ""
    author_year: str = ""
    note: str = ""


@dataclass
class Paper:
    doi: str = ""
    author_year: str = ""
    n_entries: int = 0
    entry_ids: str = ""
    evidence: str = ""
    evidence_source: str = ""    # xml_section | hand_pasted | none


@dataclass
class Component:
    entry_id: str = ""
    title: str = ""
    doi: str = ""
    role: str = ""               # buffer | precipitant | ligand | additive |
                                 # cryoprotectant | scavenger
    name_raw: str = ""
    inchikey: str = ""
    system: str = ""             # buffer system: acetate, citrate, ...
    polymer_mw: str = ""         # PEG/Jeffamine nominal MW, no InChIKey exists
    conc_low: str = ""           # equal to conc_high for a single value
    conc_high: str = ""
    conc_unit: str = "mM"
    conc_text: str = ""          # verbatim, when recoverable
    reported_as: str = ""        # what the PAPER called the solution
    ph: str = ""
    source: str = "paper"        # this whole table is hand-read from papers
    evidence_ref: str = ""       # doi -- full span lives in gold_papers.csv
    needs_review: str = ""       # non-empty = a human should look


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def clean(s: str | None) -> str:
    return (s or "").strip().strip('"').strip()


def norm_doi(s: str) -> str:
    s = clean(s).lower()
    for prefix in ("https://doi.org/", "http://doi.org/", "doi:"):
        if s.startswith(prefix):
            s = s[len(prefix):]
    return s


def reported_as_for(role: str, note: str) -> tuple[str, str]:
    """Return (reported_as, review_reason)."""
    for pattern, value, reason in NOTE_RULES:
        if pattern.search(note):
            if role in ("ligand", "additive", "cryoprotectant", "scavenger"):
                mapped = {"soak": "ligand_soak", "cryo": "cryo_soak"}.get(value, "")
                return (mapped or DEFAULT_REPORTED_AS[role], reason)
            return (DEFAULT_REPORTED_AS[role], f"note on this entry: {reason}")
    return (DEFAULT_REPORTED_AS[role], "")


def find_range(terms: list[str], evidence: str) -> str:
    """
    Look for a verbatim concentration next to any of `terms` in the span.
    Conservative: returns '' unless it finds something clean.
    """
    for term in terms:
        hit = _find_one(term, evidence)
        if hit:
            return hit
    return ""


def _find_one(name: str, evidence: str) -> str:
    if not name or not evidence:
        return ""
    stem = re.escape(name)
    pat = re.compile(
        r"([\d.]+\s*(?:[-\u2013\u2212]\s*[\d.]+)?\s*"
        r"(?:%\s*\([wv]/[wv]\)|%|mM|M|mg\s*ml)[^,.;)]{0,12}?)\s*" + stem,
        re.I,
    )
    m = pat.search(evidence)
    if m:
        return " ".join(m.group(1).split())
    # try the other order: "NaCl 0.5 M"
    pat2 = re.compile(
        stem + r"[^,.;)]{0,12}?\s*([\d.]+\s*(?:[-\u2013\u2212]\s*[\d.]+)?\s*"
        r"(?:%\s*\([wv]/[wv]\)|%|mM|M|mg\s*ml))",
        re.I,
    )
    m = pat2.search(evidence)
    return " ".join(m.group(1).split()) if m else ""


# --------------------------------------------------------------------------
# PubChem (optional)
# --------------------------------------------------------------------------

PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
           "{name}/property/InChIKey/JSON")

# names that PubChem will not resolve, or resolves wrongly, for our vocabulary
MANUAL_INCHIKEY = {
    "nach3coo": "VMHLLURERBWHNL-UHFFFAOYSA-M",   # sodium acetate
    "sodium acetate": "VMHLLURERBWHNL-UHFFFAOYSA-M",
    "nacl": "FAPWRFPIFSIZLT-UHFFFAOYSA-M",
    "nabr": "JHJLBTNAGRQEKS-UHFFFAOYSA-M",
    "nano3": "VWDWKYIASSYTQR-UHFFFAOYSA-N",
}


def resolve_inchikey(name: str, cache: dict, email: str) -> str:
    key = name.lower().strip()
    if not key:
        return ""
    if key in MANUAL_INCHIKEY:
        return MANUAL_INCHIKEY[key]
    if key in cache:
        return cache[key]

    try:
        import requests
        from urllib.parse import quote
        r = requests.get(
            PUBCHEM.format(name=quote(key)),
            headers={"User-Agent": f"hewl-gold/0.1 (mailto:{email})"},
            timeout=30,
        )
        if r.status_code == 200:
            props = r.json()["PropertyTable"]["Properties"]
            out = props[0].get("InChIKey", "") if props else ""
        else:
            out = ""
    except Exception as exc:
        print(f"  ! PubChem failed for {name}: {exc}", file=sys.stderr)
        out = ""
    time.sleep(0.25)

    cache[key] = out
    return out


# --------------------------------------------------------------------------
# evidence from the fetched sections
#
# Any gold DOI that the XML pipeline already reached has clean, tagged text on
# disk. That beats copy-paste from a PDF: no OCR damage, and it is the SAME
# text the automatic extractor will see, which is what makes the comparison
# fair. Only DOIs the pipeline missed need a hand-pasted span.
# --------------------------------------------------------------------------

def load_section_text(manifest: Path, sections: Path) -> dict[str, str]:
    if not manifest.exists():
        return {}
    out = {}
    for m in csv.DictReader(manifest.open()):
        doi = norm_doi(m.get("doi", ""))
        txt = sections / f"{m.get('pmcid', '')}.txt"
        if doi and txt.exists():
            body = txt.read_text()
            # drop the "# ..." header lines written by extract_sections.py
            body = "\n".join(l for l in body.splitlines()
                              if not l.startswith("#")).strip()
            if body:
                out[doi] = body
    return out


# --------------------------------------------------------------------------
# migrate
# --------------------------------------------------------------------------

def migrate(rows: list[dict],
            section_text: dict[str, str] | None = None,
            ) -> tuple[list[Entry], list[Paper], list[Component]]:
    section_text = section_text or {}
    entries: list[Entry] = []
    components: list[Component] = []
    papers: dict[str, Paper] = {}

    for row in rows:
        entry_id = clean(row.get("entry_id"))
        doi = norm_doi(row.get("Doi", ""))
        note = clean(row.get("Note"))
        pdb_ph = clean(row.get("pH"))
        paper_ph = clean(row.get("paper_pH"))

        # ---- entry-level ------------------------------------------------
        agrees = "uncomparable"
        if pdb_ph and paper_ph:
            try:
                agrees = "yes" if abs(float(pdb_ph) - float(paper_ph)) <= 0.05 else "no"
            except ValueError:
                agrees = "uncomparable"

        entries.append(Entry(
            entry_id=entry_id,
            title=clean(row.get("title")),
            pdb_ph=pdb_ph,
            paper_ph=paper_ph,
            ph_agrees=agrees,
            ph_is_pd="yes" if HEAVY_WATER.search(note) else "",
            doi=doi,
            author_year=clean(row.get("AuthorYear")),
            note=note,
        ))

        # ---- paper-level evidence, deduplicated --------------------------
        spans = [clean(row.get("Paragraph1")), clean(row.get("Paragraph2"))]
        pasted = "\n\n".join(s for s in spans if s)
        fetched = section_text.get(doi, "")
        evidence = fetched or pasted
        source = "xml_section" if fetched else ("hand_pasted" if pasted else "none")

        if doi:
            p = papers.setdefault(doi, Paper(
                doi=doi, author_year=clean(row.get("AuthorYear"))))
            p.n_entries += 1
            p.entry_ids = " ".join(sorted(set(p.entry_ids.split()) | {entry_id}))
            if evidence and len(evidence) > len(p.evidence):
                p.evidence = evidence
                p.evidence_source = source

        # ---- components ---------------------------------------------------
        for role, name_col, conc_col in ROLE_COLUMNS:
            name = clean(row.get(name_col))
            if not name:
                continue

            conc = clean(row.get(conc_col))
            system, polymer_mw = classify(name)
            reported_as, review = reported_as_for(role, note)

            reasons = [review] if review else []
            conc_low = conc_high = conc

            if MIDPOINT.search(note):
                reasons.append("stored value was a midpoint, recover the range")
                conc_low = conc_high = ""

            verbatim = find_range(search_terms(name, system), evidence)
            if verbatim:
                # a verbatim hit containing a dash is a range the midpoint hid
                if re.search(r"[-\u2013\u2212]", verbatim):
                    reasons.append("verbatim text is a range")
            elif conc:
                reasons.append("no evidence span for this entry" if not evidence
                               else "span present but no verbatim concentration")

            if role == "buffer" and NOT_STATED.search(note):
                reasons.append("pH not stated in the paper")

            components.append(Component(
                entry_id=entry_id,
                title=clean(row.get("title")),
                doi=doi,
                role=role,
                name_raw=name,
                system=system,
                polymer_mw=polymer_mw,
                conc_low=conc_low,
                conc_high=conc_high,
                conc_text=verbatim,
                reported_as=reported_as,
                ph=paper_ph if role == "buffer" else "",
                evidence_ref=doi,
                needs_review="; ".join(r for r in reasons if r),
            ))

    return entries, sorted(papers.values(), key=lambda p: p.doi), components


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def write(path: Path, records, cls) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[f.name for f in fields(cls)])
        w.writeheader()
        for r in records:
            w.writerow(asdict(r))
    print(f"  wrote {path}  ({len(records)} rows)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="infile", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, default=Path("data/derived"))
    ap.add_argument("--resolve", action="store_true",
                    help="look up InChIKeys via PubChem")
    ap.add_argument("--email", default="anonymous@example.org")
    ap.add_argument("--cache", type=Path, default=Path(".cache_inchikey.json"))
    ap.add_argument("--manifest", type=Path,
                    default=Path("data/derived/sections_manifest.csv"),
                    help="use fetched XML sections as evidence where available")
    ap.add_argument("--sections", type=Path,
                    default=Path("data/derived/sections"))
    ap.add_argument("--no-sections", action="store_true")
    args = ap.parse_args()

    rows = list(csv.DictReader(args.infile.open()))
    print(f"read {len(rows)} rows from {args.infile}")

    section_text = ({} if args.no_sections
                    else load_section_text(args.manifest, args.sections))
    if section_text:
        print(f"{len(section_text)} papers with fetched XML text available")

    entries, papers, components = migrate(rows, section_text)

    if args.resolve:
        cache = json.loads(args.cache.read_text()) if args.cache.exists() else {}
        names = sorted({c.name_raw for c in components})
        print(f"resolving {len(names)} distinct names via PubChem...")
        for c in components:
            c.inchikey = resolve_inchikey(c.name_raw, cache, args.email)
        args.cache.write_text(json.dumps(cache, indent=2))
        hit = sum(1 for c in components if c.inchikey)
        print(f"  {hit}/{len(components)} components resolved")

    write(args.outdir / "gold_entries.csv", entries, Entry)
    write(args.outdir / "gold_papers.csv", papers, Paper)
    write(args.outdir / "gold_components.csv", components, Component)

    # ---- summary ---------------------------------------------------------
    print(f"\n{'=' * 56}")
    print(f"entries        {len(entries):4d}")
    print(f"papers         {len(papers):4d}")
    print(f"components     {len(components):4d}")
    print("-" * 56)

    from collections import Counter
    for role, k in Counter(c.role for c in components).most_common():
        print(f"  {role:<16} {k:4d}")

    print("-" * 56)
    for sol, k in Counter(c.reported_as for c in components).most_common():
        print(f"  reported_as={sol or '(unset)':<16} {k:4d}")

    print("-" * 56)
    for sysname, k in Counter(c.system for c in components if c.system).most_common():
        print(f"  system={sysname:<14} {k:4d}")
    poly = [c for c in components if c.polymer_mw]
    if poly:
        print(f"  polymers (no InChIKey) {len(poly):4d}  "
              f"MW {sorted({c.polymer_mw for c in poly})}")
    unclassified = [c for c in components
                    if not c.system and not c.polymer_mw and not c.inchikey]
    if unclassified:
        print(f"  UNCLASSIFIED           {len(unclassified):4d}  "
              f"{sorted({c.name_raw for c in unclassified})}")

    print("-" * 56)
    for src, k in Counter(p.evidence_source for p in papers).most_common():
        print(f"  evidence={src or '(none)':<14} {k:4d} papers")

    print("-" * 56)
    ph = Counter(e.ph_agrees for e in entries)
    print(f"  pH agrees      {ph['yes']:4d}")
    print(f"  pH disagrees   {ph['no']:4d}")
    print(f"  uncomparable   {ph['uncomparable']:4d}")

    review = [c for c in components if c.needs_review]
    print("-" * 56)
    print(f"  needs review   {len(review):4d}  of {len(components)}")
    for reason, k in Counter(
            r for c in review for r in c.needs_review.split("; ")).most_common():
        print(f"     {k:3d}  {reason}")
    print("=" * 56)


if __name__ == "__main__":
    main()
