#!/usr/bin/env python3
"""
chem_identity.py -- shared chemistry helpers: buffer-system classification
and InChIKey resolution.

Extracted out of the retired migrate_gold.py so curate.py (live suggestions
while a curator types a component name) and the future stage-4 PDB-side
extractor can both use the same identity logic without duplicating it.

Identity by resolver, not by dictionary (CLAUDE.md rule 7): InChIKey for the
molecule, `system` for the buffer family. SYSTEM_MAP is a small chemical
grouping (~22 entries), not a spelling-variant table.
"""

from __future__ import annotations

import re
import sys
import time

# --------------------------------------------------------------------------
# buffer systems
#
# InChIKey gives molecular identity; it does NOT group "citric acid" with
# "sodium citrate", because they are genuinely different molecules. But both
# are the citrate buffer system, and the system is what you want to group on.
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
