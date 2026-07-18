#!/usr/bin/env python3
"""
extract_sections.py -- stage 1+2: get the crystallization text out of the papers.

Reads data/derived/recon_availability.csv, takes the entries reachable via
Europe PMC full-text XML, deduplicates to unique papers, then for each paper:

    1. fetches  .../{PMCID}/fullTextXML   (JATS, sections already tagged)
    2. finds the <sec> whose <title> names crystallization -- at any depth
    3. if there is none, falls back to the methods section but keeps ONLY the
       paragraphs that look like crystallization (a whole methods section is
       full of decoy concentrations from spectroscopy, synthesis, etc.)
    4. writes the text to data/derived/sections/{PMCID}.txt

Then reports how many papers give a passage with real concentrations, versus
how many defer to an earlier paper.

Usage:
    uv run src/extract_sections.py --limit 20 --email you@example.org
    uv run src/extract_sections.py --email you@example.org

Requires: requests
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import time
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass, asdict, fields
from pathlib import Path

import requests

FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
USER_AGENT = "hewl-crystallization-sections/0.2 (mailto:{email})"
SLEEP = 0.34

# --- section titles --------------------------------------------------------
# A section whose title names crystallization. Searched anywhere in the title,
# because headings like "Protein purification and crystallization" are common.
SEC_CRYST = re.compile(
    r"crystalli[sz]|crystal\s+growth|crystal\s+preparation|"
    r"crystal\s+production|growth\s+of\s+crystals",
    re.I,
)

# Fallback. ANCHORED with match() on the whole title -- an unanchored search
# for "experimental" matched things like "Validation in experimental practice".
# Optional leading numbering handles "2.1. Materials and Methods".
SEC_METHODS = re.compile(
    r"^\s*(?:\d+(?:\.\d+)*\.?\s*)?"
    r"(materials\s+and\s+methods|methods\s+and\s+materials|"
    r"experimental(\s+(section|procedures?|methods?|details))?|"
    r"methods?|materials)\s*\.?\s*$",
    re.I,
)

# --- paragraph filter for the fallback ------------------------------------
# Keeps only paragraphs that are plausibly about growing/handling crystals.
# This is the cheap stand-in for embedding-based retrieval.
PARA_CRYST = re.compile(
    r"crystalli[sz]|hanging[-\s]drop|sitting[-\s]drop|vapou?r[-\s]diffusion|"
    r"reservoir|precipitant|microbatch|counter[-\s]?diffusion|seed(ing|ed)|"
    r"crystals?\s+(were|was)\s+(grown|obtained|prepared|soaked|transferred|"
    r"harvested|mounted)|cryoprotect|flash[-\s](cool|froz)",
    re.I,
)

# --- is there a real concentration in the text? ---------------------------
CONC = re.compile(
    r"\d+(?:\.\d+)?\s*"
    r"(?:%|m\s*m|\u00b5m|\u03bcm|um|nm|\bm\b|mg\s*[/ ]\s*m[lL]|w\s*/\s*v|v\s*/\s*v)",
    re.I,
)

# --- does the paper punt to an earlier reference? -------------------------
DEFERS = re.compile(
    r"as\s+(described|reported|detailed|outlined|published)\s+"
    r"(previously|earlier|elsewhere|in|by)|"
    r"previously\s+(described|reported|published)|"
    r"according\s+to\s+the\s+(method|protocol|procedure)\s+of|"
    r"following\s+the\s+(method|protocol|procedure)\s+(of|described)",
    re.I,
)

# JATS subtrees to drop: LaTeX blocks leak \documentclass{...} into the text,
# and labels/xrefs are citation noise.
SKIP_TAGS = {"tex-math", "inline-formula", "disp-formula", "label", "xref"}


@dataclass
class Paper:
    pmcid: str = ""
    pmid: str = ""
    doi: str = ""
    year: str = ""
    n_entries: int = 0
    entry_ids: str = ""
    # outcome
    status: str = ""        # cryst_sec | methods_filtered | no_sections | fetch_failed
    sec_title: str = ""
    n_paras: int = 0
    n_chars: int = 0
    has_conc: bool = False
    n_conc: int = 0
    defers: bool = False
    txt_path: str = ""


# --------------------------------------------------------------------------
# input
# --------------------------------------------------------------------------

def load_papers(csv_path: Path) -> list[Paper]:
    """Collapse entries to unique papers, keeping the entry ids behind each."""
    groups: dict[str, list[dict]] = defaultdict(list)
    with csv_path.open() as fh:
        for row in csv.DictReader(fh):
            if row["route"] != "epmc_xml" or not row["pmcid"]:
                continue
            groups[row["pmcid"]].append(row)

    papers = []
    for pmcid, rows in groups.items():
        r0 = rows[0]
        papers.append(Paper(
            pmcid=pmcid,
            pmid=r0["pmid"],
            doi=r0["doi"],
            year=r0["year"],
            n_entries=len(rows),
            entry_ids=" ".join(sorted(r["entry_id"] for r in rows)),
        ))
    return sorted(papers, key=lambda p: p.pmcid)


# --------------------------------------------------------------------------
# fetch
# --------------------------------------------------------------------------

def fetch_xml(pmcid: str, session: requests.Session, cache: Path) -> str | None:
    cached = cache / f"{pmcid}.xml"
    if cached.exists():
        return cached.read_text()

    try:
        r = session.get(FULLTEXT.format(pmcid=pmcid), timeout=45)
        if r.status_code == 404:
            text = None
        else:
            r.raise_for_status()
            text = r.text
    except Exception as exc:
        print(f"  ! fetch failed {pmcid}: {exc}", file=sys.stderr)
        text = None
    time.sleep(SLEEP)

    if text:
        cached.write_text(text)
    return text


# --------------------------------------------------------------------------
# parse
# --------------------------------------------------------------------------

def node_text(el: ET.Element) -> str:
    """Text of an element, skipping SKIP_TAGS subtrees but keeping their tails."""
    out = []
    if el.tag not in SKIP_TAGS:
        if el.text:
            out.append(el.text)
        for child in el:
            out.append(node_text(child))
    if el.tail:
        out.append(el.tail)
    return "".join(out)


def sec_title(sec: ET.Element) -> str:
    t = sec.find("title")
    return " ".join(node_text(t).split()) if t is not None else ""


def sec_paragraphs(sec: ET.Element,
                   paragraph_filter: re.Pattern | None = None) -> list[str]:
    """Paragraphs of a section, optionally keeping only those that match."""
    out = []
    for p in sec.iter("p"):
        txt = " ".join(node_text(p).split())
        if not txt:
            continue
        if paragraph_filter and not paragraph_filter.search(txt):
            continue
        out.append(txt)
    return out


def find_section(root: ET.Element) -> tuple[str, str, list[str]]:
    """
    Return (status, title, paragraphs).

    A named crystallization section is taken whole. The methods fallback is
    paragraph-filtered, because most of a methods section is about something
    else entirely.
    """
    secs = list(root.iter("sec"))

    for sec in secs:
        title = sec_title(sec)
        if title and SEC_CRYST.search(title):
            return "cryst_sec", title, sec_paragraphs(sec)

    for sec in secs:
        title = sec_title(sec)
        if title and SEC_METHODS.match(title):
            paras = sec_paragraphs(sec, PARA_CRYST)
            if paras:
                return "methods_filtered", title, paras

    return "no_sections", "", []


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--recon", type=Path,
                    default=Path("data/derived/recon_availability.csv"))
    ap.add_argument("--outdir", type=Path,
                    default=Path("data/derived/sections"))
    ap.add_argument("--manifest", type=Path,
                    default=Path("data/derived/sections_manifest.csv"))
    ap.add_argument("--cache", type=Path, default=Path(".cache_fulltext"))
    ap.add_argument("--email", default="anonymous@example.org")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    if not args.recon.exists():
        sys.exit(f"not found: {args.recon}  (run recon_availability.py first)")

    papers = load_papers(args.recon)
    if args.limit:
        papers = papers[: args.limit]
    print(f"{len(papers)} unique papers on the XML route")

    args.cache.mkdir(parents=True, exist_ok=True)
    args.outdir.mkdir(parents=True, exist_ok=True)

    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT.format(email=args.email)

    for i, p in enumerate(papers, 1):
        xml = fetch_xml(p.pmcid, session, args.cache)
        if not xml:
            p.status = "fetch_failed"
            continue

        try:
            root = ET.fromstring(xml)
        except ET.ParseError as exc:
            print(f"  ! parse failed {p.pmcid}: {exc}", file=sys.stderr)
            p.status = "fetch_failed"
            continue

        p.status, p.sec_title, paras = find_section(root)

        if paras:
            text = "\n\n".join(paras)
            p.n_paras = len(paras)
            p.n_chars = len(text)
            hits = CONC.findall(text)
            p.n_conc = len(hits)
            p.has_conc = bool(hits)
            p.defers = bool(DEFERS.search(text))

            out = args.outdir / f"{p.pmcid}.txt"
            out.write_text(
                f"# {p.pmcid}  doi:{p.doi}  {p.year}\n"
                f"# entries: {p.entry_ids}\n"
                f"# section: {p.sec_title}   [{p.status}]\n\n{text}\n"
            )
            p.txt_path = str(out)

        if i % 25 == 0:
            print(f"  ...{i}/{len(papers)}")

    with args.manifest.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[f.name for f in fields(Paper)])
        w.writeheader()
        for p in papers:
            w.writerow(asdict(p))
    print(f"\nwrote {args.manifest}")
    print(f"wrote {len(list(args.outdir.glob('*.txt')))} section files "
          f"to {args.outdir}")

    report(papers)


def report(papers: list[Paper]) -> None:
    n = len(papers)
    if not n:
        return

    def pct(k, d=n):
        return f"{k:4d}  ({100 * k / d:5.1f}%)"

    by_status: dict[str, int] = defaultdict(int)
    for p in papers:
        by_status[p.status] += 1

    print(f"\n{'=' * 58}")
    print(f"papers                              {n:4d}")
    print("-" * 58)
    print(f"  named crystallization section     {pct(by_status['cryst_sec'])}")
    print(f"  methods, paragraph-filtered       {pct(by_status['methods_filtered'])}")
    print(f"  no usable sections                {pct(by_status['no_sections'])}")
    print(f"  fetch or parse failed             {pct(by_status['fetch_failed'])}")

    got = [p for p in papers if p.status in ("cryst_sec", "methods_filtered")]
    if got:
        print("-" * 58)
        print(f"of the {len(got)} with text:")
        print(f"  contains a concentration          "
              f"{pct(sum(p.has_conc for p in got), len(got))}")
        print(f"  defers to an earlier paper        "
              f"{pct(sum(p.defers for p in got), len(got))}")
        print(f"  usable (conc, no deferral)        "
              f"{pct(sum(p.has_conc and not p.defers for p in got), len(got))}")

        for status in ("cryst_sec", "methods_filtered"):
            sub = [p for p in got if p.status == status]
            if sub:
                lens = sorted(p.n_chars for p in sub)
                paras = sorted(p.n_paras for p in sub)
                print(f"\n  {status}: median {lens[len(lens) // 2]} chars, "
                      f"median {paras[len(paras) // 2]} paragraphs "
                      f"(range {lens[0]}-{lens[-1]})")

    entries = sum(p.n_entries for p in papers if p.has_conc and not p.defers)
    print("-" * 58)
    print(f"PDB entries covered by usable text  {entries:4d}")
    print("=" * 58)

    print("\nmost common section headings matched:")
    titles: dict[str, int] = defaultdict(int)
    for p in papers:
        if p.sec_title:
            titles[p.sec_title[:52]] += 1
    for t, c in sorted(titles.items(), key=lambda kv: -kv[1])[:12]:
        print(f"  {c:3d}  {t}")


if __name__ == "__main__":
    main()
