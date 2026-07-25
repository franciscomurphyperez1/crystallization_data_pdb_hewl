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
    r"(materials\s+(and|&)\s+methods|methods\s+(and|&)\s+materials|"
    r"experimental(\s+(section|procedures?|methods?|details))?|"
    r"methods?|materials)\s*\.?\s*$",
    re.I,
)

# Subsection categories inside a Methods-like section, used to widen capture
# beyond just the narrowly crystallization-titled child (see the "protein-prep
# sentence sits in the previous subsection" mistake in CLAUDE.md). Matched the
# same way as SEC_METHODS -- anchored against the whole subsection title.
SEC_PROTEIN_PREP = re.compile(
    r"^\s*(?:\d+(?:\.\d+)*\.?\s*)?"
    r"(reagents,?\s+buffers,?\s+and\s+protein\s+preparation|"
    r"protein\s+(preparation|expression(\s+and\s+purification)?|production)|"
    r"(sample|reagents?)\s+preparation|reagents|materials)\s*\.?\s*$",
    re.I,
)

# Paragraphs naming the protein directly -- used to highlight (never to drop)
# the HEWL-relevant sentences inside a subsection shared with other proteins
# (multi-protein papers like Koelmel et al. 2021's HEWL + p62 PH).
# CEWL = "chicken egg-white lysozyme", the same protein as HEWL ("hen") --
# some papers (e.g. Sutton, Black et al. 2013, PMC3852651 / 4H94's family)
# use CEWL as their own abbreviation throughout and never spell out
# "lysozyme" in the crystallization text itself.
HEWL_MENTION = re.compile(r"\bHEWL\b|\blysozyme\b|\bHEL\b|\bCEWL\b", re.I)

# A Results/Discussion subsection can be titled "Crystallisation with X at the
# Y region" or "Structures ... Obtained by Cocrystallization" -- narrative
# explanation of why/how crystals formed, not the growth recipe -- and SEC_CRYST
# matches it just as readily as a real Methods subsection like "Protein
# crystallisation". Confirmed twice (4PHI, 7BEB): the real recipe sits in an
# "Experimental Section" / "Materials and Methods" elsewhere in the same paper,
# never reached because the narrative match already returned. A SEC_CRYST match
# is only trusted if none of its ancestors look like one of these.
SEC_NARRATIVE_EXCLUDE = re.compile(
    r"^\s*(?:\d+(?:\.\d+)*\.?\s*)?"
    r"(results(\s+and\s+discussion)?|discussion|conclusions?|summary)\s*\.?\s*$",
    re.I,
)

# --- is there a real concentration in the text? ---------------------------
# NOTE: an earlier version used \bm\b for molar, which can never match "0.1M"
# because there is no word boundary between a digit and a letter. Tables write
# it unspaced, so molar concentrations were being missed wholesale.
# Order matters: mM before M, and M(?![a-zA-Z]) stops "mg"/"min" matching.
CONC = re.compile(
    r"\d+(?:\.\d+)?\s*"
    r"(?:%|mM|[\u00b5\u03bcu]M|nM|M(?![a-zA-Z])|mg\s*[/ ]?\s*m[lL]|w/v|v/v)",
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
# and <label> is redundant with the containing element's own visible number.
# <xref> is handled separately (see should_skip_xref) -- a bibliographic
# citation xref's inner text is just a citation marker, but a table/figure
# xref's inner text is the actual visible number a reader sees ("Table
# <xref ref-type="table">1</xref>." must keep the "1", or every "Table N" /
# "Fig. N" in-text reference in the corpus silently loses its number).
SKIP_TAGS = {"tex-math", "inline-formula", "disp-formula", "label"}


def should_skip_xref(el: ET.Element) -> bool:
    return el.tag == "xref" and el.get("ref-type") == "bibr"


@dataclass
class Anchor:
    """Text found elsewhere in the paper that names a specific PDB entry."""
    entry_id: str = ""
    pmcid: str = ""
    doi: str = ""
    kind: str = ""          # table | frontmatter | paragraph | caption
    label: str = ""         # table row/column header, when there is one
    text: str = ""
    has_conc: bool = False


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
    n_anchors: int = 0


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
    """Text of an element, skipping SKIP_TAGS/bibliographic-xref subtrees but
    keeping their tails."""
    out = []
    if el.tag not in SKIP_TAGS and not should_skip_xref(el):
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


def sec_paragraphs(sec: ET.Element) -> list[str]:
    """
    Every paragraph of a section, recursively, unfiltered -- see
    find_section's docstring for why this project stopped trying to guess
    relevance at extraction time.

    A paragraph opening with a <bold>Run-in Label:</bold> gets that label
    split onto its own "## Label" line -- some journals' "Experimental
    Section" (e.g. 4PHI's, Wiley/ChemBioChem-style) uses bold run-in labels
    like "Protein crystallisation:" instead of real XML subsections, and
    without this they'd render as part of the flowing prose instead of
    standing out as structure.

    A genuine nested <sec><title> child gets the same "## Label" treatment,
    recursively -- a direct sec.iter("p") would otherwise flatten every
    descendant paragraph into one unlabeled list regardless of depth.

    A <p> can also sit inside a non-<sec> container -- a <table-wrap>'s
    <caption>, a <fn-group>, a <boxed-text> -- and still matter (PMC10619457's
    "All values are given as final concentrations after 1:1 mixing..." is a
    table caption's <p>, not a stray aside). Recurse into those too, just
    without adding a "## Label" for them.
    """
    def walk(el: ET.Element, out: list[str]) -> None:
        for child in el:
            if child.tag == "p":
                txt = " ".join(node_text(child).split())
                if not txt:
                    continue
                first = next(iter(child), None)
                if (not (child.text or "").strip() and first is not None
                        and first.tag == "bold"
                        and (first.text or "").strip().endswith(":")
                        and txt.startswith((first.text or "").strip())):
                    label = (first.text or "").strip().rstrip(":").strip()
                    rest = txt[len((first.text or "").strip()):].strip()
                    out.append(f"## {label}")
                    if rest:
                        out.append(rest)
                    continue
                out.append(txt)
            elif child.tag == "sec":
                nested: list[str] = []
                walk(child, nested)
                if nested:
                    title = sec_title(child)
                    if title:
                        out.append(f"## {title}")
                    out.extend(nested)
            else:
                walk(child, out)

    out: list[str] = []
    walk(sec, out)
    return out


def build_parent_map(root: ET.Element) -> dict[ET.Element, ET.Element]:
    """xml.etree gives no parent pointers; build one for the ancestor check."""
    return {c: p for p in root.iter() for c in p}


def has_narrative_ancestor(sec: ET.Element, parent_map: dict) -> bool:
    """True if any ancestor <sec> is titled Results/Discussion/Conclusion --
    a crystallization-titled subsection inside one of these is narrative
    explanation, not the growth recipe (see SEC_NARRATIVE_EXCLUDE)."""
    cur = parent_map.get(sec)
    while cur is not None:
        if cur.tag == "sec":
            title = sec_title(cur)
            if title and SEC_NARRATIVE_EXCLUDE.match(title):
                return True
        cur = parent_map.get(cur)
    return False


def tag_hewl_paragraphs(paras: list[str]) -> list[str]:
    """Prefix paragraphs naming HEWL/lysozyme/HEL with a plain-text tag, so a
    multi-protein paper's other-protein paragraphs are easy to skim past
    without deleting them (rule 5 -- nothing gets silently dropped)."""
    return [f"[HEWL] {p}" if HEWL_MENTION.search(p) else p for p in paras]


def widen_to_sibling_subsections(cryst_sec: ET.Element, title: str,
                                  parent_map: dict) -> tuple[str, list[str]]:
    """
    A crystallization-titled subsection's own text often isn't self-contained
    -- the actual protein-buffer recipe can sit as the last sentence of the
    PRECEDING "Reagents/protein preparation" subsection (multi-protein papers
    describe every protein's prep in one shared subsection), and cryo/soak
    timing can sit in a FOLLOWING subsection with a paper-specific title
    that doesn't match any recognized category ("Single Crystal XRD and NMS
    of Macroscopic Crystals", PMC12337315/9ORV's family -- the X-ray source
    and a cross-referenced ligand-soak duration both live there, under a
    title no regex could reasonably anticipate).

    Forward widening runs through every remaining sibling up to a narrative
    boundary (Results/Discussion) or the end of the sibling list, and every
    included sibling is taken in full -- no keyword filtering of any kind.
    Deliberate: guessing which subsection title "deserves trust" is the
    same whack-a-mole this project keeps losing (see find_section's
    docstring). The [HEWL] tag (tag_hewl_paragraphs, highlighted inline in
    curate.py) is the actual noise filter -- the extractor's job is to not
    lose anything plausibly relevant, not to pre-judge relevance itself.
    """
    parent = parent_map.get(cryst_sec)
    if parent is None or parent.tag != "sec":
        return title, tag_hewl_paragraphs(sec_paragraphs(cryst_sec))

    siblings = [c for c in parent if c.tag == "sec"]
    if cryst_sec not in siblings:
        return title, tag_hewl_paragraphs(sec_paragraphs(cryst_sec))
    idx = siblings.index(cryst_sec)

    start = idx
    while start > 0 and SEC_PROTEIN_PREP.match(sec_title(siblings[start - 1])):
        start -= 1

    end = idx
    while (end + 1 < len(siblings)
           and not SEC_NARRATIVE_EXCLUDE.match(sec_title(siblings[end + 1]))):
        end += 1

    if start == idx and end == idx:
        return title, tag_hewl_paragraphs(sec_paragraphs(cryst_sec))  # nothing to widen

    titles = []
    paras = []
    multi = (end - start) > 0
    for sec in siblings[start:end + 1]:
        sub_title = sec_title(sec)
        titles.append(sub_title)
        sub_paras = tag_hewl_paragraphs(sec_paragraphs(sec))
        # A sibling that contributed nothing gets
        # no "## Title" line either -- a dangling empty header is pure noise,
        # and with forward-widening now running through every sibling up to
        # the narrative boundary, most siblings in a multi-technique paper
        # DO end up empty (PMC12337315: MicroED Data Processing, nMS of
        # On-Grid Material, gel electrophoresis, protein-ligand binding --
        # none relevant to HEWL crystallization chemistry).
        if not sub_paras:
            continue
        if multi:
            paras.append(f"## {sub_title}")
        paras.extend(sub_paras)
    return " / ".join(titles), paras


TABLE_REF = re.compile(r"\bTables?\s+((?:\d+\s*(?:,|and)\s*)*\d+)", re.I)


TABLE_LABEL_NUM = re.compile(r"(\d+)")


def _tables_by_number(root: ET.Element) -> dict[str, ET.Element]:
    out: dict[str, ET.Element] = {}
    for tw in root.iter("table-wrap"):
        lbl = tw.find("label")
        if lbl is None:
            continue
        m = TABLE_LABEL_NUM.search("".join(lbl.itertext()))
        if m:
            out.setdefault(m.group(1), tw)
    return out


def resolve_table_references(paras: list[str], root: ET.Element) -> list[str]:
    """
    A crystallization paragraph often says "conditions are listed in Table
    N" instead of restating them. Inline the actual table -- caption plus
    full grid, rendered as markdown via table_as_text() -- right after the
    referencing sentence, not just a "see Table N" pointer. An earlier
    version stopped at the pointer because a rendered grid looked
    unreadable word-wrapped in curate.py's terminal UI, but that concern
    doesn't apply to LLM input, and PMC10619457's Table 1 is the case that
    proves the pointer alone actively misleads: its caption claims "final
    concentrations after 1:1 mixing," but the grid shows the
    crystallization buffer used at 40%/35%(v/v) depending on the row --
    an extractor with only the caption sentence has no way to know the
    28%/8% recipe stated in prose is an undiluted stock, not the entry's
    own final concentration. Falls back to the old pointer-only callout if
    the referenced table can't be found by label (rare, but a missing
    table shouldn't crash the whole paper's extraction).

    Not scoped to [HEWL]-tagged paragraphs: tried that first, but a sentence
    can reference a table without repeating the protein name in that exact
    sentence (confirmed on 4PHI, single-protein -- its "Data collection...
    Table 1" sentence never says HEWL/lysozyme, so scoping silently dropped
    a real reference). A multi-protein paper occasionally pulling in an
    unrelated table too (7BMO's Table 7) is a smaller cost than that.
    """
    tables_by_num = _tables_by_number(root)
    seen: set[str] = set()
    callouts = []
    for p in paras:
        for sent in SENT_SPLIT.split(p):
            m = TABLE_REF.search(sent)
            if not m:
                continue
            for n in re.split(r"\s*(?:,|and)\s*", m.group(1)):
                if not n or n in seen:
                    continue
                seen.add(n)
                tw = tables_by_num.get(n)
                rendered = table_as_text(tw) if tw is not None else ""
                if rendered:
                    callouts.append(f"# --- reference: {sent.strip()} ---\n{rendered}")
                else:
                    callouts.append(f"# --- see Table {n} ---\n{sent.strip()}\n# ---")
    return paras + callouts

def find_section(root: ET.Element) -> tuple[str, str, list[str]]:
    """
    Return (status, title, paragraphs).

    Deliberately not keyword-filtered: a crystallization- or methods-titled
    section is taken whole, recursively, regardless of what its subsections
    are titled or whether their content "looks like" chemistry by keyword.
    Earlier versions tried to guess relevance per-subsection-title
    (SEC_PROTEIN_PREP/SEC_DATA_COLLECTION/SEC_SAMPLE_MOUNTING, an
    ever-growing regex whack-a-mole) or per-paragraph (PARA_CRYST keyword
    matching, which silently drops a relevant sentence that happens not to
    contain a recognized trigger word -- confirmed repeatedly: 4PHI's
    protein-stock buffer, PMC7919407/7CDO's PVA mounting gel, PMC12337315/
    9ORV's Cu Ka wavelength and ligand-soak recipe, both scattered under
    paper-specific titles no regex could anticipate). Filtering that
    way means the curator never sees what was dropped and can't correct it.
    Extracting broadly and tagging every mention of the target protein
    (tag_hewl_paragraphs / HEWL_MENTION, highlighted inline in curate.py)
    puts relevance judgment where it belongs -- with the curator looking at
    a highlighted document, not with a regex guessing blind.
    """
    secs = list(root.iter("sec"))
    parent_map = build_parent_map(root)

    for sec in secs:
        title = sec_title(sec)
        if title and SEC_CRYST.search(title) and not has_narrative_ancestor(sec, parent_map):
            wide_title, paras = widen_to_sibling_subsections(sec, title, parent_map)
            paras = resolve_table_references(paras, root)
            return "cryst_sec", wide_title, paras

    for sec in secs:
        title = sec_title(sec)
        if title and SEC_METHODS.match(title):
            paras = sec_paragraphs(sec)
            if paras:
                paras = tag_hewl_paragraphs(paras)
                paras = resolve_table_references(paras, root)
                return "methods_filtered", title, paras

    return "no_sections", "", []


# --------------------------------------------------------------------------
# entry anchoring
#
# A paper that deposits several structures usually says which is which -- but
# not in the methods section. It says it in Table 1 (a column or row per PDB
# code), or in the IUCr-style "PDB references:" front-matter block, or in a
# passing sentence. The section extractor only reads <p> inside <sec>, so all
# of that was being thrown away. This pass scans the WHOLE document for the
# entry ids we already know belong to the paper, and keeps their context.
# --------------------------------------------------------------------------

SENT_SPLIT = re.compile(r"(?<=[.;])\s+(?=[A-Z0-9(])")

# Table rows worth keeping. Word-bounded: an earlier version used a bare "drop"
# and matched "Hydrophobic" and "Droplet transport distance".
ANCHOR_LABEL = re.compile(
    r"crystalli\w*\s+(condition|solution|buffer|temp)|"
    r"^\s*conditions?\b|precipitant|\bbuffer\b|cryoprotect|"
    r"reservoir|mother\s+liquor|\bpH\b|\bdrop\b|\bsoak",
    re.I,
)


def table_grid(tw: ET.Element) -> list[list[str]]:
    """Flatten a JATS table into a rectangular grid of cell strings."""
    grid = []
    for tr in tw.iter("tr"):
        row = []
        for cellel in tr:
            if cellel.tag in ("td", "th"):
                txt = " ".join(node_text(cellel).split())
                row.append(txt)
                try:
                    span = int(cellel.get("colspan", "1") or 1)
                except ValueError:
                    span = 1
                row.extend([""] * (span - 1))
        if row:
            grid.append(row)
    return grid


def table_as_text(tw: ET.Element) -> str:
    """
    Render a <table-wrap>'s caption and full grid as a markdown pipe table.

    resolve_table_references() used to stop at a "see Table N" pointer
    sentence because a rendered grid looked unreadable word-wrapped in
    curate.py's terminal UI. That reasoning doesn't hold for LLM input --
    an automatic extractor can't "go open the PDF" the way a human curator
    can, and PMC10619457's Table 1 is exactly the case that motivates this:
    its caption claims "final concentrations after 1:1 mixing," but the
    grid itself shows the crystallization buffer used at 40%/35%(v/v), not
    a flat 1:1 -- the caption alone is misleading without the numbers next
    to it.
    """
    grid = table_grid(tw)
    if not grid:
        return ""
    lbl = tw.find("label")
    label = " ".join("".join(lbl.itertext()).split()) if lbl is not None else ""
    cap = tw.find("caption")
    cap_title = ""
    cap_text = ""
    if cap is not None:
        t = cap.find("title")
        if t is not None:
            cap_title = " ".join(node_text(t).split())
        cap_paras = [" ".join(node_text(p).split()) for p in cap.findall("p")]
        cap_text = " ".join(p for p in cap_paras if p)

    width = max(len(row) for row in grid)
    lines = []
    header = " title=" + f'"{label}: {cap_title}"' if (label or cap_title) else ""
    lines.append(f"# --- {label or 'Table'}{header} ---")
    if cap_text:
        lines.append(f"# caption: {cap_text}")
    for r, row in enumerate(grid):
        padded = row + [""] * (width - len(row))
        lines.append("| " + " | ".join(padded) + " |")
        if r == 0:
            lines.append("|" + "|".join(["---"] * width) + "|")
    lines.append("# ---")
    return "\n".join(lines)


def anchors_from_tables(root: ET.Element, entry_id: str) -> list[tuple[str, str]]:
    """
    Return (label, value) pairs for a PDB code found in a table.

    Handles both layouts: one entry per row (label from the header row) and one
    entry per column (label from the first cell of each row) -- Table 1 of the
    carboplatin paper is the transposed kind.
    """
    pat = re.compile(rf"\b{re.escape(entry_id)}\b", re.I)
    out: list[tuple[str, str]] = []

    for tw in root.iter("table-wrap"):
        grid = table_grid(tw)
        if not grid:
            continue
        for r, row in enumerate(grid):
            for cidx, cellval in enumerate(row):
                if not pat.search(cellval):
                    continue
                # column-wise: this entry owns column cidx
                for r2, row2 in enumerate(grid):
                    if r2 == r or cidx >= len(row2):
                        continue
                    label, val = (row2[0] if row2 else ""), row2[cidx]
                    if val and val != label:
                        out.append((label, val))
                # row-wise: this entry owns row r, headers in grid[0]
                header = grid[0] if grid else []
                for c2, val in enumerate(row):
                    if c2 == cidx or not val:
                        continue
                    label = header[c2] if c2 < len(header) else ""
                    if label and label != val:
                        out.append((label, val))
    return out


def anchors_from_prose(root: ET.Element, entry_id: str) -> list[tuple[str, str]]:
    """Sentences anywhere in the document that name this entry."""
    pat = re.compile(rf"\b{re.escape(entry_id)}\b", re.I)
    out = []
    for tag, kind in (("p", "paragraph"), ("caption", "caption"),
                      ("article-meta", "frontmatter"), ("notes", "frontmatter")):
        for el in root.iter(tag):
            txt = " ".join(node_text(el).split())
            if not pat.search(txt):
                continue
            for sent in SENT_SPLIT.split(txt):
                if pat.search(sent) and len(sent) < 700:
                    out.append((kind, sent.strip()))
    return out


def collect_anchors(root: ET.Element, paper: Paper) -> list[Anchor]:
    found: list[Anchor] = []
    seen: set[tuple[str, str]] = set()

    for entry_id in paper.entry_ids.split():
        for label, val in anchors_from_tables(root, entry_id):
            if not ANCHOR_LABEL.search(label):
                continue
            key = (entry_id, val[:120])
            if key in seen:
                continue
            seen.add(key)
            found.append(Anchor(entry_id=entry_id, pmcid=paper.pmcid,
                                doi=paper.doi, kind="table", label=label,
                                text=val, has_conc=bool(CONC.search(val))))

        for kind, sent in anchors_from_prose(root, entry_id):
            key = (entry_id, sent[:120])
            if key in seen:
                continue
            seen.add(key)
            found.append(Anchor(entry_id=entry_id, pmcid=paper.pmcid,
                                doi=paper.doi, kind=kind, label="",
                                text=sent, has_conc=bool(CONC.search(sent))))
    return found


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
    ap.add_argument("--anchors", type=Path,
                    default=Path("data/derived/entry_anchors.csv"))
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

    all_anchors: list[Anchor] = []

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

        found = collect_anchors(root, p)
        p.n_anchors = len(found)
        all_anchors.extend(found)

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
    with args.anchors.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[f.name for f in fields(Anchor)])
        w.writeheader()
        for a in all_anchors:
            w.writerow(asdict(a))
    print(f"wrote {args.anchors}  ({len(all_anchors)} anchors)")

    print(f"\nwrote {args.manifest}")
    print(f"wrote {len(list(args.outdir.glob('*.txt')))} section files "
          f"to {args.outdir}")

    report(papers, all_anchors)


def report(papers: list[Paper], anchors: list[Anchor] | None = None) -> None:
    anchors = anchors or []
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

    if anchors:
        multi = [p for p in papers if p.n_entries > 1]
        anchored = {a.entry_id for a in anchors}
        multi_entries = {e for p in multi for e in p.entry_ids.split()}
        with_conc = {a.entry_id for a in anchors if a.has_conc}
        print("-" * 58)
        print(f"anchors                             {len(anchors):4d}")
        print(f"  entries named somewhere            {len(anchored):4d}")
        print(f"  ...with a concentration nearby     {len(with_conc):4d}")
        print(f"  multi-structure entries anchored   "
              f"{len(anchored & multi_entries):4d} of {len(multi_entries)}")
        by_kind = defaultdict(int)
        for a in anchors:
            by_kind[a.kind] += 1
        for k, v in sorted(by_kind.items(), key=lambda kv: -kv[1]):
            print(f"    {k:<14} {v:4d}")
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
