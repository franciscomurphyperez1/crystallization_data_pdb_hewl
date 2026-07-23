#!/usr/bin/env python3
"""
curate.py -- step through the sampled entries, one at a time.

Entry-centric, not component-row-centric: one screen shows everything known
about a PDB entry (its own pdbx_details, pH, modelled ligands, and the
fetched paper paragraph) and lets you add/edit every component -- buffer,
precipitant, ligand, additive, cryoprotectant, scavenger -- before moving on.
Meant to run with the paper open in Zotero next to this terminal.

    uv run src/curate.py                              # not_started, then in_progress, by entry_id
    uv run src/curate.py --status not_started
    uv run src/curate.py --entry 4LT0
    uv run src/curate.py --resolve --email you@example.org   # live PubChem lookups

Menu, at any entry:
    a       add a component
    e N     edit component #N
    r N     remove component #N
    d N     duplicate component #N (rule 8: a crystal remembers its last solution)
    p       set pH
    f       add a free-typed flag/note
    m       mark entry status
    n / b   next / previous entry
    g       go to a specific entry_id
    q       save and quit

Blank fields are never silently guessed. Leaving pH or a concentration blank
prompts you to say WHY (not stated in the paper / paper defers to an earlier
publication / just leave it) and writes a specific flag recording exactly
what's missing -- so re-opening a flagged entry tells you precisely what to
hunt for, without re-reading the whole paper from scratch.

Stdlib only.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path

try:
    import termios
    import tty
except ImportError:
    termios = None  # not on a Unix TTY (e.g. Windows, or piped test input)

sys.path.insert(0, str(Path(__file__).parent))
import chem_identity  # noqa: E402

ROLES = ["buffer", "precipitant", "ligand", "additive", "cryoprotectant", "scavenger", "ligand_solvent"]
# No "reservoir": a crystal never physically sits in the reservoir
# compartment, so its concentration can never explain anything about the
# crystal, regardless of whether it happens to match the drop numerically
# (it usually does, at vapor-diffusion equilibrium -- beside the point).
# Growth-stage components are always `drop`, whatever vessel the paper
# happened to state the number for.
REPORTED_AS = ["drop", "mother_liquor", "protein_stock",
               "harvesting", "cryo_soak", "ligand_soak", "unspecified"]
SOURCES = ["paper", "pdb", "inferred"]
CONC_UNITS = ["mM", "M", "%(w/v)", "%(v/v)", "mg/mL", "uM"]

# ANSI, disabled when not a tty or when NO_COLOR is set
_TTY = sys.stdout.isatty() and not os.environ.get("NO_COLOR")


def c(code: str, s: str) -> str:
    return f"\033[{code}m{s}\033[0m" if _TTY else s


BOLD = lambda s: c("1", s)
DIM = lambda s: c("2", s)
CYAN = lambda s: c("36", s)
YELLOW = lambda s: c("33", s)
GREEN = lambda s: c("32", s)
RED = lambda s: c("31", s)
INVERT = lambda s: c("7", s)


class Quit(Exception):
    pass


# --------------------------------------------------------------------------
# flag templates -- one place, enumerable. `field` groups them for querying;
# the text is what the curator actually reads when they reopen a flagged row.
# --------------------------------------------------------------------------

FLAG_TEMPLATES = {
    "ph_not_stated": ("ph", lambda entry_id, **_:
        f"could not find a pH value in the paper for {entry_id}"),
    "ph_defers": ("ph", lambda entry_id, **_:
        "paper defers to a previous publication for pH -- not copying the "
        "cited paper's value (rule 2)"),
    "conc_not_stated": ("concentration", lambda role, name, **_:
        f"could not find a concentration value for {role} ({name}) in paper"),
    "conc_defers": ("concentration", lambda role, name, **_:
        f"paper defers to a previous publication for {role} ({name})'s "
        f"concentration -- not copying the cited paper's value (rule 2)"),
    "conc_text_missing": ("conc_text", lambda role, name, **_:
        f"concentration entered for {role} ({name}) without a verbatim "
        f"source string"),
    "reported_as_unspecified": ("reported_as", lambda role, name, **_:
        f"paper does not say which solution {role} ({name}) was reported "
        f"in (drop / mother liquor / cryo soak / etc.)"),
    "identity_unresolved": ("identity", lambda name, **_:
        f"inchikey not resolved for {name} (re-run curate.py --resolve to "
        f"look it up)"),
    "duplicated": ("reported_as", lambda orig_id, role, name, **_:
        f"duplicated from component #{orig_id} ({role}, {name}): set "
        f"reported_as and concentration for this stage"),
}


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


# --------------------------------------------------------------------------
# db helpers
# --------------------------------------------------------------------------

def insert_flag(conn: sqlite3.Connection, entry_id: str, component_id: int | None,
                template: str, origin: str = "auto", **kwargs) -> None:
    field, fn = FLAG_TEMPLATES[template]
    text = fn(entry_id=entry_id, **kwargs)
    conn.execute(
        """INSERT INTO flags (entry_id, component_id, field, flag_text, origin, created_at)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (entry_id, component_id, field, text, origin, now()),
    )
    conn.commit()


def resolve_open_flags(conn: sqlite3.Connection, entry_id: str,
                       component_id: int | None, field: str) -> None:
    """Mark open flags for this field as resolved once the gap they named is filled.

    Flags are a record of what was missing, not a permanent tattoo: if a
    later edit fills in the pH/concentration/identity/etc. a flag was
    complaining about, the flag should stop showing as open.
    """
    conn.execute(
        """UPDATE flags SET resolved=1
           WHERE entry_id=? AND field=? AND resolved=0 AND component_id IS ?""",
        (entry_id, field, component_id),
    )
    conn.commit()


def touch_in_progress(conn: sqlite3.Connection, entry_id: str) -> None:
    conn.execute(
        "UPDATE entries SET status='in_progress' WHERE entry_id=? AND status='not_started'",
        (entry_id,),
    )
    conn.commit()


def load_queue(conn: sqlite3.Connection, status: str) -> list[str]:
    # Ordered by family, not status: status changes over the course of a
    # review pass (e.g. a sister goes done before its parent, or vice
    # versa), and sorting on it would scatter a family's members across
    # the queue the moment their statuses diverge. sister_group lists a
    # family's full membership on every row -- use its lowest entry_id as
    # a stable family key so the whole family sorts contiguously
    # regardless of individual status, then order by entry_id within it.
    q = "SELECT entry_id, sister_group, family_order FROM entries WHERE 1=1"
    params: list = []
    if status:
        q += " AND status=?"
        params.append(status)
    rows = conn.execute(q, params).fetchall()

    def family_key(row) -> str:
        entry_id, sister_group, _ = row
        return min(sister_group.split()) if sister_group else entry_id

    # Within a family: order by family_order (the paper's own natural axis --
    # soak seconds, dose, hit count) when set, else alphabetical entry_id.
    # family_order is per-family, not global, so it only needs to sort
    # correctly against siblings -- mixing None (unset) and a real number
    # would break comparison in Python 3, so None becomes +inf (sorts last).
    def order_key(row):
        _, _, family_order = row
        return float("inf") if family_order is None else family_order

    rows.sort(key=lambda r: (family_key(r), order_key(r), r[0]))
    return [r[0] for r in rows]


# --------------------------------------------------------------------------
# display
# --------------------------------------------------------------------------

def wrap(text: str, width: int = 76, indent: str = "    ") -> str:
    """Word-wraps text, but preserves paragraph breaks and never wraps a
    marker line (## subsection header, # --- table-reference callout) --
    those are meant to stand alone, not get buried mid-paragraph."""
    out = []
    for para in text.split("\n\n"):
        lines = para.split("\n")
        if len(lines) > 1 or lines[0].lstrip().startswith("#"):
            out.extend(indent + line.strip() for line in lines if line.strip())
        else:
            line = ""
            for word in para.split():
                if len(line) + len(word) + 1 > width:
                    out.append(indent + line)
                    line = word
                else:
                    line = f"{line} {word}".strip()
            if line:
                out.append(indent + line)
        out.append("")
    if out and out[-1] == "":
        out.pop()
    return "\n".join(out)


CONC_HILITE = re.compile(
    r"(\d+(?:\.\d+)?\s*(?:[-–−]\s*\d+(?:\.\d+)?)?\s*"
    r"(?:%\s*\([wv]/[wv]\)|%|mM|M|mg\s*ml[^\s]*|K\b))"
)

# Detector/instrument brand names that precede a model number ending in a
# bare unit letter -- "PILATUS 6M", "EIGER X 16M", "ePix10k2M" -- which
# CONC_HILITE's bare-M alternative can't distinguish from a real molar
# concentration by pattern alone (both "PILATUS 6M" and "1.4 M NaCl" have a
# space before M; real unspaced concentrations exist too, e.g. "0.1M
# Na-acetate", so requiring a space isn't a valid rule either -- checked
# against the actual corpus, both spaced and unspaced real concentrations
# occur). Checked for in the ~20 chars immediately before the match instead.
DETECTOR_BRAND = re.compile(r"\b(PILATUS|EIGER|DECTRIS|MARMOSAIC|RAYONIX|ADSC|SATURN|EPIX)\b", re.I)

# Mirrors extract_sections.py's HEWL_MENTION -- the "[HEWL] " prefix on a
# paragraph says the paragraph is relevant, but in a long multi-protein
# paragraph (a shared MicroED/data-collection subsection covering papain,
# HEWL, and CTX-M-14 in one block) it doesn't say WHERE. Highlighting each
# actual mention inline (same green as the prefix) makes the relevant
# sentence findable without reading the whole paragraph.
HEWL_HILITE = re.compile(r"\bHEWL\b|\blysozyme\b|\bHEL\b|\bCEWL\b", re.I)


def highlight(span: str, name: str = "") -> str:
    if not span:
        return ""
    out = span
    stem = name.split()[0] if name else ""
    if stem and len(stem) > 2:
        out = re.sub(f"({re.escape(stem)})", lambda m: INVERT(m.group(1)), out, flags=re.I)
    def _conc_hilite(m: re.Match) -> str:
        # skip "PILATUS 6M" / "EIGER X 16M" style detector model numbers --
        # check the text immediately before this match for a brand name.
        preceding = m.string[max(0, m.start() - 20):m.start()]
        if DETECTOR_BRAND.search(preceding):
            return m.group(1)
        return YELLOW(m.group(1))
    out = re.sub(CONC_HILITE, _conc_hilite, out)
    # extract_sections.py tags paragraphs naming HEWL/lysozyme/HEL with a
    # plain-text "[HEWL] " prefix in multi-protein papers -- make it pop.
    out = re.sub(r"\[HEWL\]", lambda m: GREEN(BOLD(m.group(0))), out)
    # Also highlight every actual HEWL/lysozyme/HEL/CEWL mention inline --
    # the prefix alone doesn't help locate it inside a long paragraph.
    out = re.sub(HEWL_HILITE, lambda m: GREEN(m.group(0)), out)
    # "## Subsection Title" (widened-section header) and "# --- see Table N
    # ---" (table-reference callout) marker lines -- bold, so they read as
    # structure rather than more prose. wrap() keeps these on their own line.
    out = re.sub(r"^##.*$", lambda m: BOLD(CYAN(m.group(0))), out, flags=re.M)
    out = re.sub(r"^#\s*---.*---\s*$", lambda m: BOLD(m.group(0)), out, flags=re.M)
    return out


def show(conn: sqlite3.Connection, entry_id: str, pos: int, total: int) -> None:
    e = conn.execute("SELECT * FROM entries WHERE entry_id=?", (entry_id,)).fetchone()
    paper = None
    if e["paper_id"] is not None:
        paper = conn.execute("SELECT * FROM papers WHERE paper_id=?", (e["paper_id"],)).fetchone()
    ligands = conn.execute("SELECT * FROM pdb_ligands WHERE entry_id=?", (entry_id,)).fetchall()
    comps = conn.execute(
        "SELECT * FROM components WHERE entry_id=? ORDER BY component_id", (entry_id,)
    ).fetchall()
    flags = conn.execute(
        "SELECT * FROM flags WHERE entry_id=? AND (resolved=0 OR field='note') "
        "ORDER BY flag_id", (entry_id,)
    ).fetchall()

    os.system("clear" if os.name != "nt" else "cls")
    status_color = {"not_started": DIM, "in_progress": YELLOW, "done": GREEN}[e["status"]]
    print(BOLD(f"[{pos + 1}/{total}]  {entry_id}   {status_color(e['status'])}   {e['doi']}"))
    if e["title"]:
        print(DIM("  " + e["title"][:74]))
    print("=" * 78)

    print(BOLD("  PDB (read-only)"))
    extras = [x for x in (
        f"pH {e['pdb_ph']}" if e["pdb_ph"] is not None else "",
        # blank is data (rule 1): show "NA" rather than silently omitting the
        # field when exptl_crystal_grow.temp is genuinely null in the PDB
        # record -- confirmed for the 5APD family, not a fetch/script bug.
        f"grown {e['pdb_growth_temp']} K" if e["pdb_growth_temp"] is not None else "grown NA",
        # diffrn_temp (COLLECTION temp) is the one RABDAM/Bnet validity checks
        # against, not pdb_growth_temp -- was missing from this display
        # entirely, so every entry's collection temp was silently invisible.
        f"collected {e['diffrn_temp']} K" if e["diffrn_temp"] is not None else "collected NA",
        e["pdb_source"], e["space_group"],
        f"{e['resolution']} A" if e["resolution"] is not None else "",
    ) if x]
    print(DIM("  " + "  |  ".join(extras)))
    if e["pdb_details"]:
        print(wrap(highlight(e["pdb_details"])))
    if ligands:
        print(DIM("  ligands: ") + ", ".join(
            f"{l['comp_id']}" + (f" x{l['n_molecules']}" if l["n_molecules"] else "")
            for l in ligands))
    print("-" * 78)

    print(BOLD("  PAPER"))
    if paper is None:
        print(RED("  no paper on record for this entry"))
    else:
        print(DIM(f"  {paper['section_status']}: {paper['section_title']}"))
        if paper["defers_flag"]:
            print(RED("  ⚠ 'as described previously' pattern matched -- do not copy "
                      "the cited paper's numbers (rule 2)"))
        if paper["paragraph_text"]:
            print(wrap(highlight(paper["paragraph_text"])))
        else:
            print(DIM("  (no paragraph text)"))
    if e["anchor_text"]:
        print(DIM("  anchors:"))
        print(wrap(e["anchor_text"]))
    print("-" * 78)

    print(BOLD("  CURATED"))
    ph_str = f"{e['ph_curated']}" if e["ph_curated"] is not None else DIM("(not set)")
    print(f"  pH  {ph_str}" + ("  " + YELLOW("(pD, heavy water)") if e["ph_is_pd"] else ""))
    if not comps:
        print(DIM("  no components yet"))
    for i, comp in enumerate(comps, 1):
        conc = (f"{comp['conc_low']}-{comp['conc_high']}" if comp["conc_low"] != comp["conc_high"]
                else (comp["conc_low"] if comp["conc_low"] is not None else "-"))
        print(f"  {i:>2}  {CYAN(comp['role']):<24} {BOLD(comp['name_raw'])}   "
              f"{conc} {comp['conc_unit']}   {DIM(comp['reported_as'])}")
    if flags:
        print(RED("  flags:"))
        for f in flags:
            # field says WHAT is missing (ph/concentration/reported_as/...);
            # origin says WHO flagged it -- both are useful, show both.
            tag = DIM(f"[{f['field']}/{f['origin']}]")
            print(f"    {tag} {f['flag_text']}")
    print("=" * 78)
    print("  a=add  e#=edit  r#=remove  d#=duplicate  p=pH  f=note  "
          "m=status  n=next →  ← b=prev  g=goto  q=save+quit")


# --------------------------------------------------------------------------
# prompts
# --------------------------------------------------------------------------

def read_command(prompt: str) -> str:
    """Like input(prompt), but the Right/Left arrow keys act as instant
    n/b shortcuts -- no Enter needed. The whole line is read in one raw-mode
    session (backspace/Ctrl-C handled by hand) rather than handing off
    mid-keystroke to input(), which would risk a buffered-byte edge case
    switching terminal modes partway through a line. Falls back to plain
    input() when stdin isn't a real TTY (piped/scripted input, non-Unix)."""
    print(prompt, end="", flush=True)
    if termios is None or not sys.stdin.isatty():
        return input().strip()

    fd = sys.stdin.fileno()
    old = termios.tcgetattr(fd)
    buf: list[str] = []
    try:
        tty.setraw(fd)
        while True:
            ch = sys.stdin.read(1)
            if ch == "\x1b" and not buf:
                rest = sys.stdin.read(2)
                if rest == "[C":       # right arrow, only as the first key
                    print("n\r")
                    return "n"
                if rest == "[D":       # left arrow, only as the first key
                    print("b\r")
                    return "b"
                continue                # unrecognized escape sequence -- ignore
            if ch in ("\r", "\n"):
                print("\r")
                return "".join(buf).strip()
            if ch in ("\x03", "\x04"):  # Ctrl-C / Ctrl-D
                raise KeyboardInterrupt
            if ch in ("\x7f", "\x08"):  # backspace
                if buf:
                    buf.pop()
                    print("\b \b", end="", flush=True)
                continue
            if ch.isprintable():
                buf.append(ch)
                print(ch, end="", flush=True)
    finally:
        termios.tcsetattr(fd, termios.TCSADRAIN, old)


def ask(label: str, current: str = "", hint: str = "") -> str:
    suffix = f"  {DIM(hint)}" if hint else ""
    prompt = f"  {label} [{GREEN(current) if current else DIM('empty')}]{suffix}: "
    val = input(prompt).strip()
    return current if val == "" else ("" if val == "-" else val)


def ask_menu(label: str, options: list[str], current: str = "") -> str:
    opts = " ".join(f"{i + 1}={o}" for i, o in enumerate(options))
    val = ask(label, current, opts)
    if val.isdigit() and 1 <= int(val) <= len(options):
        return options[int(val) - 1]
    if val in options:
        return val
    matches = [o for o in options if o.startswith(val.lower())]
    if len(matches) == 1:
        return matches[0]
    print(RED(f"    not one of {options}, unchanged"))
    input(DIM("    <enter>"))
    return current


CONC_RANGE = re.compile(r"^\s*([\d.]+)\s*(?:[-–−]\s*([\d.]+))?\s*$")


def ask_missing_reason(conn, entry_id: str, component_id: int | None,
                       not_stated_tpl: str, defers_tpl: str, **kwargs) -> None:
    print("    [1] not stated in paper  [2] paper defers to an earlier publication  [3] leave blank")
    choice = input("    reason: ").strip()
    if choice == "1":
        insert_flag(conn, entry_id, component_id, not_stated_tpl, origin="curator", **kwargs)
    elif choice == "2":
        insert_flag(conn, entry_id, component_id, defers_tpl, origin="curator", **kwargs)


# --------------------------------------------------------------------------
# actions
# --------------------------------------------------------------------------

def cmd_set_ph(conn: sqlite3.Connection, entry_id: str) -> None:
    cur = conn.execute("SELECT ph_curated, ph_is_pd FROM entries WHERE entry_id=?",
                       (entry_id,)).fetchone()
    val = ask("pH", str(cur["ph_curated"]) if cur["ph_curated"] is not None else "")
    ph = None
    if val:
        try:
            ph = float(val)
        except ValueError:
            print(RED("    not a number, unchanged"))
            input(DIM("    <enter>"))
            return
    is_pd = input(f"  pD (heavy water)? [{'y' if cur['ph_is_pd'] else 'N'}/y]: ").strip().lower()
    is_pd_val = (1 if is_pd == "y" else 0 if is_pd == "n" else cur["ph_is_pd"])

    conn.execute("UPDATE entries SET ph_curated=?, ph_is_pd=? WHERE entry_id=?",
                (ph, is_pd_val, entry_id))
    conn.commit()
    if ph is None:
        ask_missing_reason(conn, entry_id, None, "ph_not_stated", "ph_defers")
    else:
        resolve_open_flags(conn, entry_id, None, "ph")
    touch_in_progress(conn, entry_id)


def cmd_add_note(conn: sqlite3.Connection, entry_id: str) -> None:
    text = input("  note: ").strip()
    if text:
        conn.execute(
            """INSERT INTO flags (entry_id, component_id, field, flag_text, origin, created_at)
               VALUES (?, NULL, 'note', ?, 'curator', ?)""",
            (entry_id, text, now()),
        )
        conn.commit()
        touch_in_progress(conn, entry_id)


def cmd_mark_status(conn: sqlite3.Connection, entry_id: str) -> None:
    n_comps = conn.execute("SELECT COUNT(*) FROM components WHERE entry_id=?",
                           (entry_id,)).fetchone()[0]
    status = ask_menu("status", ["not_started", "in_progress", "done"])
    if status == "done" and n_comps == 0:
        confirm = input(RED("    zero components curated -- paper genuinely stated "
                            "nothing usable? [y/N]: ")).strip().lower()
        if confirm != "y":
            return
    curated_at = now() if status == "done" else None
    conn.execute("UPDATE entries SET status=?, curated_at=? WHERE entry_id=?",
                (status, curated_at, entry_id))
    conn.commit()


def _prompt_component_fields(conn, entry_id: str, component_id: int | None,
                              role: str, name: str, resolve: bool, email: str,
                              cache: dict, defaults: sqlite3.Row | None = None) -> dict:
    """Prompt for the fields shared by add/edit. Returns a dict of column values."""
    d = defaults
    sys_default, mw_default = chem_identity.classify(name)
    system = ask("system", (d["system"] if d else "") or sys_default)
    polymer_mw = ask("polymer_mw", (d["polymer_mw"] if d else "") or mw_default)

    inchikey = (d["inchikey"] if d else "") or ""
    if resolve:
        looked_up = chem_identity.resolve_inchikey(name, cache, email)
        if looked_up:
            inchikey = looked_up
    if not inchikey and not polymer_mw:
        # polymer_mw is the identity field for polydisperse polymers (rule 7)
        # -- a PEG never gets an inchikey, so don't flag it as unresolved.
        insert_flag(conn, entry_id, component_id, "identity_unresolved", name=name)
    else:
        resolve_open_flags(conn, entry_id, component_id, "identity")

    cur_conc = ""
    if d and d["conc_low"] is not None:
        cur_conc = (str(d["conc_low"]) if d["conc_low"] == d["conc_high"]
                    else f"{d['conc_low']}-{d['conc_high']}")
    conc_val = ask("conc", cur_conc, "single '500' or range '400-600'")
    conc_low = conc_high = None
    if conc_val:
        m = CONC_RANGE.match(conc_val)
        if m:
            conc_low = float(m.group(1))
            conc_high = float(m.group(2)) if m.group(2) else conc_low
        else:
            print(RED("    not a number or range, left blank"))
    else:
        ask_missing_reason(conn, entry_id, component_id, "conc_not_stated", "conc_defers",
                           role=role, name=name)
    if conc_low is not None:
        resolve_open_flags(conn, entry_id, component_id, "concentration")

    conc_unit = ask_menu("conc_unit", CONC_UNITS, (d["conc_unit"] if d else "") or "mM")
    conc_text = ask("verbatim", (d["conc_text"] if d else "") or "",
                    "exactly as written in the paper")
    if conc_low is not None and not conc_text:
        insert_flag(conn, entry_id, component_id, "conc_text_missing", role=role, name=name)
    elif conc_text:
        resolve_open_flags(conn, entry_id, component_id, "conc_text")

    reported_as = ask_menu("reported_as", REPORTED_AS, (d["reported_as"] if d else "") or "unspecified")
    if reported_as == "unspecified":
        insert_flag(conn, entry_id, component_id, "reported_as_unspecified", role=role, name=name)
    else:
        resolve_open_flags(conn, entry_id, component_id, "reported_as")

    source = ask_menu("source", SOURCES, (d["source"] if d else "") or "paper")

    return dict(system=system, polymer_mw=polymer_mw, inchikey=inchikey,
               conc_low=conc_low, conc_high=conc_high, conc_unit=conc_unit,
               conc_text=conc_text, reported_as=reported_as, source=source)


def cmd_add_component(conn: sqlite3.Connection, entry_id: str, resolve: bool,
                      email: str, cache: dict) -> None:
    while True:
        role = ask_menu("role", ROLES, ROLES[0])
        name = input("  name: ").strip()
        if not name:
            print(DIM("    no name given, aborted"))
            return

        conn.execute(
            """INSERT INTO components
               (entry_id, role, name_raw, inchikey, system, polymer_mw,
                conc_low, conc_high, conc_unit, conc_text, reported_as, source,
                created_at, updated_at)
               VALUES (?, ?, ?, '', '', '', NULL, NULL, 'mM', '', 'unspecified',
                       'paper', ?, ?)""",
            (entry_id, role, name, now(), now()),
        )
        conn.commit()
        component_id = conn.execute("SELECT last_insert_rowid()").fetchone()[0]

        fields = _prompt_component_fields(conn, entry_id, component_id, role, name,
                                          resolve, email, cache)
        conn.execute(
            """UPDATE components SET system=?, polymer_mw=?, inchikey=?, conc_low=?,
               conc_high=?, conc_unit=?, conc_text=?, reported_as=?, source=?,
               updated_at=? WHERE component_id=?""",
            (fields["system"], fields["polymer_mw"], fields["inchikey"],
             fields["conc_low"], fields["conc_high"], fields["conc_unit"],
             fields["conc_text"], fields["reported_as"], fields["source"],
             now(), component_id),
        )
        conn.commit()
        touch_in_progress(conn, entry_id)

        again = input("  add another component? [y/N]: ").strip().lower()
        if again != "y":
            return


def _component_by_index(conn, entry_id: str, idx: int) -> sqlite3.Row | None:
    comps = conn.execute(
        "SELECT * FROM components WHERE entry_id=? ORDER BY component_id", (entry_id,)
    ).fetchall()
    if 1 <= idx <= len(comps):
        return comps[idx - 1]
    return None


def cmd_edit_component(conn: sqlite3.Connection, entry_id: str, idx: int,
                       resolve: bool, email: str, cache: dict) -> None:
    comp = _component_by_index(conn, entry_id, idx)
    if comp is None:
        print(RED(f"    no component #{idx}"))
        input(DIM("    <enter>"))
        return
    role = ask_menu("role", ROLES, comp["role"])
    name = ask("name", comp["name_raw"])
    fields = _prompt_component_fields(conn, entry_id, comp["component_id"], role, name,
                                      resolve, email, cache, defaults=comp)
    conn.execute(
        """UPDATE components SET role=?, name_raw=?, system=?, polymer_mw=?, inchikey=?,
           conc_low=?, conc_high=?, conc_unit=?, conc_text=?, reported_as=?, source=?,
           updated_at=? WHERE component_id=?""",
        (role, name, fields["system"], fields["polymer_mw"], fields["inchikey"],
         fields["conc_low"], fields["conc_high"], fields["conc_unit"],
         fields["conc_text"], fields["reported_as"], fields["source"],
         now(), comp["component_id"]),
    )
    conn.commit()
    touch_in_progress(conn, entry_id)


def cmd_remove_component(conn: sqlite3.Connection, entry_id: str, idx: int) -> None:
    comp = _component_by_index(conn, entry_id, idx)
    if comp is None:
        print(RED(f"    no component #{idx}"))
        input(DIM("    <enter>"))
        return
    confirm = input(f"  remove {comp['role']} {comp['name_raw']}? [y/N]: ").strip().lower()
    if confirm == "y":
        conn.execute("DELETE FROM components WHERE component_id=?", (comp["component_id"],))
        conn.commit()


def cmd_duplicate_component(conn: sqlite3.Connection, entry_id: str, idx: int) -> None:
    """Rule 8: a crystal remembers its last solution. Same chemical, another stage."""
    comp = _component_by_index(conn, entry_id, idx)
    if comp is None:
        print(RED(f"    no component #{idx}"))
        input(DIM("    <enter>"))
        return
    conn.execute(
        """INSERT INTO components
           (entry_id, role, name_raw, inchikey, system, polymer_mw,
            conc_low, conc_high, conc_unit, conc_text, reported_as, source,
            duplicated_from, created_at, updated_at)
           VALUES (?, ?, ?, ?, ?, ?, NULL, NULL, ?, '', 'unspecified', ?, ?, ?, ?)""",
        (entry_id, comp["role"], comp["name_raw"], comp["inchikey"], comp["system"],
         comp["polymer_mw"], comp["conc_unit"], comp["source"], comp["component_id"],
         now(), now()),
    )
    conn.commit()
    new_id = conn.execute("SELECT last_insert_rowid()").fetchone()[0]
    insert_flag(conn, entry_id, new_id, "duplicated", orig_id=comp["component_id"],
               role=comp["role"], name=comp["name_raw"])
    print(GREEN("  duplicated -- same chemical, now editing reported_as / concentration "
               "for this stage"))

    conc_val = ask("conc", "", "single '500' or range '400-600', for the NEW stage")
    conc_low = conc_high = None
    if conc_val:
        m = CONC_RANGE.match(conc_val)
        if m:
            conc_low = float(m.group(1))
            conc_high = float(m.group(2)) if m.group(2) else conc_low
        else:
            print(RED("    not a number or range, left blank"))
    else:
        ask_missing_reason(conn, entry_id, new_id, "conc_not_stated", "conc_defers",
                           role=comp["role"], name=comp["name_raw"])
    conc_unit = ask_menu("conc_unit", CONC_UNITS, comp["conc_unit"] or "mM")
    conc_text = ask("verbatim", "", "exactly as written in the paper")
    if conc_low is not None and not conc_text:
        insert_flag(conn, entry_id, new_id, "conc_text_missing",
                   role=comp["role"], name=comp["name_raw"])
    reported_as = ask_menu("reported_as", REPORTED_AS, "unspecified")
    if reported_as == "unspecified":
        insert_flag(conn, entry_id, new_id, "reported_as_unspecified",
                   role=comp["role"], name=comp["name_raw"])

    conn.execute(
        """UPDATE components SET conc_low=?, conc_high=?, conc_unit=?, conc_text=?,
           reported_as=?, updated_at=? WHERE component_id=?""",
        (conc_low, conc_high, conc_unit, conc_text, reported_as, now(), new_id),
    )
    conn.commit()


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

CMD_EDIT = re.compile(r"^e\s*(\d+)$", re.I)
CMD_REMOVE = re.compile(r"^r\s*(\d+)$", re.I)
CMD_DUP = re.compile(r"^d\s*(\d+)$", re.I)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", type=Path, default=Path("data/derived/gold.db"))
    ap.add_argument("--status", default="", choices=["", "not_started", "in_progress", "done"])
    ap.add_argument("--entry", default="")
    ap.add_argument("--resolve", action="store_true", help="look up InChIKeys via PubChem live")
    ap.add_argument("--email", default="anonymous@example.org")
    ap.add_argument("--cache", type=Path, default=Path(".cache_inchikey.json"))
    ap.add_argument("--no-backup", action="store_true")
    args = ap.parse_args()

    if not args.db.exists():
        sys.exit(f"not found: {args.db}  (run sample_gold.py first)")

    if not args.no_backup:
        bak = args.db.with_suffix(".bak")
        if not bak.exists():
            shutil.copy(args.db, bak)
            print(f"backup -> {bak}")

    conn = sqlite3.connect(args.db)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    conn.execute("PRAGMA journal_mode = WAL")

    cache = json.loads(args.cache.read_text()) if args.cache.exists() else {}

    queue = load_queue(conn, args.status)
    if not queue:
        print("nothing to curate")
        return

    print(f"{len(queue)} entries queued. paper open in Zotero, this on the side.")

    pos = 0
    if args.entry:
        target = args.entry.upper()
        if target in queue:
            pos = queue.index(target)
        else:
            sys.exit(f"not found (or excluded by --status): {target}")
    input(DIM("<enter> to start"))

    try:
        while 0 <= pos < len(queue):
            entry_id = queue[pos]
            show(conn, entry_id, pos, len(queue))
            cmd = read_command("> ")

            if cmd == "q":
                break
            elif cmd == "n":
                pos += 1
            elif cmd == "b":
                pos = max(0, pos - 1)
            elif cmd == "g":
                target = input("  goto entry_id: ").strip().upper()
                if target in queue:
                    pos = queue.index(target)
                else:
                    print(RED(f"    {target} not in queue"))
                    input(DIM("    <enter>"))
            elif cmd == "a":
                cmd_add_component(conn, entry_id, args.resolve, args.email, cache)
            elif cmd == "p":
                cmd_set_ph(conn, entry_id)
            elif cmd == "f":
                cmd_add_note(conn, entry_id)
            elif cmd == "m":
                cmd_mark_status(conn, entry_id)
            elif CMD_EDIT.match(cmd):
                idx = int(CMD_EDIT.match(cmd).group(1))
                cmd_edit_component(conn, entry_id, idx, args.resolve, args.email, cache)
            elif CMD_REMOVE.match(cmd):
                idx = int(CMD_REMOVE.match(cmd).group(1))
                cmd_remove_component(conn, entry_id, idx)
            elif CMD_DUP.match(cmd):
                idx = int(CMD_DUP.match(cmd).group(1))
                cmd_duplicate_component(conn, entry_id, idx)
            else:
                print(RED(f"    unrecognized: {cmd!r}"))
                input(DIM("    <enter>"))
    except (EOFError, KeyboardInterrupt):
        pass
    finally:
        args.cache.write_text(json.dumps(cache, indent=2))
        conn.close()

    conn = sqlite3.connect(args.db)
    counts = dict(conn.execute(
        "SELECT status, COUNT(*) FROM entries GROUP BY status"
    ).fetchall())
    total = sum(counts.values())
    print(f"\nsaved {args.db}")
    print(f"  done          {counts.get('done', 0):4d} / {total}")
    print(f"  in_progress   {counts.get('in_progress', 0):4d} / {total}")
    print(f"  not_started   {counts.get('not_started', 0):4d} / {total}")
    conn.close()


if __name__ == "__main__":
    main()
