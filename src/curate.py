#!/usr/bin/env python3
"""
curate.py -- step through the flagged components one at a time.

Shows each component next to the evidence span from its paper, prompts for the
fields that need fixing, and writes back after every edit so nothing is lost if
you stop halfway.

    uv run src/curate.py                 # only rows with needs_review set
    uv run src/curate.py --all           # every row
    uv run src/curate.py --role buffer   # filter by role
    uv run src/curate.py --entry 5KXK    # one entry

Keys at any prompt:
    <enter>   keep the current value
    s         skip this component
    b         back to the previous one
    d         duplicate this row (same chemical, another stage)
    q         save and quit

Concentrations accept "500" (single) or "400-600" (range).
Stdlib only.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import sys
from pathlib import Path

# What the PAPER called the solution -- not where the molecule ended up.
REPORTED_AS = ["reservoir", "drop", "mother_liquor", "protein_stock",
               "harvesting", "cryo_soak", "ligand_soak", "unspecified"]

# Where the VALUE came from. Never inherit across a citation: if the paper says
# "as described previously", the field stays blank and the PDB fills it in a
# separate pass. 3A3Q is why -- the cited paper says 20 mM sodium acetate, the
# depositor says 0.1 M, and the depositor ran this experiment.
SOURCES = ["paper", "pdb", "inferred"]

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


class Back(Exception):
    pass


class Skip(Exception):
    pass


class Duplicate(Exception):
    """Same chemical, another stage of the experiment (growth vs harvesting)."""
    pass


# --------------------------------------------------------------------------
# io
# --------------------------------------------------------------------------

def load_pdb_details(path: Path) -> dict[str, dict]:
    """entry_id -> {details, ph, temp} from the raw PDB dump, if present."""
    if not path.exists():
        return {}
    import json
    out = {}
    for r in json.loads(path.read_text()):
        g = (r["data"].get("exptl_crystal_grow") or [{}])[0] or {}
        out[r["identifier"]] = {
            "details": g.get("pdbx_details") or "",
            "ph": g.get("pH"),
            "temp": g.get("temp"),
        }
    return out


def load(path: Path) -> tuple[list[dict], list[str]]:
    with path.open() as fh:
        r = csv.DictReader(fh)
        return list(r), list(r.fieldnames or [])


def save(path: Path, rows: list[dict], cols: list[str]) -> None:
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


# --------------------------------------------------------------------------
# display
# --------------------------------------------------------------------------

def wrap(text: str, width: int = 76, indent: str = "    ") -> str:
    out, line = [], ""
    for word in text.split():
        if len(line) + len(word) + 1 > width:
            out.append(indent + line)
            line = word
        else:
            line = f"{line} {word}".strip()
    if line:
        out.append(indent + line)
    return "\n".join(out)


def highlight(span: str, name: str) -> str:
    """Invert every mention of the chemical, and dim-highlight numbers+units."""
    if not span:
        return ""
    out = span
    stem = name.split()[0] if name else ""
    if stem and len(stem) > 2:
        out = re.sub(f"({re.escape(stem)})", lambda m: INVERT(m.group(1)),
                     out, flags=re.I)
    out = re.sub(
        r"(\d+(?:\.\d+)?\s*(?:[-\u2013\u2212]\s*\d+(?:\.\d+)?)?\s*"
        r"(?:%\s*\([wv]/[wv]\)|%|mM|M|mg\s*ml[^\s]*|K\b))",
        lambda m: YELLOW(m.group(1)), out)
    return out


def show(row: dict, span: str, i: int, total: int, pdb: dict | None = None) -> None:
    os.system("clear" if os.name != "nt" else "cls")
    print(BOLD(f"[{i}/{total}]  {row['entry_id']}   {row['doi']}"))
    if row.get("title"):
        print(DIM("  " + row["title"][:74]))
    print("=" * 78)
    print(f"  role       {CYAN(row['role'])}")
    print(f"  name       {BOLD(row['name_raw'])}")
    ident = row.get("inchikey") or ""
    extra = " ".join(x for x in (row.get("system"), row.get("polymer_mw")) if x)
    print(f"  identity   {DIM(ident)}  {GREEN(extra)}")
    print(f"  conc       {row['conc_low']} - {row['conc_high']} {row['conc_unit']}"
          f"   verbatim: {YELLOW(row['conc_text'] or '-')}")
    print(f"  reported   {CYAN(row['reported_as'] or '-')}")
    if row.get("ph"):
        print(f"  pH         {row['ph']}")
    print("-" * 78)
    print(RED("  FLAG: ") + row["needs_review"])
    print("-" * 78)
    if span:
        print(DIM("  paper:"))
        print(wrap(highlight(span, row["name_raw"])))
    else:
        print(DIM("  paper: (no span recorded)"))

    if pdb and pdb.get("details"):
        print("-" * 78)
        extra = []
        if pdb.get("ph") is not None:
            extra.append(f"pH {pdb['ph']}")
        if pdb.get("temp") is not None:
            extra.append(f"{pdb['temp']} K")
        tag = f"  PDB pdbx_details  {DIM('(' + ', '.join(extra) + ')') if extra else ''}"
        print(tag)
        print(wrap(highlight(pdb["details"], row["name_raw"])))
    print("=" * 78)


# --------------------------------------------------------------------------
# prompts
# --------------------------------------------------------------------------

def ask(label: str, current: str, hint: str = "") -> str:
    suffix = f"  {DIM(hint)}" if hint else ""
    prompt = f"  {label} [{GREEN(current) if current else DIM('empty')}]{suffix}: "
    val = input(prompt).strip()
    if val == "":
        return current
    if val == "q":
        raise Quit
    if val == "s":
        raise Skip
    if val == "b":
        raise Back
    if val == "d":
        raise Duplicate
    if val == "-":          # explicit clear
        return ""
    return val


CONC_RANGE = re.compile(r"^\s*([\d.]+)\s*(?:[-\u2013\u2212]\s*([\d.]+))?\s*$")


def ask_conc(row: dict) -> None:
    cur = row["conc_low"]
    if row["conc_high"] and row["conc_high"] != row["conc_low"]:
        cur = f"{row['conc_low']}-{row['conc_high']}"

    val = ask("conc (mM)", cur, "single '500' or range '400-600'")
    if val == cur:
        return
    m = CONC_RANGE.match(val)
    if not m:
        print(RED("    not a number or range, unchanged"))
        input(DIM("    <enter>"))
        return
    lo, hi = m.group(1), m.group(2) or m.group(1)
    row["conc_low"], row["conc_high"] = lo, hi


def ask_source(row: dict) -> None:
    opts = " ".join(f"{i + 1}={s}" for i, s in enumerate(SOURCES))
    val = ask("source", row.get("source", "paper"), opts)
    if val.isdigit() and 1 <= int(val) <= len(SOURCES):
        row["source"] = SOURCES[int(val) - 1]
    elif val in SOURCES:
        row["source"] = val


def ask_reported_as(row: dict) -> None:
    opts = " ".join(f"{i + 1}={s}" for i, s in enumerate(REPORTED_AS))
    val = ask("reported_as", row["reported_as"], opts)
    if val == row["reported_as"]:
        return
    if val.isdigit() and 1 <= int(val) <= len(REPORTED_AS):
        row["reported_as"] = REPORTED_AS[int(val) - 1]
    elif val in REPORTED_AS:
        row["reported_as"] = val
    else:
        matches = [s for s in REPORTED_AS if s.startswith(val.lower())]
        if len(matches) == 1:
            row["reported_as"] = matches[0]
        else:
            print(RED(f"    not one of {REPORTED_AS}, unchanged"))
            input(DIM("    <enter>"))


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--components", type=Path,
                    default=Path("data/derived/gold_components.csv"))
    ap.add_argument("--papers", type=Path,
                    default=Path("data/derived/gold_papers.csv"))
    ap.add_argument("--all", action="store_true",
                    help="visit every row, not just flagged ones")
    ap.add_argument("--role", default="", help="only this role")
    ap.add_argument("--entry", default="", help="only this PDB entry")
    ap.add_argument("--entries", type=Path,
                    default=Path("data/raw/hewl_entries.json"),
                    help="show pdbx_details alongside the paper span")
    ap.add_argument("--no-backup", action="store_true")
    args = ap.parse_args()

    if not args.components.exists():
        sys.exit(f"not found: {args.components}")

    rows, cols = load(args.components)
    pdb_details = load_pdb_details(args.entries)
    papers = {p["doi"]: p["evidence"]
              for p in load(args.papers)[0]} if args.papers.exists() else {}

    if not args.no_backup:
        bak = args.components.with_suffix(".backup.csv")
        if not bak.exists():
            shutil.copy(args.components, bak)
            print(f"backup -> {bak}")

    todo = [
        i for i, r in enumerate(rows)
        if (args.all or r["needs_review"])
        and (not args.role or r["role"] == args.role)
        and (not args.entry or r["entry_id"].upper() == args.entry.upper())
    ]
    if not todo:
        print("nothing to curate")
        return

    print(f"{len(todo)} components to review. "
          f"enter=keep, s=skip, b=back, d=duplicate, q=save+quit")
    input(DIM("<enter> to start"))

    pos = 0
    while 0 <= pos < len(todo):
        idx = todo[pos]
        row = rows[idx]
        show(row, papers.get(row["doi"], ""), pos + 1, len(todo),
             pdb_details.get(row["entry_id"]))

        try:
            ask_conc(row)
            row["conc_text"] = ask("verbatim", row["conc_text"],
                                   "exactly as written in the paper")
            ask_reported_as(row)
            ask_source(row)
            if row["role"] == "buffer":
                row["ph"] = ask("pH", row["ph"])

            done = input(f"  {BOLD('clear the flag?')} [Y/n]: ").strip().lower()
            if done in ("", "y", "yes"):
                row["needs_review"] = ""
            elif done == "q":
                raise Quit

            save(args.components, rows, cols)
            pos += 1

        except Duplicate:
            clone = dict(row)
            clone["needs_review"] = "duplicated row: set stage and concentration"
            clone["conc_low"] = clone["conc_high"] = clone["conc_text"] = ""
            rows.insert(idx + 1, clone)
            todo = [t + 1 if t > idx else t for t in todo]
            todo.insert(pos + 1, idx + 1)
            save(args.components, rows, cols)
            print(GREEN("  duplicated -- next screen is the copy"))
            pos += 1
        except Skip:
            pos += 1
        except Back:
            pos = max(0, pos - 1)
        except Quit:
            break
        except (EOFError, KeyboardInterrupt):
            break

    save(args.components, rows, cols)

    left = sum(1 for r in rows if r["needs_review"])
    print(f"\nsaved {args.components}")
    print(f"{len(rows) - left}/{len(rows)} components clear, {left} still flagged")


if __name__ == "__main__":
    main()
