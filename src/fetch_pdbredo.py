#!/usr/bin/env python3
"""
fetch_pdbredo.py -- download Bnet/Bnetpercentile from PDB-REDO for every
HEWL entry, the first hard filter for the Bnet boxplot.

PDB-REDO only reprocesses X-ray structures with deposited structure
factors, so not every entry will have a record -- a 404-equivalent isn't
a bug, it's real coverage data (confirmed: PDB-REDO returns HTTP 500 with
body {"error":"Not Found"} for a genuinely absent entry, not a real server
error -- e.g. 132L, 1A2Y, both very old classic HEWL depositions).

BNET is computed independently of RABDAM's own official filter criteria
(temperature 80-120K, resolution <=3.5A, Rfree<0.4) -- confirmed directly:
6WEB, 7BHM, 9ORV are all room-temperature/XFEL entries that would fail
RABDAM's temperature bound, and all three have a BNET value regardless.

Usage:
    uv run src/fetch_pdbredo.py --limit 20   # smoke test
    uv run src/fetch_pdbredo.py --email you@example.org
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import requests

URL = "https://pdb-redo.eu/db/{pdbid}/data.json"
USER_AGENT = "hewl-crystallization-conditions/0.1 (mailto:{email})"
SLEEP = 0.2

# The full set of PDB-REDO properties this project cares about, beyond
# BNET/PBNET -- resolution/Rfree so we can independently sanity-check
# RABDAM-criteria-independence at scale, not just on 3 hand-picked entries.
FIELDS = ["BNET", "PBNET", "RESOLUTION", "RFREE", "SPACEGROUP", "VERSION"]


def fetch_one(pdbid: str, session: requests.Session, cache: Path) -> dict:
    """Return a dict with entry_id, status (ok/not_found/error), and the
    FIELDS values (None if not applicable). Cached -- a re-run is free."""
    cache_file = cache / f"{pdbid.lower()}.json"
    if cache_file.exists():
        body = cache_file.read_text()
        http_status = 200  # cache only ever stores a response body, status inferred below
    else:
        try:
            r = session.get(URL.format(pdbid=pdbid.lower()), timeout=30)
        except requests.RequestException as exc:
            return {"entry_id": pdbid, "status": "fetch_error", "detail": str(exc),
                     **{f: None for f in FIELDS}}
        http_status = r.status_code
        body = r.text
        cache_file.write_text(body)
        time.sleep(SLEEP)

    try:
        data = json.loads(body)
    except json.JSONDecodeError:
        return {"entry_id": pdbid, "status": "parse_error", "detail": body[:200],
                 **{f: None for f in FIELDS}}

    if isinstance(data, dict) and data.get("error"):
        return {"entry_id": pdbid, "status": "not_found", "detail": data["error"],
                 **{f: None for f in FIELDS}}

    props = data.get("properties", {})
    row = {"entry_id": pdbid, "status": "ok", "detail": ""}
    for f in FIELDS:
        row[f] = props.get(f)
    return row


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--entries", type=Path, default=Path("data/raw/hewl_entries.json"))
    ap.add_argument("--cache", type=Path, default=Path(".cache_pdbredo"))
    ap.add_argument("--out", type=Path, default=Path("data/derived/pdbredo_bnet.csv"))
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--email", default="franciscomurphyperez1@gmail.com")
    args = ap.parse_args()

    args.cache.mkdir(exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)

    ids = [d["identifier"] for d in json.loads(args.entries.read_text())]
    if args.limit:
        ids = ids[: args.limit]

    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT.format(email=args.email)

    rows = []
    for i, pdbid in enumerate(ids, 1):
        row = fetch_one(pdbid, session, args.cache)
        rows.append(row)
        if i % 100 == 0:
            print(f"  ...{i}/{len(ids)}", file=sys.stderr)

    with args.out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["entry_id", "status", "detail", *FIELDS])
        w.writeheader()
        w.writerows(rows)

    # -------------------- summary --------------------
    from collections import Counter
    n = len(rows)
    status_counts = Counter(r["status"] for r in rows)
    print("=" * 60)
    print(f"PDB-REDO fetch: {n} entries")
    print("-" * 60)
    for s in ("ok", "not_found", "parse_error", "fetch_error"):
        c = status_counts.get(s, 0)
        print(f"  {s:<14} {c:5d}  ({100*c/n:5.1f}%)")
    print("=" * 60)

    ok = [r for r in rows if r["status"] == "ok"]
    has_bnet = [r for r in ok if r["BNET"] not in (None, "")]
    print(f"\nof {len(ok)} entries found in PDB-REDO:")
    print(f"  has BNET value       {len(has_bnet):5d}  ({100*len(has_bnet)/len(ok):5.1f}%)" if ok else "  (none found)")

    not_found = [r["entry_id"] for r in rows if r["status"] == "not_found"]
    print(f"\nnot_found ({len(not_found)} entries):")
    print(" ", ", ".join(not_found[:40]), "..." if len(not_found) > 40 else "")

    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
