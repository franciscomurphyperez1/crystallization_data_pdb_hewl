#!/usr/bin/env python3
"""
recon_availability.py -- stage 0b: can we actually get the papers?

Reads data/raw/hewl_entries.json (from fetch_entries.py) and for every entry
with a PubMed ID or DOI asks:
    1. Europe PMC -- indexed? open access? full-text XML available?
       PMID is tried first (direct lookup), DOI second (search query).
    2. Unpaywall  -- if EPMC has no full text, is there an OA PDF anywhere?

Writes data/derived/recon_availability.csv and prints a summary.
Responses are cached in .cache_recon/ so re-runs are free.

Usage:
    uv run src/recon_availability.py --email you@example.org
    uv run src/recon_availability.py --email you@example.org --limit 50 --skip-unpaywall

Requires: requests
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import time
from dataclasses import dataclass, asdict, fields
from pathlib import Path

import requests

EPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
UNPAYWALL = "https://api.unpaywall.org/v2/{doi}"
USER_AGENT = "hewl-crystallization-recon/0.2 (mailto:{email})"

SLEEP = 0.34   # EPMC asks for <=3 req/s


# --------------------------------------------------------------------------
# cache
# --------------------------------------------------------------------------

class Cache:
    def __init__(self, root: Path):
        self.root = root
        self.root.mkdir(parents=True, exist_ok=True)

    def _path(self, namespace: str, key: str) -> Path:
        d = self.root / namespace
        d.mkdir(exist_ok=True)
        return d / f"{hashlib.sha256(key.encode()).hexdigest()[:24]}.json"

    def get(self, namespace: str, key: str):
        p = self._path(namespace, key)
        if p.exists():
            try:
                return json.loads(p.read_text())
            except json.JSONDecodeError:
                return None
        return None

    def put(self, namespace: str, key: str, value) -> None:
        self._path(namespace, key).write_text(json.dumps(value))


# --------------------------------------------------------------------------
# record
# --------------------------------------------------------------------------

@dataclass
class Row:
    entry_id: str
    pmid: str = ""
    doi: str = ""
    year: str = ""
    has_details: bool = False
    details_len: int = 0
    # Europe PMC
    epmc_lookup: str = ""          # which id found it: pmid | doi | ""
    pmcid: str = ""
    epmc_is_oa: bool = False
    epmc_has_xml: bool = False
    # Unpaywall
    unpaywall_is_oa: bool = False
    unpaywall_pdf: str = ""
    unpaywall_license: str = ""
    # verdict
    route: str = "none"            # epmc_xml | unpaywall_pdf | none | no_id


# --------------------------------------------------------------------------
# local report
# --------------------------------------------------------------------------

def load_entries(path: Path) -> list[Row]:
    rows: list[Row] = []
    for e in json.loads(path.read_text()):
        data = e.get("data", {}) or {}
        c = data.get("rcsb_primary_citation") or {}

        details = ""
        for g in (data.get("exptl_crystal_grow") or []):
            if g and g.get("pdbx_details"):
                details = g["pdbx_details"]
                break

        rows.append(Row(
            entry_id=e.get("identifier", ""),
            pmid=str(c.get("pdbx_database_id_PubMed") or "").strip(),
            doi=(c.get("pdbx_database_id_DOI") or "").strip(),
            year=str(c.get("year") or ""),
            has_details=bool(details),
            details_len=len(details),
        ))
    return rows


# --------------------------------------------------------------------------
# Europe PMC
# --------------------------------------------------------------------------

def epmc_query(query: str, session: requests.Session, cache: Cache) -> dict:
    cached = cache.get("epmc", query)
    if cached is not None:
        return cached

    try:
        r = session.get(
            EPMC_SEARCH,
            params={"query": query, "format": "json",
                    "resultType": "core", "pageSize": 1},
            timeout=30,
        )
        r.raise_for_status()
        payload = r.json()
    except Exception as exc:
        print(f"  ! EPMC failed for {query}: {exc}", file=sys.stderr)
        payload = {}
    time.sleep(SLEEP)

    cache.put("epmc", query, payload)
    return payload


def apply_epmc(row: Row, payload: dict) -> bool:
    """Fill EPMC fields. Returns True if a record was found."""
    results = (payload.get("resultList") or {}).get("result") or []
    if not results:
        return False
    res = results[0]

    row.pmcid = str(res.get("pmcid") or "")
    row.epmc_is_oa = str(res.get("isOpenAccess") or "N").upper() == "Y"

    in_epmc = str(res.get("inEPMC") or "N").upper() == "Y"
    has_ft = bool((res.get("fullTextIdList") or {}).get("fullTextId"))
    row.epmc_has_xml = bool(row.pmcid) and row.epmc_is_oa
    return True

def resolve_epmc(row: Row, session: requests.Session, cache: Cache) -> None:
    """PMID first (direct lookup), DOI second (search)."""
    if row.pmid:
        if apply_epmc(row, epmc_query(f'EXT_ID:{row.pmid} AND SRC:MED',
                                      session, cache)):
            row.epmc_lookup = "pmid"
            if row.epmc_has_xml:
                return
    if row.doi and not row.epmc_has_xml:
        if apply_epmc(row, epmc_query(f'DOI:"{row.doi}"', session, cache)):
            row.epmc_lookup = row.epmc_lookup or "doi"


# --------------------------------------------------------------------------
# Unpaywall
# --------------------------------------------------------------------------

def query_unpaywall(doi: str, email: str, session: requests.Session,
                    cache: Cache) -> dict:
    cached = cache.get("unpaywall", doi)
    if cached is not None:
        return cached

    payload = {}
    try:
        r = session.get(UNPAYWALL.format(doi=doi),
                        params={"email": email}, timeout=30)
        if r.status_code != 404:
            r.raise_for_status()
            payload = r.json()
    except Exception as exc:
        print(f"  ! Unpaywall failed for {doi}: {exc}", file=sys.stderr)
    time.sleep(SLEEP)

    cache.put("unpaywall", doi, payload)
    return payload


def apply_unpaywall(row: Row, payload: dict) -> None:
    if not payload:
        return
    row.unpaywall_is_oa = bool(payload.get("is_oa"))
    best = payload.get("best_oa_location") or {}
    row.unpaywall_pdf = best.get("url_for_pdf") or best.get("url") or ""
    row.unpaywall_license = best.get("license") or ""


# --------------------------------------------------------------------------
# summary
# --------------------------------------------------------------------------

def summarise(rows: list[Row]) -> None:
    n = len(rows)
    if not n:
        print("no entries")
        return

    def pct(k):
        return f"{k:5d}  ({100 * k / n:5.1f}%)"

    epmc_xml = [r for r in rows if r.epmc_has_xml]
    uw_only = [r for r in rows if not r.epmc_has_xml and r.unpaywall_pdf]
    nothing = [r for r in rows if r.route == "none"]
    no_id = [r for r in rows if r.route == "no_id"]

    print(f"\n{'=' * 58}")
    print(f"entries                              {n:5d}")
    print("-" * 58)
    print(f"  PDB crystallization details        {pct(sum(r.has_details for r in rows))}")
    print(f"  no PMID and no DOI                 {pct(len(no_id))}")
    print(f"  Europe PMC full-text XML           {pct(len(epmc_xml))}")
    print(f"  OA PDF via Unpaywall only          {pct(len(uw_only))}")
    print(f"  no full text by either route       {pct(len(nothing))}")
    print("-" * 58)
    print(f"  REACHABLE FULL TEXT                {pct(len(epmc_xml) + len(uw_only))}")
    print("=" * 58)

    by: dict[str, int] = {}
    for r in rows:
        if r.epmc_lookup:
            by[r.epmc_lookup] = by.get(r.epmc_lookup, 0) + 1
    if by:
        print("\nEPMC record found via:  " +
              "  ".join(f"{k}={v}" for k, v in sorted(by.items())))

    lic: dict[str, int] = {}
    for r in rows:
        if r.unpaywall_license:
            lic[r.unpaywall_license] = lic.get(r.unpaywall_license, 0) + 1
    if lic:
        print("\nOA licences (what is safe to commit):")
        for k, v in sorted(lic.items(), key=lambda kv: -kv[1]):
            print(f"  {k:<28} {v:4d}")

    # multi-structure papers: one crystallization paragraph, many entries
    seen: dict[str, list[str]] = {}
    for r in rows:
        key = r.doi.lower() or (f"pmid:{r.pmid}" if r.pmid else "")
        if key:
            seen.setdefault(key, []).append(r.entry_id)
    shared = {k: v for k, v in seen.items() if len(v) > 1}
    if shared:
        multi = sum(len(v) for v in shared.values())
        print(f"\nMulti-structure papers: {len(shared)} papers cover "
              f"{multi} entries ({100 * multi / n:.1f}%)")
        for k, v in sorted(shared.items(), key=lambda kv: -len(kv[1]))[:5]:
            print(f"  {len(v):3d}  {k}  e.g. {', '.join(v[:4])}")

    decades: dict[str, int] = {}
    for r in rows:
        if r.year[:3].isdigit():
            decades[f"{r.year[:3]}0s"] = decades.get(f"{r.year[:3]}0s", 0) + 1
    if decades:
        print("\nPublication decade:")
        for k in sorted(decades):
            print(f"  {k}  {decades[k]:4d}")


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", type=Path,
                    default=Path("data/raw/hewl_entries.json"))
    ap.add_argument("--email", required=True, help="required by Unpaywall")
    ap.add_argument("--out", type=Path,
                    default=Path("data/derived/recon_availability.csv"))
    ap.add_argument("--cache", type=Path, default=Path(".cache_recon"))
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--skip-unpaywall", action="store_true")
    args = ap.parse_args()

    if not args.report.exists():
        sys.exit(f"not found: {args.report}  (run fetch_entries.py first)")

    rows = load_entries(args.report)
    if args.limit:
        rows = rows[: args.limit]
    print(f"loaded {len(rows)} entries")

    cache = Cache(args.cache)
    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT.format(email=args.email)

    for i, row in enumerate(rows, 1):
        if not row.pmid and not row.doi:
            row.route = "no_id"
            continue

        resolve_epmc(row, session, cache)

        if not row.epmc_has_xml and row.doi and not args.skip_unpaywall:
            apply_unpaywall(row, query_unpaywall(row.doi, args.email,
                                                 session, cache))

        row.route = ("epmc_xml" if row.epmc_has_xml
                     else "unpaywall_pdf" if row.unpaywall_pdf
                     else "none")

        if i % 50 == 0:
            print(f"  ...{i}/{len(rows)}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[f.name for f in fields(Row)])
        w.writeheader()
        for row in rows:
            w.writerow(asdict(row))
    print(f"\nwrote {args.out}")

    summarise(rows)


if __name__ == "__main__":
    main()
