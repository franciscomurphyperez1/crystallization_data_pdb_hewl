# HEWL crystallization conditions

> **Status: paused 2026-07-27.** The paper-curation pipeline (stages 2-5
> below: paper reachability, crystallization text, gold set, PDB-side
> extractor, automatic LLM extractor) is on hold, not abandoned — nothing
> here is deleted or broken, everything stays usable for a resume later.
> A simpler, PDB-only sibling project picks up the same Bnet-vs-category
> objective at `~/doc/bnet` (no paper text, no LLM, no per-entry curation —
> see that repo's own README for why and its known lower-confidence
> tradeoff). See `CLAUDE.md` for the same note.

Build a database of what was actually in the crystallization drop for hen
egg-white lysozyme structures: precipitant, buffer, pH, cryoprotectant, and any
additional small molecule. Two sources — the **paper** and the PDB
**`exptl_crystal_grow.pdbx_details`** field — recorded separately and compared.

Test case is HEWL (UniProt P00698).

## Why (the actual objective)

The deliverable is a boxplot of **Bnet** (specific radiation damage, computed
by RABDAM from the deposited structure's B-factors — see `GarmanGroup/RABDAM`)
on the y-axis against categorical variables on the x-axis, across all HEWL
X-ray entries. Bnet itself needs only the PDB coordinate file; the hard part,
and the reason this whole paper-vs-`pdbx_details` reconciliation pipeline
exists, is building reliable categorical labels for every entry.

x-axis categories:

- acidic vs. basic crystallization pH
- synchrotron vs. home/rotating-anode X-ray source
- nitrate precipitant vs. other precipitant
- heavy atoms in the crystallization drop vs. absent
  (following RADDOSE-3D's own cutoff: atomic number > 8, heavier than oxygen)

### Bnet scope — most of the 1320 entries can't be used at all

RABDAM's `filter=True` option checks four *official* requirements before
trusting a Bnet/Bnet-percentile value (confirmed from the raw README, not a
summary): `Rfree < 0.4`, `resolution <= 3.5 Å`, **`80 K <= temperature <=
120 K`**, and no Glu/Asp residue with occupancy < 1 across conformers. The
temperature one is brutal at corpus scale: only **670 of 1320 entries
(50.8%)** are confirmed within 80–120 K (`diffrn.ambient_temp`, the
*collection* temperature — not `exptl_crystal_grow.temp`, which is growth
temperature and irrelevant here). 572 are confirmed outside it, 78 have no
recorded value at all (unknown, not assumed in-range). This isn't noise —
it tracks the historical adoption of cryo-crystallography (~0% out-of-range
in the 1970s pre-cryo era, rising to over half of entries by the 2020s,
reflecting the current popularity of deliberately-room-temperature methods:
SFX, serial crystallography, RT radiation-damage comparisons — exactly the
kind of papers this gold set keeps landing on).

Separately — **not an official RABDAM criterion, our own reasoning, don't
conflate the two** — a structure whose deposited model is merged/averaged
from many crystals (serial/SFX methods, or explicit multi-crystal series
like 5APD/5APC's 7-crystal THz comparison or 5APE/5APF's 12-crystal
reference) represents a different, unvalidated kind of Bnet than one from a
single coherent crystal's damage state. `exptl.crystals_number` catches this
*when populated* (reliable positive signal — the corpus has entries
recording thousands to tens of thousands of crystals, unmistakably serial/
SFX) but is **not a reliable negative signal**: several confirmed serial/SFX
entries in this project's gold set (6Q88, 6SIJ, 6SIK, 6SIL, 6SIM, 6WEB,
6YOC, 6YOE, 7BHM, 8WZV, 9RVO) record `crystals_number=1` in PDB metadata
despite being inherently multi-crystal by method — title/method keywords
(serial, SFX, XFEL, microcrystal, fixed-target, drop-on-drop) are the only
way to catch those, and that's a heuristic, not a guarantee. 6SIJ/6SIK/6SIL/
6SIM aren't even serial/SFX: they merge 4-5 separate crystals each
(Garcia-Bonete & Katona 2019's SAD-phasing paper) purely because higher
multiplicity helps recover a weak anomalous signal — no keyword hints at
that, the title just describes the data-processing method (CR/IBG,
univariate/multivariate). 6Q88 is a sharper version of the title-hint gap:
the keyword ("serial synchrotron crystallography") is only in the paper's
own citation title, not this PDB entry's `struct.title` ("RT structure of
HEWL at 5 kGy") — the two titles aren't the same string.

Don't just discard multi-crystal/out-of-scope entries from the analysis
without a second thought, though. **True XFEL entries are a plausible
damage-free control**, not just noise to exclude: femtosecond pulses are
specifically designed to outrun radiation damage ("diffraction before
destruction"), unlike synchrotron-based serial/multi-crystal methods (used
for other reasons — dose-spreading, experimental design — with no such
outrunning property). Of this project's flagged entries, 6WEB, 7BHM, 8WZV,
and 9RVO are true XFEL (`pdb_source='FREE ELECTRON LASER'`); 5APC/5APD/
5APE/5APF, 6YOC, 6YOE and 6Q88 are synchrotron-based and don't get the same
benefit of the doubt. If Bnet is real signal, the XFEL entries should
cluster near baseline/zero — worth plotting deliberately as a reference
point, not just filtering out. None of this project's curated entries are
removed from `gold.db` for any Bnet-scope reason — the crystallization-
chemistry curation stays valid regardless of Bnet applicability; these
flags are for filtering at Bnet-analysis time only.

`data/derived/bnet_scope_exclusions.csv` lists, for all 1320 entries, which
of these two concerns apply (`temp_status`: in_range/out_of_range/unknown;
`flagged_multi_crystal`: bool, from `crystals_number` or a title hint) —
regenerate from `hewl_entries.json`, no new fetch needed. Whoever builds the
actual Bnet dataset should filter on this before running RABDAM, not after.

Curation is a **random sample**, not a deliberately selected pilot. An
earlier 20-acid/20-basic-pH pilot (plus "sister" entries — same crystal/study,
different deposited structures, e.g. 4LT0 with 4LT3/4NSG/4NSH/4NSI/4NSJ/4NSF —
sampled for a related Cα RMSD boxplot at `/home/murphy/doc/rmsd/rmsd.qmd`,
separate repo, same PhD) was retired: a hand-picked set of pH extremes is the
wrong shape for scoring an automatic extractor's accuracy honestly. See
`sample_gold.py` below for the current sampling method.

## Environment

`uv` manages everything. Never call `pip` or a bare `python`.

```bash
uv run src/fetch_entries.py            # PDB metadata -> data/raw/hewl_entries.json
uv run src/recon_availability.py --email <e>   # can we reach the papers?
uv run src/extract_sections.py --email <e>     # crystallization text + anchors
uv run src/sample_gold.py --fraction 0.075 --seed 1337   # random gold sample -> gold.db
uv run src/curate.py                    # interactive curation, entry-centric
uv run quarto render notebooks/data_exploration.qmd
```

Quarto needs `QUARTO_PYTHON` pointing at `.venv/bin/python` (set in `.Renviron`)
and the `hewl` jupyter kernel.

## Layout

```
src/          importable modules. Anything slow, networked, or cached lives here.
notebooks/    .qmd exploration. Imports from src/, never redefines it.
data/raw/     API dumps. Gitignored, regenerable.
data/derived/ parsed tables, extracted spans, and gold.db. Tracked.
.cache_*/     API response caches. Gitignored. Re-runs are free.
```

`gold.db` (SQLite) is tracked as a binary, same as the CSVs it replaced —
git handles the diff opaquely but the file is small. `curate.py` copies it to
`gold.bak` once per session automatically; that backup is gitignored.

A chunk stays in the notebook while it is still changing, and graduates to
`src/` once it stops.

## Data model

The core store is `data/derived/gold.db` (SQLite; schema in
`src/db_schema.sql`), populated by `sample_gold.py` and filled in by
`curate.py`. Four tables:

| table | grain | meaning |
|---|---|---|
| `entries` | one row per sampled PDB entry | read-only PDB fields (`pdb_ph`, `pdb_details`=`pdbx_details`, `pdb_source`, space group, resolution) plus curated `ph_curated`/`ph_is_pd`/`status`; `sample_set` (`random_v1` = the actual random draw, keep statistically clean for extractor scoring; `sister_of_random` = added by hand because it's the same crystal/experiment as a randomly-drawn entry — free coverage, but don't mix into extractor scoring), `sister_group` (space-separated entry_ids of the related-structure family, when known), and `family_order` (this entry's position on that family's natural experimental axis — soak seconds, dose, hit count — not a display rank; NULL when the family has no single natural order) |
| `papers` | one row per unique paper (deduped by DOI) | `paragraph_text` = the fetched crystallization text; `defers_flag` marks "as described previously" |
| `components` | **one row per component**, not per entry | see below — the table that used to be `gold_components.csv` |
| `flags` | one row per specific missing/uncertain fact | replaces the old free-text `needs_review` blob |

`components` columns (unchanged in spirit from the retired CSV):

| column | meaning |
|---|---|
| `entry_id` | which structure (joins to `entries`) |
| `role` | buffer / precipitant / ligand / additive / cryoprotectant / scavenger / ligand_solvent |
| `name_raw` | exactly as the curator or paper wrote it |
| `inchikey` | molecular identity, resolved via PubChem |
| `system` | buffer family (acetate, citrate, …) for grouping |
| `polymer_mw` | for PEG and friends, which have no single InChIKey |
| `conc_low`, `conc_high` | equal when a single value was reported |
| `conc_text` | **verbatim** string from the source |
| `conc_unit` | the paper's own unit (mM, M, %(w/v), …) — no forced mM conversion |
| `reported_as` | which stage the crystal was actually in — `drop` (growth; also covers batch-method mixes and anything the paper calls "reservoir"), `mother_liquor`, `protein_stock`, `harvesting`, `cryo_soak`, `ligand_soak`, `unspecified`. No `reservoir`: a crystal never physically sits there, so its concentration can't explain anything about the crystal — the CHECK constraint enforces this |
| `source` | paper / pdb / inferred |
| `duplicated_from` | lineage for rule 8 clones |

Every value a curator can't fill in gets a row in `flags` instead of a blank
with no explanation: `field` (`ph`/`concentration`/`reported_as`/`conc_text`/
`identity`/`multi_structure`/`defers`/`note`), `flag_text` (a specific
sentence, e.g. *"could not find a concentration value for buffer (sodium
acetate) in paper"*), `origin` (`auto` = the tool generated it, `curator` =
typed in response to a "why is this blank" prompt).

"Heavy atom in the drop" and "nitrate vs. other" (the two Bnet-plot
categories that need curation — see Why, above) are **not** separate
columns. They're derived at query time from `components.name_raw` /
`system` / `inchikey`: any resolved element with Z>8 is heavy, any
precipitant/additive whose system or name contains nitrate is the nitrate
category. Don't add boolean flag columns for them.

## Pipeline state

**Paused 2026-07-27** after stage 5 reached full-corpus coverage (see
status note at the top of this file). Numbers below are as of the pause,
not stale placeholders — resume from here if this pipeline picks back up.

| stage | status |
|---|---|
| 0 — PDB metadata | done. 1320 entries, 93.6% with crystallization details |
| 1 — paper reachability | done. 705 entries / 280 papers (53%) |
| 2 — crystallization text | done. 144 XML papers, 128 usable, 333 entries (has_conc filter dropped 2026-07-27, was 318) |
| 2b — entry anchoring | done. 545 anchors, 275/326 multi-structure entries |
| 3 — gold set | **done.** 23 randomly-sampled entries + 77 sister entries (one HEWL-only sister family per original entry), 100/100 entries user-reviewed (`status='done'`) |
| 4 — PDB-side extractor | not started. Parse `pdbx_details` into the same schema (picked up PDB-only, more broadly, in `~/doc/bnet`) |
| 5 — automatic extractor | **done, paused here.** 333/333 entries extracted (`extract_auto.py`), 86.4% recall (304/352 components) against the 100-entry gold set, 0 entries at 0% recall, pH 97.9% — see `score_auto_extract_full.md` |
| 6 — PDF route | not started. 315 entries reachable via Unpaywall |

Stage 4 is the actual result: join paper rows against PDB rows and count where
they disagree.
