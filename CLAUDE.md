# HEWL crystallization conditions

Build a database of what was actually in the crystallization drop for hen
egg-white lysozyme structures: precipitant, buffer, pH, cryoprotectant, and any
additional small molecule. Two sources — the **paper** and the PDB
**`exptl_crystal_grow.pdbx_details`** field — recorded separately and compared.
Where they disagree, the disagreement is the result.

Test case is HEWL (UniProt P00698) because it has 1320 X-ray entries spanning six
decades, a tiny condition space, and enough repetition to make errors visible.

## Why (the actual objective)

This database is instrumental, not the end goal. The deliverable is a boxplot
of **Bnet** (specific radiation damage, computed by RABDAM from the deposited
structure's B-factors — see `GarmanGroup/RABDAM`) on the y-axis against
categorical variables on the x-axis, across all HEWL X-ray entries, for a PhD
thesis on radiation damage in protein crystallography. Bnet itself needs only
the PDB coordinate file; the hard part, and the reason this whole
paper-vs-`pdbx_details` reconciliation pipeline exists, is building reliable
categorical labels for every entry.

x-axis categories:

- acidic vs. basic crystallization pH
- synchrotron vs. home/rotating-anode X-ray source
- nitrate precipitant/additive vs. other — nitrate is a known electron
  scavenger (radioprotector) at cryotemperatures: De la Mora et al. 2011
  (J. Synchrotron Rad. 18, 346-357, HEWL-specific) showed 0.5 M nitrate
  roughly doubles global dose tolerance and delays disulfide-bond damage
  >5-fold by intercepting solvated electrons (NO₃⁻ + e⁻_aq → NO₂ + ...).
  Note this is the electron/reductive-damage pathway; Bnet specifically
  measures Glu/Asp decarboxylation, the hole/•OH-scavenging pathway that
  ascorbate (not nitrate) protects best — so nitrate's effect on Bnet may be
  weaker than its effect on disulfide-based damage metrics.
- heavy atoms present vs. absent in the crystallization drop — "heavy atom"
  follows RADDOSE-3D's own cutoff (`SOLVENTHEAVYCONC` docs, section 2.24):
  **atomic number > 8 (heavier than oxygen)**; "oxygen and lighter elements
  should not be specified." So H/He/Li/Be/B/C/N/O don't count, and
  everything from F/Na upward does — S, P (outside nucleotides), Cl, Na, Mg,
  Ca, transition metals, classic phasing heavy atoms (Hg, Pt, Au, Gd, …), etc.
  RADDOSE-3D auto-derives protein heavy atoms from a PDB entry's modelled
  coordinates but *cannot* derive solvent/drop heavy-atom content from the PDB
  file at all — that value has to come from the paper or `pdbx_details`,
  which is exactly what this category supplies.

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
way to catch those, and that's a heuristic, not a guarantee. This one
isn't even serial/SFX: 6SIJ/6SIK/6SIL/6SIM merge 4-5 separate crystals
each (Garcia-Bonete & Katona 2019's SAD-phasing paper) purely because
higher multiplicity helps recover a weak anomalous signal — no keyword at
all hints at that, the title just describes the data-processing method
(CR/IBG, univariate/multivariate). Note the paper is internally
inconsistent about the exact split (Table 1 says lysozyme CR=5/IBG=4
crystals, the Methods text says CR=4/IBG=5) — Table 1 taken as
authoritative here, but flagged as unresolved in `gold.db`. 6Q88 is a
sharper version of the title-hint gap specifically: the keyword ("serial
synchrotron crystallography") is only in the paper's own citation title,
not this PDB entry's `struct.title` ("RT
structure of HEWL at 5 kGy") — the two titles aren't the same string and a
regex checking only one will miss hits sitting in the other.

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
| `entries` | one row per sampled PDB entry | read-only PDB fields (`pdb_ph`, `pdb_details`=`pdbx_details`, `pdb_source`, space group, resolution) plus curated `ph_curated`/`ph_is_pd`/`status`; `sample_set` (`random_v1` = the actual random draw, keep statistically clean for extractor scoring; `sister_of_random` = added by hand because it's the same crystal/experiment as a randomly-drawn entry — free coverage, but don't mix into extractor scoring) and `sister_group` (space-separated entry_ids of the related-structure family, when known) |
| `papers` | one row per unique paper (deduped by DOI) | `paragraph_text` = the fetched crystallization text; `defers_flag` marks "as described previously" |
| `components` | **one row per component**, not per entry | see below — the table that used to be `gold_components.csv` |
| `flags` | one row per specific missing/uncertain fact | replaces the old free-text `needs_review` blob |

`components` columns (unchanged in spirit from the retired CSV):

| column | meaning |
|---|---|
| `entry_id` | which structure (joins to `entries`) |
| `role` | buffer / precipitant / ligand / additive / cryoprotectant / scavenger |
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

### Rules — these are not negotiable

1. **Blank is data.** If a paper does not state a value, the field stays empty
   with `source=paper`. That records the paper's silence, which is measurable.
   Never fill it from another source in the same row.

2. **Never inherit across a citation.** A paper saying "as described previously"
   does not license copying the cited paper's numbers. 3A3Q is the proof: the
   cited paper says 20 mM sodium acetate, the depositor says 0.1 M, five-fold
   apart, and the depositor ran *this* experiment. ~30% of papers defer like
   this.

3. **PDB values are new rows, never overwrites.** A `source=pdb` row sits
   alongside the `source=paper` row for the same component. Overwriting destroys
   both the silence and the disagreement — the two things this database exists
   to measure.

4. **`source` never changes after curation.** It describes where that row's
   numbers came from. Precedence (prefer paper, fall back to PDB) is applied at
   query time, not by mutating the table.

5. **Every value needs an evidence span.** The literal sentence it came from —
   `papers.paragraph_text` (and `entries.anchor_text` for multi-structure
   disambiguation). The gold sample is restricted to entries with fetched
   Europe PMC XML text in the first place (see Why, above), so there is no
   hand-pasted-PDF fallback to keep track of: it is always the same text the
   automatic extractor will read, which is what makes the eventual comparison
   fair.

6. **Store ranges, never midpoints.** "2–10% NaCl" is `conc_low=2,
   conc_high=10`. The midpoint is a number nobody pipetted, and a range usually
   means a screen.

7. **Identity by resolver, not by dictionary.** InChIKey for the molecule,
   `system` for the buffer family, `polymer_mw` for polydisperse polymers.
   No fuzzy string matching, no hand-maintained synonym table. The ~22-entry
   `SYSTEM_MAP` is a chemical grouping, not a spelling-variant list.

8. **A crystal remembers its last solution — but only if it had time to get
   there.** Twelve hours in a 12% NaCl harvesting solution overwrites two days
   of growth in 2–10% (2XJW). Multi-day soaks do too (7A70's 5-day TiBALDH
   soak, 9RBT's 7-day decavanadate soak, 8QCU's 38-week incubation). But growth
   itself takes days to weeks, and the last step before flash-freezing is
   often a quick cryo-dip — seconds to a couple of minutes, and frequently not
   even stated. That dip does not have time to displace a growth-scale
   equilibration. There is no fixed cutoff — it depends on the solute (a
   specifically-*binding* heavy atom is slower than a free ion, since it's
   binding-rate-limited, not just diffusion-limited) and the crystal (solvent
   content, temperature). Mizutani et al. 2014 (3WU8's paper) is a useful
   calibration, not a universal number: even 40 minutes of soaking a HEWL
   crystal in K2PtCl6 hadn't reached the same state as 44 hours — Pt was still
   redistributing from kinetically fast sites to thermodynamically favored
   ones — but that's specific Pt–protein coordination chemistry, not a simple
   ion equilibrating through solvent channels, so it's not directly
   transferable to e.g. NaCl in a cryo bath.

   Practically: when a soak/dip duration is unstated (the common case for
   cryoprotection), curate both the growth-stage and dip-stage values as
   separate rows (`curate.py`'s `d` duplicates a row for exactly this), but
   note that the growth-stage value is more likely representative of the
   crystal's bulk composition — days/weeks of growth against seconds/minutes
   of dipping. When a duration *is* stated and exceeds roughly an hour, flag
   it for a closer look rather than trusting "last solution wins" outright.
   Trust it at face value only for soaks stated in hours-to-days.

9. **Presence is evidence, absence is not.** A modelled Cl⁻ means NaCl was
   present. No modelled Cl⁻ means nothing — a third of NaCl-grown HEWL entries
   have none, because it depends on resolution and how the solvent was built.
   Positive labels only.

10. **Vapor diffusion equilibrates to the reservoir; batch method does not.**
    A hanging/sitting drop starts at roughly half the reservoir concentration
    (1:1 mix with protein) but exchanges water with the reservoir until the
    drop matches it — so the stated reservoir/precipitant concentration is
    generally what's in the mature crystal, and should be curated as-is, not
    halved. Batch method has no such exchange: two solutions are mixed once
    and sealed, so if the paper states a pre-mix stock concentration, the
    actual drop is fixed at the diluted value forever. 3WU8 is the proof —
    batch method, protein in plain water, paper states the pre-mix recipe
    (100 mM acetate, 1.4 M NaCl); `pdbx_details` independently shows exactly
    the halved value (0.05 M, 0.7 M), confirming the drop really did stay at
    the diluted concentration. When batch-method text is ambiguous about
    pre- vs. post-mix, check whether `pdbx_details` corroborates the raw or
    the halved value before deciding which to curate — it varies paper to
    paper (compare 6Q88/7BHM/8WZV, where `pdbx_details` matches the raw,
    un-halved precipitant recipe instead).

## Pipeline state

| stage | status |
|---|---|
| 0 — PDB metadata | done. 1320 entries, 93.6% with crystallization details |
| 1 — paper reachability | done. 705 entries / 280 papers (53%) |
| 2 — crystallization text | done. 144 XML papers, 118 usable, 309 entries |
| 2b — entry anchoring | done. 545 anchors, 275/326 multi-structure entries |
| 3 — gold set | **in progress.** 23 randomly-sampled entries + 77 sister entries (one HEWL-only sister family per original entry, added 2026-07-21), 312 components, first pass done on all, user review in progress entry-by-entry (6 originals + their sister families reviewed so far: 3WU8, 4H94, 4PHI, 5APD, 5KXP, 6Q88) |
| 4 — PDB-side extractor | not started. Parse `pdbx_details` into the same schema |
| 5 — automatic extractor | not started. Score against the gold set |
| 6 — PDF route | not started. 315 entries reachable via Unpaywall |

Stage 4 is the actual result: join paper rows against PDB rows and count where
they disagree.

## Mistakes already made — do not repeat

- **Reading coverage off a prefix.** RCSB returns IDs alphanumerically, so the
  first N entries skew old. A 25-entry smoke test reported growth temperature at
  40% (actually 86%) and PubMed at 100% (actually 79%). Sample randomly or run the full set.
- **`EXT_ID:"12345"` quoted.** Europe PMC returns zero hits for a quoted PMID.
  Unquoted works. DOI queries *do* need their quotes.
- **`inEPMC=Y` ≠ downloadable.** It means readable on the EPMC site. The REST
  `fullTextXML` endpoint serves only the Open Access subset — check
  `isOpenAccess`. Getting this wrong produced 26% silent 404s.
- **`\bm\b` for molar.** Cannot match `0.1M`; there is no word boundary between
  a digit and a letter. Use `M(?![a-zA-Z])`, and put `mM` first in the
  alternation.
- **Unanchored substrings in regexes.** A bare `drop` matched "Hy**drop**hobic";
  an unanchored `experimental` matched "Validation in experimental practice".
  Use `\b` and `.match()` on whole titles.
- **Whole methods sections are full of decoys.** Spectroscopy, synthesis and
  elemental analysis all contain concentrations. One paper's methods section
  offered `0.1 M phosphate buffer pH 7.0` (cyclic voltammetry) when the real
  answer was acetate pH 4.7. Filter to crystallization paragraphs first.
- **Defaults dressed as data.** An early schema defaulted `solution=reservoir`
  for buffers. Nothing said that. If the source is silent, say `unspecified`.
- **Minority space groups are not exotic polymorphs.** P4₁2₁2, P4₂2₁2 and
  P2₁2₁2 are almost entirely antibody–lysozyme complexes, because a UniProt
  search returns everything HEWL is *part of*. Check `polymer_entities` before
  theorising.
- **Space group alone does not identify a crystal form.** Carry the unit cell.
  P2₁2₁2 covers six unrelated packings; P4₂2₁2's nine entries are all one.
- **The paper may resolve multi-structure ambiguity after all.** Methods prose
  often lists several conditions without saying which PDB code got which — but
  Table 1 and the IUCr `PDB reference:` front-matter block usually do. Scan the
  whole document, not just `<sec>/<p>`.
- **A Results subsection can out-title the real Methods section.** "Structures
  ... Obtained by Cocrystallization" or "Crystallisation with X at the Y
  region" are Results/Discussion subheadings that match the `crystalli[sz]`
  regex just as readily as a real Methods subsection like "Protein
  crystallisation" — and since the search took the first match in document
  order, the narrative subsection (which appears earlier, under Results) won
  even when a proper Methods/Experimental Section existed later in the same
  paper (confirmed twice: 4PHI, 7BEB). Fixed by rejecting a crystallization-
  titled match if any ancestor `<sec>` is titled Results/Discussion/Conclusion
  (`SEC_NARRATIVE_EXCLUDE` in `extract_sections.py`). Known remaining gap: a
  paper studying two proteins can have two genuinely-Methods
  "...Crystallization..." subsections, one per protein, and the first match
  isn't necessarily the lysozyme one.
- **The HEWL-relevant sentence can sit in the *previous* subsection, not the
  crystallization one.** A multi-protein paper's "Reagents, buffers, and
  protein preparation" subsection can hold the actual protein-buffer/stock
  recipe (e.g. Koelmel et al. 2021, PMC8382735: "HEWL was purchased as dry
  powder... dissolved to reach a concentration of 50 mg/ml... 0.1 M sodium
  acetate pH 4.5, or 0.25 M CsCl") as its *last sentence*, with everything
  else in that subsection being another protein's purification detail. The
  following "Crystallization" subsection never repeats it, just says
  "protein solution." Not caught by the anchor pass either, since the
  sentence never names a PDB code. **Fixed**: `extract_sections.py` now
  widens a crystallization-titled match to its contiguous sibling
  subsections — backward through any immediately-preceding protein-prep/
  reagents-titled one(s), forward through any following crystallization- or
  data-collection-titled one(s) (`widen_to_sibling_subsections`,
  `SEC_PROTEIN_PREP`, `SEC_DATA_COLLECTION`) — and stops there, since
  structure-solution/refinement/discussion subsections afterward aren't
  relevant. Paragraphs naming HEWL/lysozyme/HEL get a plain-text `[HEWL] `
  prefix so a multi-protein paper's other-protein paragraphs are easy to
  skim past without deleting them (rule 5). Only fires when the JATS
  structure actually nests subsections under the crystallization one's
  parent; a paper whose "Experimental Section" runs flat with bold
  run-in sub-headings instead of real `<sec>` children (e.g. 4PHI) falls
  through unchanged to the existing paragraph-filtered Methods fallback.
- **`gold.db` writes can sit in the WAL file, invisible to `git diff`.**
  `curate.py` sets `PRAGMA journal_mode=WAL`, and that's a property of the
  database file itself, not the connection — any later script that opens
  `gold.db` with plain `sqlite3.connect()` inherits WAL mode too. A commit
  can land in `gold.db-wal` without ever touching `gold.db` on disk, so
  `git status`/`git diff` show nothing changed even though the write
  succeeded (confirmable by querying the db directly — the data's there,
  just not checkpointed). Run `conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")`
  before diffing or committing after any ad-hoc script that writes to
  `gold.db` outside of `curate.py`'s own session (which checkpoints on close).
- **`reservoir` is not a place a crystal is ever in.** Early curation used
  `reported_as='reservoir'` for the vapor-diffusion well solution, reasoning
  that it converges to the drop's concentration at equilibrium anyway — true,
  but beside the point. The reservoir compartment never physically contains
  the crystal, so its concentration could never be *why* an entry's Bnet
  looks the way it does — only the drop's chemistry could. 27 components
  across 13 entries had to be relabeled to `drop` (including two batch-method
  entries mislabeled `reservoir` when batch method has no reservoir at all).
  Fixed structurally, not just by convention: `reservoir` removed from the
  `reported_as` CHECK constraint and from `curate.py`'s menu entirely.

## Conventions

- Cache every network response; re-runs must be free.
- Flag rather than guess. Anything left blank or uncertain gets a specific
  row in `flags`, not a generic marker.
- Scripts print a summary table at the end — coverage percentages, not just
  "done".
- Never commit publisher PDFs. Commit the manifest, the extracted spans, and
  cc-by material only.
- `data/derived/gold.db` is hand-curated. `sample_gold.py` **refuses to touch
  an existing db** unless you pass `--append` (adds only entries not already
  present, never modifies existing rows) or `--force` (wipes it — same
  destructive intent as the old `migrate_gold.py` overwrite, use deliberately).
  `curate.py` copies it to `gold.bak` once per session automatically.
