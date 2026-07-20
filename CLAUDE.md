# HEWL crystallization conditions

Build a database of what was actually in the crystallization drop for hen
egg-white lysozyme structures: precipitant, buffer, pH, cryoprotectant, and any
additional small molecule. Two sources — the **paper** and the PDB
**`exptl_crystal_grow.pdbx_details`** field — recorded separately and compared.
Where they disagree, the disagreement is the result.

Test case is HEWL (UniProt P00698) because it has 1320 X-ray entries spanning six
decades, a tiny condition space, and enough repetition to make errors visible.

## Environment

`uv` manages everything. Never call `pip` or a bare `python`.

```bash
uv run src/fetch_entries.py            # PDB metadata -> data/raw/hewl_entries.json
uv run src/recon_availability.py --email <e>   # can we reach the papers?
uv run src/extract_sections.py --email <e>     # crystallization text + anchors
uv run src/migrate_gold.py --in data/derived/manual_data_for_sampling.csv --resolve --email <e>
uv run src/curate.py --role buffer      # interactive curation
uv run quarto render notebooks/data_exploration.qmd
```

Quarto needs `QUARTO_PYTHON` pointing at `.venv/bin/python` (set in `.Renviron`)
and the `hewl` jupyter kernel.

## Layout

```
src/          importable modules. Anything slow, networked, or cached lives here.
notebooks/    .qmd exploration. Imports from src/, never redefines it.
data/raw/     API dumps. Gitignored, regenerable.
data/derived/ parsed tables and extracted spans. Tracked.
.cache_*/     API response caches. Gitignored. Re-runs are free.
```

A chunk stays in the notebook while it is still changing, and graduates to
`src/` once it stops.

## Data model

The core table is `data/derived/gold_components.csv`: **one row per component**,
not per entry. Wide format cannot express a cryoprotectant and a precipitant
coming from different solutions.

| column | meaning |
|---|---|
| `entry_id`, `title`, `doi` | which structure |
| `role` | buffer / precipitant / ligand / additive / cryoprotectant / scavenger |
| `name_raw` | exactly as the curator or paper wrote it |
| `inchikey` | molecular identity, resolved via PubChem |
| `system` | buffer family (acetate, citrate, …) for grouping |
| `polymer_mw` | for PEG and friends, which have no single InChIKey |
| `conc_low`, `conc_high` | equal when a single value was reported |
| `conc_text` | **verbatim** string from the source |
| `reported_as` | what the paper called the solution |
| `source` | paper / pdb / inferred |
| `evidence_ref` | joins to `gold_papers.csv` for the full span |
| `needs_review` | non-empty means a human must look |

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

5. **Every value needs an evidence span.** The literal sentence it came from.
   Prefer text fetched from Europe PMC XML over hand-pasted PDF text: no OCR
   damage, and it is the same text the automatic extractor will read, which is
   what makes the eventual comparison fair.

6. **Store ranges, never midpoints.** "2–10% NaCl" is `conc_low=2,
   conc_high=10`. The midpoint is a number nobody pipetted, and a range usually
   means a screen.

7. **Identity by resolver, not by dictionary.** InChIKey for the molecule,
   `system` for the buffer family, `polymer_mw` for polydisperse polymers.
   No fuzzy string matching, no hand-maintained synonym table. The ~22-entry
   `SYSTEM_MAP` is a chemical grouping, not a spelling-variant list.

8. **A crystal remembers its last solution.** Twelve hours in a 12% NaCl
   harvesting solution overwrites two days of growth in 2–10%. For questions
   about atomic composition, the last stage matters most — so the same chemical
   may need several rows at different `reported_as` stages. `curate.py` has `d`
   to duplicate a row for this.

9. **Presence is evidence, absence is not.** A modelled Cl⁻ means NaCl was
   present. No modelled Cl⁻ means nothing — a third of NaCl-grown HEWL entries
   have none, because it depends on resolution and how the solvent was built.
   Positive labels only.

## Pipeline state

| stage | status |
|---|---|
| 0 — PDB metadata | done. 1320 entries, 93.6% with crystallization details |
| 1 — paper reachability | done. 705 entries / 280 papers (53%) |
| 2 — crystallization text | done. 144 XML papers, 82 usable, 215 entries |
| 2b — entry anchoring | done. 545 anchors, 275/326 multi-structure entries |
| 3 — gold set | **in progress.** 86 components, curating `needs_review` |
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

## Conventions

- Cache every network response; re-runs must be free.
- Flag rather than guess. Anything inferred gets a `needs_review` reason.
- Scripts print a summary table at the end — coverage percentages, not just
  "done".
- Never commit publisher PDFs. Commit the manifest, the extracted spans, and
  cc-by material only.
- `data/derived/gold_components.csv` is hand-curated. **Re-running
  `migrate_gold.py` overwrites it.** Check `gold_components.backup.csv` before
  regenerating.
