Read `README.md` first — project purpose, Bnet objective, environment, data
model. This file is rules and mistakes only.

> **Paused 2026-07-27.** The paper-curation pipeline below (curate.py,
> extract_auto.py, gold.db) is on hold — don't pick up new curation or
> extraction work here without being explicitly told to resume it. The
> active work for the Bnet-vs-category objective is now in the sibling
> project `~/doc/bnet` (PDB-only, no paper text, no LLM — see its own
> README/CLAUDE.md). Everything in this repo stays as-is and usable for a
> resume later; this note is a stop sign, not a deletion.

## Rules — not negotiable

1. **Curating means: does the paper say what PDB already told us?** We
   already have PDB's data (`pdb_ph`, `pdb_details`, `source=pdb` rows). If
   the paper states the same fact, it becomes a `source=paper` row. If the
   paper is silent, the field stays blank — that blank *is* the data point,
   never filled from PDB or anywhere else to hide the gap. A citation ("as
   described previously") doesn't count as the paper saying it either — 3A3Q:
   the cited paper says 20 mM sodium acetate, the depositor says 0.1 M,
   five-fold apart, and the depositor ran *this* experiment (~30% of papers
   defer like this). `source` never changes after curation, and a
   `source=pdb` row sits alongside a `source=paper` row for the same
   component rather than overwriting it — precedence is decided later, at
   query time. Matching PDB against CURATED (agree / disagree / complement)
   is the whole point of this database, and that comparison happens later,
   not during curation.

2. **Every value needs an evidence span.** The literal sentence it came from —
   `papers.paragraph_text` (and `entries.anchor_text` for multi-structure
   disambiguation) — always the same text the automatic extractor will read,
   which is what makes the eventual comparison fair.

3. **Store ranges, never midpoints.** "2–10% NaCl" is `conc_low=2,
   conc_high=10`. The midpoint is a number nobody pipetted, and a range usually
   means a screen.

4. **Identity by resolver, not by dictionary.** InChIKey for the molecule,
   `system` for the buffer family, `polymer_mw` for polydisperse polymers (a
   polymer never gets an InChIKey — don't flag it as unresolved). No fuzzy
   string matching, no hand-maintained synonym table.

5. **A crystal remembers its last solution — but only if it had time to get
   there.** Twelve hours in a 12% NaCl harvesting solution overwrites two days
   of growth in 2–10% (2XJW). Multi-day soaks do too (7A70's 5-day TiBALDH
   soak, 9RBT's 7-day decavanadate soak, 8QCU's 38-week incubation). But growth
   itself takes days to weeks, and the last step before flash-freezing is
   often a quick cryo-dip — seconds to a couple of minutes, frequently unstated
   — which does not have time to displace a growth-scale equilibration. No
   fixed cutoff: it depends on the solute (a *binding* heavy atom is slower
   than a free ion — binding-rate-limited, not diffusion-limited) and the
   crystal (solvent content, temperature). Mizutani et al. 2014 (3WU8's paper)
   is a useful calibration, not a universal number: even 40 minutes of soaking
   a HEWL crystal in K2PtCl6 hadn't reached the same state as 44 hours.

   Practically: when a soak/dip duration is unstated, curate both the
   growth-stage and dip-stage values as separate rows (`curate.py`'s `d`
   duplicates a row for this), noting the growth-stage value is more likely
   representative of bulk composition. When a duration *is* stated and exceeds
   roughly an hour, flag it for a closer look rather than trusting "last
   solution wins" outright. Trust it at face value only for hours-to-days.

6. **Presence is evidence, absence is not.** A modelled Cl⁻ means NaCl was
   present. No modelled Cl⁻ means nothing — a third of NaCl-grown HEWL entries
   have none, because it depends on resolution and how the solvent was built.
   Positive labels only.

7. **Vapor diffusion equilibrates to the reservoir; batch method does not.**
    A hanging/sitting drop starts at roughly half the reservoir concentration
    but exchanges water with the reservoir until the drop matches it — curate
    the stated reservoir/precipitant concentration as-is, not halved. Batch
    method has no such exchange: two solutions are mixed once and sealed, so a
    stated pre-mix stock concentration means the actual drop is fixed at the
    diluted value forever. 3WU8 is the proof — batch method, paper states the
    pre-mix recipe (100 mM acetate, 1.4 M NaCl), `pdbx_details` independently
    shows the halved value (0.05 M, 0.7 M). When batch-method text is
    ambiguous about pre- vs. post-mix, check whether `pdbx_details`
    corroborates the raw or the halved value — it varies paper to paper
    (6Q88/7BHM/8WZV instead match the raw, un-halved recipe).
8. Most important rule of all. Answer if questions were asked. Before any actions taken, explain them.

## Conventions

- Stage 4 (PDB-side extractor) and stage 5 (automatic paper extractor) are
  one comparison, not two separate pipelines — the goal is always "does
  gold.db's paper-curated data match `pdbx_details`," across the same 4
  buckets (buffer, precipitant, cryoprotectant, ligand/drug/complex),
  each checked for heavy-atom presence. Build the comparison against
  `pdbx_details` first, using data already in `gold.db` (no new extractor
  needed — `pdbx_details` is one short sentence, a rules-based parser is
  enough, not an LLM) to get real agree/disagree numbers before investing
  in an LLM-based extractor for the full 1320-entry corpus.
- PDB carries more than `pdbx_details`: entry title, structural-model
  ligands (HETATM), resolution, pH, growth/collection temperature, and
  `exptl_crystal_grow.method` — a categorical (not free-text) field for
  vapor-diffusion/batch/counter-diffusion/etc., directly relevant to rule
  7 without having to infer method from prose.
- Cache every network response; re-runs must be free.
- Flag rather than guess. Anything left blank or uncertain gets a specific
  row in `flags` — a parameterized sentence naming the actual entry/role/
  value involved, not a generic category marker.
- Notes should state the finding, not narrate how you found it. Once
  something's been investigated and corrected, keep the short final answer,
  cut the investigative trail.
- Scripts print a summary table at the end — coverage percentages, not just
  "done".
- Never commit publisher PDFs. Commit the manifest, the extracted spans, and
  cc-by material only.
- `data/derived/gold.db` is hand-curated. `sample_gold.py` **refuses to touch
  an existing db** unless you pass `--append` (adds only new entries) or
  `--force` (wipes it, use deliberately). `curate.py` copies it to `gold.bak`
  once per session automatically.
- `entries.status='done'` means the *user* reviewed that entry (with or
  without help) — not that a first-pass extraction filled it in. Leave
  `in_progress` until the user has actually been through it.
- Identity (InChIKey) resolution is low priority. Heavy-atom presence only
  needs the element, usually legible straight off `name_raw` without a
  resolved InChIKey.

## Mistakes already made — do not repeat

- **Reading coverage off a prefix.** RCSB returns IDs alphanumerically, so the
  first N entries skew old. Sample randomly or run the full set.
- **`EXT_ID:"12345"` quoted.** Europe PMC returns zero hits for a quoted PMID.
  Unquoted works. DOI queries *do* need their quotes.
- **`inEPMC=Y` ≠ downloadable.** The REST `fullTextXML` endpoint serves only
  the Open Access subset — check `isOpenAccess`, or get silent 404s.
- **`\bm\b` for molar.** Cannot match `0.1M`; no word boundary between a digit
  and a letter. Use `M(?![a-zA-Z])`, and put `mM` first in the alternation.
- **Unanchored substrings in regexes.** A bare `drop` matched
  "Hy**drop**hobic". Use `\b` and `.match()` on whole titles.
- **Whole methods sections are full of decoys.** Spectroscopy, synthesis and
  elemental analysis all contain concentrations. Filter to crystallization
  paragraphs first.
- **Defaults dressed as data.** Never default a field to a specific value
  when the source is silent — say `unspecified`.
- **Minority space groups are not exotic polymorphs.** P4₁2₁2, P4₂2₁2 and
  P2₁2₁2 are almost entirely antibody–lysozyme complexes (a UniProt search
  returns everything HEWL is *part of*). Check `polymer_entities` first.
- **Space group alone does not identify a crystal form.** Carry the unit
  cell. P2₁2₁2 covers six unrelated packings.
- **The paper may resolve multi-structure ambiguity after all.** Table 1 and
  the IUCr `PDB reference:` block usually say which PDB code is which. Scan
  the whole document, not just `<sec>/<p>`.
- **A Results subsection can out-title the real Methods section.**
  "Crystallisation with X at the Y region" matches the same regex as a real
  Methods subsection, and a first-match search picked the narrative one
  (4PHI, 7BEB). Fixed: reject a crystallization-titled match if any ancestor
  `<sec>` is titled Results/Discussion/Conclusion (`SEC_NARRATIVE_EXCLUDE`).
  Remaining gap: a two-protein paper can have two genuinely-Methods
  "...Crystallization..." subsections, and the first match isn't necessarily
  the lysozyme one.
- **The HEWL-relevant sentence can sit in the *previous* or *next*
  subsection.** A multi-protein paper's "Reagents/protein preparation"
  subsection can hold the actual protein-buffer recipe as its last sentence
  (Koelmel et al. 2021), and cryo/dose detail can sit in "Data collection"
  afterward — neither gets caught by a search scoped to just the
  crystallization-titled subsection. Fixed: `widen_to_sibling_subsections`
  extends a crystallization match backward through protein-prep-titled
  siblings and forward through crystallization/data-collection-titled ones,
  stopping before structure-solution/discussion. Same problem recurs in a
  *flat* section using bold run-in labels instead of real `<sec>` children
  (4PHI's "Experimental Section") — `sec_paragraphs` now splits a leading
  `<bold>Label:</bold>` onto its own `## Label` line, and
  `keep_relevant_blocks` keeps a whole labeled block by category instead of
  per-paragraph keyword matching (which silently dropped 4PHI's "Sample
  preparation:" block — it never used any crystallization-specific keyword).
  Paragraphs naming HEWL/lysozyme/HEL/CEWL get a plain-text `[HEWL] ` prefix
  so another protein's paragraphs stay in the record but are easy to skim
  past. A title combining two prefixes ("X-ray diffraction data collection")
  needs both as independent optional groups, not one alternation, or it
  silently matches neither.
- **`<xref>` isn't always citation noise.** Skipping all `<xref>` content to
  drop bibliographic markers also dropped the visible number inside a table/
  figure reference — "Table `<xref ref-type="table">1</xref>`." rendered as
  "Table ." corpus-wide. Only skip `ref-type="bibr"` xrefs.
- **`gold.db` writes can sit in the WAL file, invisible to `git diff`.**
  `curate.py` sets `PRAGMA journal_mode=WAL`, a property of the file, not the
  connection — any ad-hoc script that opens `gold.db` inherits it. Run
  `conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")` before diffing or
  committing after any write outside `curate.py`'s own session.
- **`reservoir` is not a place a crystal is ever in.** The reservoir
  compartment never physically contains the crystal, so its concentration
  can't explain the crystal's Bnet — only the drop's chemistry can. Fixed
  structurally: removed from the `reported_as` CHECK constraint and from
  `curate.py`'s menu, not just by convention.
- **Having a paper's full text in context is not the same as reading it.**
  Read the full text of Martiel et al. 2020 including the section explaining
  X-ray data collection is coordinate-targeted at crystal positions only —
  then still speculated a claim that same section had already ruled out
  (steel-bead fiducials "counting" for dose purposes). When asked to read
  something end to end, actively check any claim against the specific
  passage that answers it before stating it — don't answer from a general
  assumption just because the surrounding text was technically read.
- **Never state a claim as verified ("confirmed on X") unless the check
  actually happened in that turn.** Caught three times with fabricated or
  unverified confidence (an invented attribution, a claim sourced from an
  AI-summarized fetch instead of the raw source, a "confirmed on RCSB" note
  that turned out to be the opposite of the real data). If reusing an older
  finding, re-verify before restating it with confidence.
