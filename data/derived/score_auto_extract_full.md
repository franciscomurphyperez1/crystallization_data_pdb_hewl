# Auto-extractor: full 100-entry gold-set evaluation

## Method

Same blind-subagent protocol as the 10-entry pilot (`score_auto_extract_pilot.md`),
scaled to all 100 gold-set entries. Each entry's rules + PDB title + paper
`paragraph_text` were written to a self-contained prompt file; a fresh
`general-purpose` subagent (no conversation history, restricted to reading
only its own prompt file, no other tool access) extracted a JSON
components list and wrote it directly to a results file. Scored against
`gold.db` with `src/score_auto_extract_full.py` (role + name-synonym +
concentration-within-15%-tolerance matching, reported_as-agnostic).

## Headline numbers

- **Raw recall: 251/352 (71.3%)** of gold-curated facts found, across all 100 entries.
- **Recall excluding 10 structurally-impossible entries: 251/304 (82.6%)**.
- **pH: 78/95 correct (82.1%)** (5 entries have no gold pH to check).
- **59/86 entries (68.6%) had 100% recall** (excluding the 10 impossible ones).

## The 10 entries that can never work from this pipeline

`7BHK, 7BHL, 7BHM, 7BHN` (Butryn et al. 2021, drop-on-drop SFX,
10.1038/s41467-021-24757-7) and `7BMO, 7BMP, 7BMQ, 7BMR, 7BMS, 7BMT`
(Koelmel et al. 2021, 10.1038/s41598-021-95186-1) score 0% recall — not
because the extractor guessed wrong, but because **both papers defer their
actual crystallization recipes entirely to a table** ("Crystallization and
cryo-protectant conditions are listed in Table 1"), and `extract_sections.py`
strips table content out of `paragraph_text`. There is no usable text for
these 10 entries; a blind extractor working from prose alone cannot recover
recipes that were never restated in prose. This matches what hand-curation
already found for 7BMT specifically. Fixing this needs table extraction, not
a better prompt — out of scope for the current pipeline.

## What else pulled the raw number down (verified case by case, not assumed)

1. **Scorer synonym gaps, not extractor errors.** The first score pass showed
   6YOB-6YOE at 33% recall; inspecting 6YOB directly showed the extractor
   had actually found all 3 components correctly (NaBr matching "sodium
   bromide", "polyethylene glycol (PEG) 400" matching "PEG 400") — the
   comparison script's name-synonym table just didn't cover those spellings.
   Fixed (`NAME_SYNONYMS` + a PEG-name regex normalizer); raw recall moved
   68.5% -> 71.3% from this fix alone. There are likely a few more
   uncaught synonym gaps in the remaining non-perfect entries — the 71.3%/
   82.6% numbers are a lower bound, not a ceiling.

2. **Genuine paper-vs-gold disagreements worth a closer look, not
   extractor mistakes.** Two examples inspected directly:
   - **9RV6/9RVI/9RVO** (33% recall): the paper's own text states "The
     crystallization buffer was 0.1 M sodium acetate, pH 3.0, 28%(w/v)
     sodium chloride, 8%(w/v) PEG 6000 ... All values are given as final
     concentrations after 1:1 mixing" — an explicit, unambiguous statement.
     The extractor reported 28%/8% accordingly. Gold has 11.2%/3.2%
     instead, which isn't a clean halving of 28/8 (that would be 14/4) —
     worth checking whether gold's source text differs from what
     `paragraph_text` captured for this entry, or whether this is a stale
     curation value.
   - **8QCU** (20% recall): a multi-step serial-dilution paper (metal
     compound + imidazole + protein + buffer mixed in three sequential 1:1
     steps). The extractor's imidazole (22.05 mM) and Re-complex (7.5 mM)
     values matched gold exactly — the dilution math was done correctly.
     Where it diverged was NaCl/acetate: the extractor reported the final
     drop-mixed values (0.25 M / 12.5 mM) while gold has the undiluted
     "buffer solution" stock values (1.0 M / 50 mM) — a real judgment call
     about whether the 38-week soak re-equilibrates the drop toward the
     undiluted reservoir, which the extractor's own note flagged as
     genuinely unresolved rather than picking silently.

3. **8WZF/8WZG/8WZR/8WZT/8WZV pH: consistent 3.0 vs gold's 5.0.** All five
   entries from this Mn-carbonyl paper show the same pattern (already
   flagged in the pilot for 8WZR): the extractor reports the growth-stage
   pH stated in the paper's main recipe sentence; gold curates the
   post-soak pH from a later paragraph describing a multi-day buffer
   exchange before the measurement. Systematic and paper-specific, not
   random noise.

## Interpretation

Of the two large recall-limiting causes found, one (10 table-only entries)
is a genuine pipeline gap with no text-based fix, and the other (scorer
synonym coverage) inflated the apparent failure rate and has already been
partly corrected. The remaining real misses cluster in a small number of
papers with multi-step serial dilutions or ambiguous re-equilibration
questions — exactly the class of problem CLAUDE.md's rule 5 (last-solution-
wins) already anticipates as needing case-by-case judgment, not a fixed
rule.

## Next

Before writing `src/extract_auto.py` for the 1320-entry run: decide whether
to (a) add table-content extraction to `extract_sections.py` to recover the
~10-entry class of table-only papers, (b) accept that gap and flag those
entries in the final dataset instead, and (c) spend one more pass tightening
the comparison script's synonym table so the accuracy number quoted for the
1320-entry run isn't understating true performance the way the first score
pass here did.
