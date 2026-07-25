# Auto-extractor pilot: 10-entry blind LLM evaluation

## Method

10 entries sampled from the 100-entry gold set (`4H94, 4H9F, 7CDQ, 7CDS,
7CDR, 9ORX, 3WUA, 7BMT, 8WZR, 7BEC`), chosen to cover a range of difficulty:
simple single-stage recipes (4H94/4H9F), a multi-stage batch/dilution series
(7CDQ/7CDR/7CDS), a multi-protein paper with decoy sections (9ORX), a
classic batch-method worked example (3WUA), a paper that never actually
describes the entry's own crystallization (7BMT — the recipe lives only in
a table not included in the extracted text), a metal-soak paper with
genuine batch-dilution math (8WZR), and a six-crystal paper requiring
positional inference to map PDB code to crystal number (7BEC).

Each entry's rules (rewritten from CLAUDE.md) + PDB title + paper
`paragraph_text` were passed as a **self-contained prompt** to a **fresh
`general-purpose` subagent with no conversation history and no tool
access** (no file reads, no Bash, no web) — this is the only way to get a
genuinely blind read, since the main session had already hand-curated all
10 of these entries earlier. Output: strict JSON matching the `components`
schema. Scored against `gold.db` with `src/score_auto_extract_pilot.py`
(role + name-synonym + reported_as-agnostic + concentration-within-15%
matching).

## Headline numbers

- **Recall: 33/36 (91.7%)** of gold-curated facts were found by the blind
  extractor.
- **pH: 7/9 correct** (7BMT has no gold pH to check against — paper is
  silent, both gold and auto correctly returned nothing).
- 17 "extra" auto components beyond what gold curated — mostly *not*
  hallucinations (see below), but real values from the paper gold chose not
  to curate at that granularity.

## What actually went wrong (verified case by case)

1. **8WZR — genuine extractor error, not a gold-curation bug.** The paper
   says "20 mg/ml of HEWL ... was added into the equal volume of
   precipitant containing 28% NaCl and 8% PEG6000." The subagent applied
   CLAUDE.md's own batch-mixing rule literally and halved these to 14%/4%
   (1:1 dilution). But `pdbx_details` for 8WZR independently states **"28%
   NaCl, 8% PEG 6000"** — the un-halved value — confirming gold's curation
   is right and the paper is using "precipitant containing X%" to mean the
   *already-final* drop composition, not a pre-mix stock. This is exactly
   the ambiguity CLAUDE.md rule 7 already warns about for 3WU8: batch-method
   text is sometimes pre-mix, sometimes post-mix, and only cross-checking
   `pdbx_details` disambiguates it. A text-only extractor with no PDB access
   cannot resolve this — it needs stage 4's comparison step, which is the
   whole reason that step exists.

2. **7CDS — pH omitted where 7CDQ/7CDR picked one.** All three are sister
   entries from the identical paper text. 7CDQ and 7CDR both correctly
   returned pH 3.1 (the precipitant-solution pH, matching gold and
   `pdbx_details`). 7CDS instead left `ph` out entirely, reasoning the text
   gives two candidate pH values (4.6 protein stock, 3.1 precipitant) and
   declining to pick. Same input, inconsistent behavior across three
   independent subagent runs — a reproducibility gap, not a factual error.

3. **Tolerance in the scorer, not the extractor, blurred 7CDQ/7CDR/7CDS's
   three distinct sodium-malonate stages** (2.0 M drop → 2.32 M
   growth-arrest → 2.4 M harvesting). All three values are real and close
   together, and the ±15% matching tolerance let gold's 2.4 M harvesting
   row match against the auto extractor's 2.0 M drop row instead of its own
   2.4 M row. The extractor actually reported all three stages with correct
   values; the "extras" for these three entries are mostly this
   stage-alignment slop, not fabricated numbers.

4. **7BMT (the deliberate hard case) behaved as hoped.** The paper never
   describes this entry's actual crystallization recipe — only "Table 1,"
   not included in the extracted text. Gold curated zero components. The
   subagent correctly declined to guess a growth/drop recipe, and said so
   explicitly in its `note`. It did report the two protein-stock buffer
   options stated in the text (0.1 M NaOAc / 0.25 M CsCl) as
   `protein_stock`-tagged rows rather than leaving the JSON fully empty —
   arguably more informative than gold's blank, since those two numbers
   *are* genuinely stated by the paper, just not as the drop recipe.

5. **7BEC's crystal-to-PDB-code mapping was inferred, correctly, with the
   uncertainty flagged.** The paper lists six PDB codes in prose order
   without explicit crystal-number labels; the subagent inferred 7BEC =
   Crystal 5 from positional correspondence and said so in its `note` —
   matching gold's own correction note for this exact entry (gold also had
   to fix a mis-grouping here during curation).

## Interpretation

For paragraphs where the paper states the number outright, the extractor is
already reliable (buffer/precipitant/cryoprotectant identity and
concentration: essentially 100% once stage-granularity noise is set aside).
The failure modes that matter are exactly the ones this project's design
anticipated: pre-/post-mix ambiguity in batch methods (needs `pdbx_details`
cross-checking — stage 4's job) and multi-structure papers needing
inference across a whole document, not just the crystallization-titled
subsection.

## Next

Scale the same prompt template to the full 100-entry gold set to get a
stable accuracy read before committing to a design for the 1320-entry run
(`src/extract_auto.py`, still unwritten).
