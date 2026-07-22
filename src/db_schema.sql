-- gold.db schema -- curated HEWL crystallization-conditions gold set.
--
-- Applied fresh by sample_gold.py (CREATE TABLE IF NOT EXISTS, so --append
-- runs are safe against an existing db) and asserted by curate.py.
--
-- One entry has many components (buffer/precipitant/ligand/additive/
-- cryoprotectant/scavenger) -- that one-to-many relationship is the whole
-- reason this is SQLite and not three CSVs.

PRAGMA foreign_keys = ON;

-- One row per unique paper (dedup key: normalized DOI). A paper with several
-- deposited structures owns several `entries` rows.
CREATE TABLE IF NOT EXISTS papers (
  paper_id             INTEGER PRIMARY KEY AUTOINCREMENT,
  doi                  TEXT UNIQUE,
  pmcid                TEXT,
  pmid                 TEXT,
  year                 INTEGER,
  n_entries_in_corpus  INTEGER,        -- how many PDB entries this paper covers overall
  section_status       TEXT,           -- cryst_sec | methods_filtered
  section_title        TEXT,
  paragraph_text       TEXT,           -- sections/{pmcid}.txt, header lines stripped
  defers_flag          INTEGER NOT NULL DEFAULT 0   -- "as described previously" hit
);

-- One row per sampled PDB entry. Read-only PDB-side fields plus curated
-- entry-level fields (pH; the rest of the curated data lives in `components`).
CREATE TABLE IF NOT EXISTS entries (
  entry_id        TEXT PRIMARY KEY,
  -- read-only, from hewl_entries.json
  title           TEXT,
  doi             TEXT,
  pmid            TEXT,
  year            INTEGER,
  pdb_ph          REAL,
  pdb_ph_range    TEXT,
  pdb_details     TEXT,                -- pdbx_details, verbatim
  pdb_growth_temp REAL,                -- exptl_crystal_grow.temp -- GROWTH temp
  diffrn_temp     REAL,                -- diffrn.ambient_temp -- COLLECTION temp;
                                        -- RABDAM/Bnet is only validated for 80-120 K
                                        -- (RADDOSE-3D docs + Shelley & Garman 2022) --
                                        -- this is the field that check is against,
                                        -- not pdb_growth_temp.
  crystals_number INTEGER,             -- exptl.crystals_number -- >1 or a serial/SFX
                                        -- method means this deposited model averages
                                        -- over multiple crystals; not an official
                                        -- RABDAM exclusion criterion, but a caution
                                        -- (see CLAUDE.md)
  pdb_source      TEXT,                -- diffrn_source.source, display-only:
                                        -- the real synchrotron/anode label for
                                        -- the full 1320-entry Bnet plot comes
                                        -- from hewl_entries.json, not this db.
  space_group     TEXT,
  resolution      REAL,
  -- read-only, from recon_availability.csv / sections_manifest.csv / entry_anchors.csv
  paper_id        INTEGER REFERENCES papers(paper_id),
  anchor_text     TEXT,                -- per-entry anchor sentences, for multi-structure papers
  -- curated
  ph_curated      REAL,
  ph_is_pd        INTEGER NOT NULL DEFAULT 0,   -- heavy water: pD, not pH
  status          TEXT NOT NULL DEFAULT 'not_started'
                  CHECK (status IN ('not_started','in_progress','done')),
  -- provenance
  sampled_at      TEXT NOT NULL,
  sample_seed     INTEGER NOT NULL,
  sample_set      TEXT NOT NULL DEFAULT 'random_v1',
                  -- 'random_v1' = drawn by sample_gold.py's random sample (the
                  -- extractor-scoring set -- keep this one statistically clean).
                  -- 'sister_of_random' = added by hand because it's the same
                  -- crystal/experiment as an entry that WAS randomly drawn
                  -- (e.g. a soak time-series) -- free, high-confidence coverage,
                  -- but NOT part of the random draw. Don't mix the two when
                  -- scoring the automatic extractor later.
  sister_group    TEXT,                 -- space-separated entry_ids of the full
                                        -- related-structure family this entry
                                        -- belongs to, when known (e.g. a dose/
                                        -- soak-time series on one crystal)
  family_order    REAL,                 -- this entry's position on its family's
                                        -- natural experimental axis (soak
                                        -- seconds, dose, hit count, whatever
                                        -- the paper's own series is ordered
                                        -- by) -- NOT a display rank, the actual
                                        -- value where known (e.g. 1080 for
                                        -- 3WU8's 1080 s Pt-soak time point) so
                                        -- it stays meaningful outside the
                                        -- queue too. NULL when the family has
                                        -- no single natural order (e.g. a
                                        -- pH-route split like 7BEB) --
                                        -- curate.py's queue falls back to
                                        -- alphabetical entry_id in that case.
  curated_at      TEXT
);

-- THE table. One row per curated chemical component. Replaces gold_components.csv.
CREATE TABLE IF NOT EXISTS components (
  component_id    INTEGER PRIMARY KEY AUTOINCREMENT,
  entry_id        TEXT NOT NULL REFERENCES entries(entry_id) ON DELETE CASCADE,
  role            TEXT NOT NULL CHECK (role IN
                  ('buffer','precipitant','ligand','additive',
                   'cryoprotectant','scavenger','ligand_solvent')),
                  -- 'ligand_solvent': what a ligand/heavy-atom complex was
                  -- dissolved in before being introduced to the drop/soak
                  -- (e.g. DMSO carrying a Pt(II) complex, 6QEA) -- distinct
                  -- from 'additive', which is itself doing something to the
                  -- crystallization chemistry, not just delivering another
                  -- component.
  name_raw        TEXT NOT NULL,       -- exactly as the curator/paper wrote it
  inchikey        TEXT,                -- resolved via PubChem, optional
  system          TEXT,                -- buffer family: acetate, citrate, ... (SYSTEM_MAP)
  polymer_mw      TEXT,                -- PEG/Jeffamine nominal MW, no single InChIKey
  conc_low        REAL,
  conc_high       REAL,                -- equal to conc_low for a single value
  conc_unit       TEXT NOT NULL DEFAULT 'mM',
  conc_text       TEXT,                -- verbatim string from the source
  -- No "reservoir": a crystal never physically sits in the reservoir
  -- compartment, so its concentration can't explain anything about the
  -- crystal. Growth-stage components are always 'drop'.
  reported_as     TEXT NOT NULL DEFAULT 'unspecified' CHECK (reported_as IN
                  ('drop','mother_liquor','protein_stock',
                   'harvesting','cryo_soak','ligand_soak','unspecified')),
  source          TEXT NOT NULL DEFAULT 'paper' CHECK (source IN ('paper','pdb','inferred')),
  duplicated_from INTEGER REFERENCES components(component_id),  -- rule 8 lineage
  created_at      TEXT NOT NULL,
  updated_at      TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS idx_components_entry    ON components(entry_id);
CREATE INDEX IF NOT EXISTS idx_components_inchikey ON components(inchikey);
CREATE INDEX IF NOT EXISTS idx_components_system   ON components(system);

-- Specific, generated-at-curation-time flags. Replaces the free-text
-- needs_review blob -- one row per concrete missing/uncertain fact.
CREATE TABLE IF NOT EXISTS flags (
  flag_id         INTEGER PRIMARY KEY AUTOINCREMENT,
  entry_id        TEXT NOT NULL REFERENCES entries(entry_id) ON DELETE CASCADE,
  component_id    INTEGER REFERENCES components(component_id) ON DELETE CASCADE,  -- NULL = entry-level
  field           TEXT NOT NULL,       -- ph | concentration | reported_as | conc_text |
                                        -- identity | multi_structure | defers | note
  flag_text       TEXT NOT NULL,
  origin          TEXT NOT NULL CHECK (origin IN ('auto','curator')),
  resolved        INTEGER NOT NULL DEFAULT 0,
  created_at      TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS idx_flags_entry     ON flags(entry_id);
CREATE INDEX IF NOT EXISTS idx_flags_component ON flags(component_id);

-- Read-only reference: every deposited ligand/ion, from fetch_entries.py's
-- nonpolymer_entities. NOT curated -- per rule 9 ("presence is evidence,
-- absence is not"), a modelled ligand does not by itself become a
-- `components` row; it's shown to the curator for context only.
CREATE TABLE IF NOT EXISTS pdb_ligands (
  entry_id        TEXT NOT NULL REFERENCES entries(entry_id) ON DELETE CASCADE,
  entity_id       TEXT NOT NULL,
  comp_id         TEXT NOT NULL,       -- chem_comp.id, e.g. 'NA', 'SO4'
  name            TEXT,
  formula         TEXT,
  formula_weight  REAL,
  inchikey        TEXT,
  smiles          TEXT,
  n_molecules     INTEGER,
  PRIMARY KEY (entry_id, entity_id)
);

-- Sampling provenance, for reproducibility (seed, fraction/n, source paths).
CREATE TABLE IF NOT EXISTS sample_meta (
  key   TEXT PRIMARY KEY,
  value TEXT
);
