# Gold set review checklist — 23 randomly-sampled entries, first-pass curation by Claude

Update 2026-07-20: `extract_sections.py` had a real bug (a Results/Discussion
subsection titled around "crystalli[sz]" could win over the real Methods
section elsewhere in the same paper) — confirmed in 4PHI and 7BEB, now fixed.
Both entries re-curated from the correct text; 7BEB moved out of the 🔴 tier
below. 36 sister entries also added since this checklist was written (3WU8's
Pt soak-time series, 4H94's radiation-damage dose series, 5APD's THz on/off
+ 12-crystal reference series, 5KXP's 100K single-crystal + 278K 6-crystal
dose series) — not itemized here, see `sister_group` in `gold.db`.

Update 2026-07-21: `status=done` means user-reviewed (with or without
Claude's help), not just first-pass-curated — corrected 17 entries that
had been marked done by Claude's own first pass back to `in_progress`.
Only 3WU8, 4H94, 4PHI, 5APD, 5KXP, 6Q88 (and their sister families) are
actually done so far. Checked against
`gold.db`'s remaining open (unresolved) flags: `3WU8` and `5KXP` (both 🟡
below) have no open flags left — resolved through the sister-entry deep
dives, no further action needed. `5APD`'s `multi_structure` flag is also
now confirmed resolved: 5APC/5APD/5APE/5APF all have identical curated
buffer/precipitant/pH, matching the sister-group structure — the paper's
crystallization text genuinely applies uniformly across the family.
`9RVO` is the opposite finding — **moved from 🟢 to 🔴**: its paper
explicitly says HEWL crystals of different sizes were obtained by
*varying* the buffer/precipitant concentrations across the 3 PDB entries
it covers (Table 1), so the "28%(w/v) NaCl / 8%(w/v) PEG 6000" curated
here is only the one worked example given in prose, not confirmed as
9RVO's specific row — same shape of problem as 7BMQ/7BMS's table. Identity
(InChIKey) flags are deprioritized for now — heavy-atom presence only
needs the element, which is legible straight off most `name_raw` strings
(Pt, Te/W, Ti, Re, V, Rh complexes) without a resolved InChIKey.

Working doc, not meant to be committed. Delete once you're through it.
Run `uv run src/curate.py --entry XXXX` to jump straight to one entry.

Legend: 🔴 proper look (real ambiguity, disagreement, or gap) · 🟡 quick look
(confirm one specific judgment call) · 🟢 quick look (clean, low-risk)

## 🔴 Proper look — 10 entries

| Entry | DOI | Why it needs your eyes |
|---|---|---|
| **6QEA** | 10.3390/ijms20030520 | Headline finding: paper says 0.01 M sodium acetate, `pdbx_details` says 0.1 M — a real 10x disagreement, not a citation issue. Worth confirming I read the extracted text right (it's a genuinely important result if it holds up). |
| **6SIL** | 10.1107/s2053273319011446 | Paper's HEWL text is only "grown according to the method described previously (Lundholm et al., 2015)" — no numbers restated for HEWL anywhere in the extracted text. I left it fully blank per rule 2 (never inherit across a citation). Worth checking the actual PDF in case a table or caption elsewhere restates the numbers that the XML extraction missed. |
| ~~**7BEB**~~ | 10.3390/ijms22031496 | **Resolved.** Was a real `extract_sections.py` bug (fixed — see below); re-extraction now finds the correct Methods text automatically, matches `pdbx_details` closely. One residual ambiguity worth a glance: paper describes 2 routes to the Rh adduct (co-crystallization vs. soaking) sharing the same buffer, can't tell which applies to this entry specifically. |
| **7BMQ** | 10.1038/s41598-021-95186-1 | Paper has a 5-dataset CsCl-supplementation comparison table that got flattened by XML extraction into disconnected numbers with no row/column structure. I curated only the constant buffer (50 mM NaAc pH 4.5) and left the salt (NaCl vs CsCl, and concentration) blank rather than guess which row is this entry's. Needs the real table. |
| **7BMS** | 10.1038/s41598-021-95186-1 | Same paper/same table problem as 7BMQ — different dataset within the same table. |
| **7A70** | 10.3390/biom11010043 | Paper describes two different Ti-soak concentration schemes (20–100 mM combined precursors, or 1.7 M TiBALDH alone) without saying which one produced this specific deposited structure. Left blank. |
| **8QCU** | 10.1107/s2052252524002598 | Rhenium-complex and imidazole concentrations given as mass/mmol/equivalents (synthesis-style), not molarity. I stored the verbatim text but no numeric concentration — check if a molar value is given elsewhere (SI, table). |
| **9RBT** | 10.1039/d5qi01384d | Paper describes two prep protocols ("structure A" and "structure B") at different temperatures/soak times. I matched this entry to the 20°C/7-day protocol using its own `pdb_growth_temp` (293 K) rather than explicit paper text — reasonable inference, but worth confirming the paper's own "structure B" label agrees. |
| **6W7P** | 10.1038/s41526-020-0102-3 | Precipitant (NaCl, PEG 6000) concentrations are never stated anywhere in the extracted text — only that stock solutions were made. Matches `pdbx_details` being equally vague, so likely genuinely underspecified rather than an extraction miss, but worth a check for hidden numbers (SI, figure caption). |
| **9RVO** | 10.1107/s2052252523007595 | **Moved from 🟢, 2026-07-21.** Paper covers 3 PDB entries and states crystal size was varied by varying buffer/precipitant concentration (Table 1) — the "28%(w/v) NaCl, 8%(w/v) PEG 6000" curated here is the prose worked-example, not confirmed as 9RVO's own Table 1 row. Same shape of problem as 7BMQ/7BMS. It's also one of the true XFEL entries flagged as a potential damage-free Bnet control (see CLAUDE.md Why section) — worth getting right. |

## 🟡 Quick look — confirm one judgment call — 3 entries

| Entry | DOI | What to confirm |
|---|---|---|
| ~~**6Q88**~~ | — | **Confirmed 2026-07-21** (pH 4.0 dual-buffer reading is right). Also: turned out to be a serial-synchrotron (SSX) multi-crystal merge PDB's `crystals_number=1` doesn't catch — see new note in `gold.db` and CLAUDE.md's Bnet-scope section. |
| **7BHM** | 10.1038/s41467-021-24757-7 | Same dual-buffer pattern: protein stock 20 mM NaAc pH 4.6, crystallization buffer 1 M citric acid pH 3.0. Curated `ph_curated=3.0`. Confirm. |
| **7CDR** | 10.1107/s2059798321001686 | Same pattern again: protein stock 10 mM NaAc pH 4.6, growth/harvesting in sodium malonate pH 3.1. Curated `ph_curated=3.1`. Confirm. |
| ~~**3WU8**~~ / ~~**5KXP**~~ | — | **Resolved**, see 2026-07-21 update above — dropped from this list. |

## 🟢 Quick look — clean, low-risk — 8 entries

Single, unambiguous stated protocol, matching or consistent with `pdbx_details`. Mainly worth skimming for anything I might have mis-transcribed.

| Entry | DOI |
|---|---|
| **4H94** | 10.1107/s0907444913022117 |
| **4PHI** | 10.1002/cbic.201402597 |
| **5APD** | 10.1063/1.4931825 |
| **6WEB** | 10.1038/s41467-022-32434-6 |
| **6YOC** | 10.1107/s2052252520013238 |
| **6YOE** | 10.1107/s2052252520013238 |
| **8WZV** | 10.1038/s41467-024-49814-9 |
| **9ORW** | 10.1073/pnas.2503780122 |

## Everything, regardless of tier

Identity (InChIKey) resolution: ran a batch PubChem pass 2026-07-21 over
the 20 components still missing one. None resolved by name search, but 8
turned out to be PEG entries that were never supposed to get an InChIKey
in the first place — `polymer_mw` is their identity field (rule 7);
fixed curate.py to stop flagging those and cleared the stale flags. The
remaining 9 (exotic metal complexes PubChem's name search can't find,
plus a couple of vague/combined names) stay unresolved — deprioritized,
not blocking anything right now.
