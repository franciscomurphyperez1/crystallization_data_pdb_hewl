#!/usr/bin/env python3
"""
fetch_entries.py -- stage 0a: pull HEWL entry metadata from the RCSB PDB.

Searches for X-ray entries whose polymer entity maps to a given UniProt
accession (default P00698, hen egg-white lysozyme), then fetches a fixed
field list via the Data API and writes one JSON dump.

Output shape matches what rmsd.qmd produced, so downstream scripts read it
unchanged:

    [{"identifier": "1LYZ", "type": "entry", "data": {...}}, ...]

Usage:
    python fetch_entries.py                       # writes data/raw/hewl_entries.json
    python fetch_entries.py --limit 25            # quick smoke test
    python fetch_entries.py --accession P61626    # human lysozyme instead

Requires: rcsb-api
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from rcsbapi.data import DataQuery
from rcsbapi.search import AttributeQuery, NestedAttributeQuery
from rcsbapi.search import search_attributes as attrs

# ---------------------------------------------------------------------------
# Field list.
#
# Grouped by purpose so it is obvious what to delete when something is not
# needed. If the Data API rejects a path it names the offending field in the
# error -- delete that line and re-run. Paths are checked against the schema
# at https://data.rcsb.org/data-api-schema.html
# ---------------------------------------------------------------------------

# --- identity, provenance, dates ------------------------------------------
IDENTITY = [
    "struct.title",
    "rcsb_accession_info.deposit_date",
    "rcsb_accession_info.initial_release_date",
    "rcsb_accession_info.revision_date",
    "rcsb_primary_citation.pdbx_database_id_DOI",
    "rcsb_primary_citation.pdbx_database_id_PubMed",   # EPMC keys on this
    "rcsb_primary_citation.title",
    "rcsb_primary_citation.journal_abbrev",
    "rcsb_primary_citation.year",
]

# --- how the crystal was grown (the whole point of the project) -----------
CRYSTAL_GROWTH = [
    "exptl.method",
    "exptl.crystals_number",
    "exptl_crystal.id",                      # length of list => n crystals
    "exptl_crystal.density_Matthews",        # curator's Vm, if deposited
    "exptl_crystal.density_percent_sol",
    "exptl_crystal_grow.method",             # vapour diffusion / batch / ...
    "exptl_crystal_grow.pH",
    "exptl_crystal_grow.pdbx_pH_range",
    "exptl_crystal_grow.temp",               # GROWTH temperature (not collection)
    "exptl_crystal_grow.pdbx_details",       # the free text the extractor reads
]

# --- how it was measured --------------------------------------------------
DATA_COLLECTION = [
    "diffrn.ambient_temp",                   # COLLECTION temperature
    "diffrn_detector.pdbx_collection_date",
    "diffrn_detector.detector",
    "diffrn_source.source",                  # SYNCHROTRON / ROTATING ANODE / ...
    "diffrn_source.type",
    "diffrn_source.pdbx_synchrotron_site",
    "diffrn_source.pdbx_synchrotron_beamline",
    "diffrn_source.pdbx_wavelength_list",
]

# --- crystal form: space group + cell. Together these define the packing. --
CRYSTAL_FORM = [
    "symmetry.space_group_name_H_M",
    "symmetry.Int_Tables_number",
    "cell.length_a",
    "cell.length_b",
    "cell.length_c",
    "cell.angle_alpha",
    "cell.angle_beta",
    "cell.angle_gamma",
    "cell.Z_PDB",                            # molecules per unit cell
]

# --- quality --------------------------------------------------------------
QUALITY = [
    "refine.ls_R_factor_R_free",
    "refine.ls_R_factor_R_work",
    "refine.ls_d_res_high",
    "rcsb_entry_info.resolution_combined",
    "rcsb_entry_info.diffrn_resolution_high.value",
]

# --- composition: what is in the model ------------------------------------
COMPOSITION = [
    "rcsb_entry_info.molecular_weight",
    "rcsb_entry_info.deposited_atom_count",
    "rcsb_entry_info.deposited_model_count",
    "rcsb_entry_info.deposited_solvent_atom_count",
    "rcsb_entry_info.deposited_polymer_entity_instance_count",
    "rcsb_entry_info.deposited_nonpolymer_entity_instance_count",
    "rcsb_entry_info.deposited_polymer_monomer_count",
    "rcsb_entry_info.disulfide_bond_count",
    "rcsb_entry_info.entity_count",
    "rcsb_entry_info.nonpolymer_entity_count",
    "rcsb_entry_info.polymer_entity_count_protein",
    "rcsb_entry_info.polymer_entity_count_DNA",
    "rcsb_entry_info.polymer_entity_count_RNA",
    "rcsb_entry_info.polymer_entity_count_nucleic_acid_hybrid",
    "rcsb_entry_info.polymer_composition",
    "rcsb_entry_info.selected_polymer_entity_types",
    "rcsb_entry_info.nonpolymer_bound_components",   # ligand comp_ids, summary
]

# --- polymer entities: sequences, chains, UniProt mapping -----------------
POLYMER = [
    "polymer_entities.entity_poly.pdbx_seq_one_letter_code_can",
    "polymer_entities.entity_poly.rcsb_entity_polymer_type",
    "polymer_entities.entity_poly.rcsb_sample_sequence_length",
    "polymer_entities.entity_poly.type",
    "polymer_entities.rcsb_polymer_entity.pdbx_description",
    "polymer_entities.rcsb_polymer_entity.pdbx_number_of_molecules",
    "polymer_entities.rcsb_polymer_entity.formula_weight",
    "polymer_entities.rcsb_polymer_entity_container_identifiers.entity_id",
    "polymer_entities.rcsb_polymer_entity_container_identifiers.entry_id",
    "polymer_entities.rcsb_polymer_entity_align.reference_database_accession",
    "polymer_entities.rcsb_polymer_entity_align.reference_database_name",
    "polymer_entities.rcsb_entity_source_organism.scientific_name",
    "polymer_entities.polymer_entity_instances"
    ".rcsb_polymer_entity_instance_container_identifiers.asym_id",
    "polymer_entities.polymer_entity_instances"
    ".rcsb_polymer_entity_instance_container_identifiers.auth_asym_id",
]

# --- nonpolymer entities: every ligand, with canonical chemical identity ---
# InChIKey is the join key to whatever the paper text resolves to.
NONPOLYMER = [
    "nonpolymer_entities.nonpolymer_comp.chem_comp.id",
    "nonpolymer_entities.nonpolymer_comp.chem_comp.name",
    "nonpolymer_entities.nonpolymer_comp.chem_comp.formula",
    "nonpolymer_entities.nonpolymer_comp.chem_comp.formula_weight",
    "nonpolymer_entities.nonpolymer_comp.chem_comp.type",
    "nonpolymer_entities.nonpolymer_comp.rcsb_chem_comp_descriptor.InChI",
    "nonpolymer_entities.nonpolymer_comp.rcsb_chem_comp_descriptor.InChIKey",
    "nonpolymer_entities.nonpolymer_comp.rcsb_chem_comp_descriptor.SMILES",
    "nonpolymer_entities.rcsb_nonpolymer_entity.pdbx_description",
    "nonpolymer_entities.rcsb_nonpolymer_entity.pdbx_number_of_molecules",
    "nonpolymer_entities.rcsb_nonpolymer_entity.formula_weight",
    "nonpolymer_entities.rcsb_nonpolymer_entity_container_identifiers.entity_id",
    "nonpolymer_entities.rcsb_nonpolymer_entity_container_identifiers.auth_asym_ids",
]

# --- assemblies: biological unit, for the chain-count labelling -----------
ASSEMBLY = [
    "assemblies.rcsb_assembly_container_identifiers.assembly_id",
    "assemblies.rcsb_assembly_info.polymer_entity_instance_count",
    "assemblies.rcsb_assembly_info.polymer_monomer_count",
]

RETURN_FIELDS = (
    IDENTITY
    + CRYSTAL_GROWTH
    + DATA_COLLECTION
    + CRYSTAL_FORM
    + QUALITY
    + COMPOSITION
    + POLYMER
    + NONPOLYMER
    + ASSEMBLY
)


# ---------------------------------------------------------------------------
# search
# ---------------------------------------------------------------------------

def search_ids(accession: str, xray_only: bool = True) -> list[str]:
    """Entry IDs whose polymer entity references `accession` in UniProt."""
    q = NestedAttributeQuery(
        AttributeQuery(
            "rcsb_polymer_entity_container_identifiers"
            ".reference_sequence_identifiers.database_accession",
            "exact_match",
            accession,
        ),
        AttributeQuery(
            "rcsb_polymer_entity_container_identifiers"
            ".reference_sequence_identifiers.database_name",
            "exact_match",
            "UniProt",
        ),
    )
    if xray_only:
        q = q & (attrs.exptl.method == "X-RAY DIFFRACTION")
    return list(q())


# ---------------------------------------------------------------------------
# fetch
# ---------------------------------------------------------------------------

def fetch(ids: list[str], batch_size: int = 200) -> list[dict]:
    """Fetch RETURN_FIELDS for `ids`, in batches to keep requests sane."""
    out: list[dict] = []
    for i in range(0, len(ids), batch_size):
        chunk = ids[i : i + batch_size]
        print(f"  fetching {i + 1}-{i + len(chunk)} of {len(ids)}...", flush=True)
        resp = DataQuery(
            input_type="entries",
            input_ids=chunk,
            return_data_list=RETURN_FIELDS,
        ).exec()
        out.extend(resp["data"]["entries"])
    return out


# ---------------------------------------------------------------------------
# quick sanity report
# ---------------------------------------------------------------------------

def report(records: list[dict]) -> None:
    n = len(records)
    if not n:
        print("no records fetched")
        return

    def has(rec, *path):
        node = rec
        for key in path:
            if isinstance(node, list):
                node = node[0] if node else None
            if node is None or not isinstance(node, dict):
                return False
            node = node.get(key)
        if isinstance(node, list):
            return len(node) > 0
        return node is not None

    checks = {
        "crystallization details": ("exptl_crystal_grow", "pdbx_details"),
        "crystallization pH": ("exptl_crystal_grow", "pH"),
        "growth temperature": ("exptl_crystal_grow", "temp"),
        "collection temperature": ("diffrn", "ambient_temp"),
        "space group": ("symmetry", "space_group_name_H_M"),
        "unit cell a": ("cell", "length_a"),
        "unit cell angles": ("cell", "angle_beta"),
        "Z (mols/cell)": ("cell", "Z_PDB"),
        "Matthews coeff": ("exptl_crystal", "density_Matthews"),
        "solvent content": ("exptl_crystal", "density_percent_sol"),
        "unit cell a": ("cell", "length_a"),
        "DOI": ("rcsb_primary_citation", "pdbx_database_id_DOI"),
        "PubMed ID": ("rcsb_primary_citation", "pdbx_database_id_PubMed"),
        "R-free": ("refine", "ls_R_factor_R_free"),
    }

    print(f"\n{'=' * 54}\nfetched {n} entries\n{'-' * 54}")
    for label, path in checks.items():
        k = sum(1 for r in records if has(r, *path))
        print(f"  {label:<26} {k:5d}  ({100 * k / n:5.1f}%)")

    n_lig = sum(1 for r in records if (r.get("nonpolymer_entities") or []))
    print(f"  {'has >=1 ligand':<26} {n_lig:5d}  ({100 * n_lig / n:5.1f}%)")
    print("=" * 54)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--accession", default="P00698",
                    help="UniProt accession (default P00698 = HEWL)")
    ap.add_argument("--out", type=Path,
                    default=Path("data/raw/hewl_entries.json"))
    ap.add_argument("--limit", type=int, default=0,
                    help="only fetch the first N ids (smoke test)")
    ap.add_argument("--ids-only", action="store_true",
                    help="print the id list and exit without fetching")
    args = ap.parse_args()

    print(f"searching for X-ray entries with UniProt {args.accession} ...")
    ids = search_ids(args.accession)
    print(f"  {len(ids)} entries found")

    if args.ids_only:
        print("\n".join(ids))
        return

    if args.limit:
        ids = ids[: args.limit]
        print(f"  limited to {len(ids)}")

    records = fetch(ids)

    payload = [
        {"identifier": rec["rcsb_id"], "type": "entry", "data": rec}
        for rec in records
    ]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2))
    print(f"\nwrote {args.out}  ({args.out.stat().st_size / 1e6:.1f} MB)")

    report(records)


if __name__ == "__main__":
    main()
