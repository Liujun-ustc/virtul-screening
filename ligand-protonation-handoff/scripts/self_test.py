"""Run a regression test without touching user project data."""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

from protonation_handoff import load_config, run_pipeline, stereo_inheritance_qc


def run_case(root: Path, policy: str, multifragment_policy: str = "exclude") -> Path:
    tag = f"{policy}_{multifragment_policy}"
    input_path = root / f"input_{tag}.csv"
    output_path = root / f"output_{tag}"
    rows = [
        {"ID": "amine", "source_library": "test", "rdkit_status": "parsed", "isomeric_smiles": "CCN", "InChIKey": "TEST-AMINE"},
        {"ID": "acid", "source_library": "test", "rdkit_status": "parsed", "isomeric_smiles": "CC(=O)O", "InChIKey": "TEST-ACID"},
        {"ID": "tertiary_amide", "source_library": "test", "rdkit_status": "parsed", "isomeric_smiles": "CC(=O)N1CCCCC1", "InChIKey": "TEST-AMIDE"},
        {"ID": "stereo_specified", "source_library": "test", "rdkit_status": "parsed", "isomeric_smiles": "F[C@H](Cl)Br", "InChIKey": "TEST-STEREO-SPECIFIED"},
        {"ID": "stereo_unspecified", "source_library": "test", "rdkit_status": "parsed", "isomeric_smiles": "FC(Cl)Br", "InChIKey": "TEST-STEREO-UNSPECIFIED"},
        {"ID": "ez_specified", "source_library": "test", "rdkit_status": "parsed", "isomeric_smiles": "F/C=C/Cl", "InChIKey": "TEST-EZ-SPECIFIED"},
        {"ID": "salt", "source_library": "test", "rdkit_status": "parsed", "isomeric_smiles": "CCN.Cl", "InChIKey": "TEST-SALT"},
        {"ID": "invalid_status", "source_library": "test", "rdkit_status": "failed", "isomeric_smiles": "CCO", "InChIKey": "TEST-INVALID"},
    ]
    pd.DataFrame(rows).to_csv(input_path, index=False)
    config_path = root / f"config_{tag}.json"
    config_path.write_text(
        json.dumps(
            {
                "input": str(input_path),
                "output_dir": str(output_path),
                "ph_min": 6.4,
                "ph_max": 8.4,
                "precision": 1.0,
                "max_variants": 16,
                "protomer_policy": policy,
                "multifragment_policy": multifragment_policy,
                "exclude_metals": True,
                "exclude_inorganic": True,
                "exclude_radicals": True,
                "blocking_structure_flags": [],
                "columns": {
                    "id": "ID",
                    "smiles": "isomeric_smiles",
                    "inchikey": "InChIKey",
                    "rdkit_status": "rdkit_status",
                },
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    config = load_config(config_path)
    assert config["valid_rdkit_statuses"] == ["parsed"]
    run_pipeline(config)
    return output_path


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="ligand-protonation-handoff-") as tmp:
        root = Path(tmp)
        single = run_case(root, "single_parent_preferred")
        all_states = run_case(root, "all")
        entity_review = run_case(root, "single_parent_preferred", "allow_review")

        excluded = pd.read_csv(single / "protonation_excluded.csv")
        assert set(excluded["ID"]) == {"salt", "invalid_status"}

        selected_single = pd.read_csv(single / "protonated_states_selected.csv")
        assert selected_single["parent_record_id"].is_unique
        amine = selected_single[selected_single["ID"] == "amine"].iloc[0]
        assert bool(amine["protonation_uncertain"])
        assert int(amine["candidate_count_unique"]) > 1

        all_candidates = pd.read_csv(all_states / "protonated_states_all.csv")
        selected_all = pd.read_csv(all_states / "protonated_states_selected.csv")
        assert len(all_candidates) == len(selected_all)
        assert len(selected_all[selected_all["ID"] == "amine"]) > 1

        explicit_qc = pd.read_csv(single / "protonated_explicit_h_qc.csv")
        assert explicit_qc["explicit_h_roundtrip_preserved"].all()
        assert (explicit_qc["explicit_hydrogen_count"] > 0).all()
        amide = explicit_qc[explicit_qc["ID"] == "tertiary_amide"].iloc[0]
        assert bool(amide["dimorphite_known_issue_tertiary_amide"])
        specified = explicit_qc[explicit_qc["ID"] == "stereo_specified"].iloc[0]
        assert "@" in specified["selected_protonated_isomeric_smiles"]
        assert specified["stereo_inheritance_status"] == "preserved"
        assert bool(specified["explicit_h_stereo_preserved"])
        assert int(specified["unspecified_stereo_count"]) == 0
        ez_specified = explicit_qc[explicit_qc["ID"] == "ez_specified"].iloc[0]
        assert ez_specified["stereo_inheritance_status"] == "preserved"
        assert int(ez_specified["parent_defined_double_bond_stereo_count"]) == 1
        assert int(ez_specified["state_defined_double_bond_stereo_count"]) == 1
        unspecified = explicit_qc[explicit_qc["ID"] == "stereo_unspecified"].iloc[0]
        assert int(unspecified["unspecified_stereo_count"]) > 0
        assert "unspecified_stereochemistry" in unspecified["3d_qc_reason"]
        assert (single / "eligible_for_3d_explicit_h_2d.sdf").is_file()

        review_table = pd.read_csv(entity_review / "chemical_entity_review.csv")
        assert "salt" in set(review_table["ID"])
        review_eligible = pd.read_csv(entity_review / "eligible_for_3d.csv")
        assert "salt" not in set(review_eligible["ID"])

        deliberate_loss = stereo_inheritance_qc(
            Chem.MolFromSmiles("F[C@H](Cl)Br"), Chem.MolFromSmiles("FC(Cl)Br")
        )
        assert deliberate_loss["stereo_inheritance_status"].startswith("failed_")
        normal_n_oxide_protonation = stereo_inheritance_qc(
            Chem.MolFromSmiles("C[N+]1([O-])CCC[C@H]1c1cccnc1"),
            Chem.MolFromSmiles("C[N+]1(O)CCC[C@H]1c1cccnc1"),
        )
        assert normal_n_oxide_protonation["stereo_inheritance_status"] == (
            "preserved_representation_changed"
        )
        assert (single / "stereo_inheritance_review.csv").is_file()

        # Forward-test both documented 3D handoff paths in memory. This does not
        # save 3D products; it proves that explicit H atoms survive reading and
        # that ETKDGv3 can consume the emitted structures.
        sdf_mols = [
            mol
            for mol in Chem.SDMolSupplier(
                str(single / "eligible_for_3d_explicit_h_2d.sdf"), removeHs=False
            )
            if mol is not None
        ]
        assert len(sdf_mols) == len(explicit_qc)
        for index, mol in enumerate(sdf_mols):
            assert any(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms())
            mol.RemoveAllConformers()
            params = AllChem.ETKDGv3()
            params.randomSeed = 20260716 + index
            assert AllChem.EmbedMolecule(mol, params) >= 0

        parser = Chem.SmilesParserParams()
        parser.removeHs = False
        csv_mol = Chem.MolFromSmiles(
            explicit_qc.iloc[0]["fully_explicit_protonated_isomeric_smiles"], parser
        )
        assert csv_mol is not None
        assert any(atom.GetAtomicNum() == 1 for atom in csv_mol.GetAtoms())
        params = AllChem.ETKDGv3()
        params.randomSeed = 20260716
        assert AllChem.EmbedMolecule(csv_mol, params) >= 0
        print("Self-test PASS")


if __name__ == "__main__":
    main()
