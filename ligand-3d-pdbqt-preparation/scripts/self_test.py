#!/usr/bin/env python3
"""Five-molecule regression test for ligand-3d-pdbqt-preparation."""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import pandas as pd
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ligand_3d_pdbqt import (  # noqa: E402
    LigandPreparationError,
    canonical_without_h,
    embed_3d,
    load_config,
    optimize_geometry,
    run_pipeline,
)


SAMPLES = [
    ("P0000001__protomer_01", "CCCCCCC", "flexible_neutral", "MMFF94s"),
    ("P0000002__protomer_01", "CC[NH3+]", "positive_charge", "MMFF94s"),
    ("P0000003__protomer_01", "F[C@H](Cl)Br", "specified_rs", "MMFF94s"),
    ("P0000004__protomer_01", "F/C=C/Cl", "specified_ez", "MMFF94s"),
    ("P0000005__protomer_01", "c1ccccc1B(O)O", "uff_fallback", "UFF_fallback"),
]


def explicit_h_smiles(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError(smiles)
    mol = Chem.AddHs(mol)
    return Chem.MolToSmiles(
        mol,
        canonical=True,
        isomericSmiles=True,
        allHsExplicit=True,
    )


def run_test() -> dict[str, object]:
    temp_root_path: Path | None = None
    result: dict[str, object]
    with tempfile.TemporaryDirectory(prefix="ligand-3d-pdbqt-preparation-") as temp_root:
        temp_root_path = Path(temp_root)
        rows = []
        for index, (protomer_id, smiles, case, route) in enumerate(SAMPLES, start=1):
            rows.append(
                {
                    "ID": f"TEST{index:03d}",
                    "source_library": "synthetic_self_test",
                    "source_IDs": f"SRC{index:03d}",
                    "parent_record_id": f"P{index:07d}",
                    "protomer_id": protomer_id,
                    "selected_protonated_isomeric_smiles": smiles,
                    "fully_explicit_protonated_isomeric_smiles": explicit_h_smiles(smiles),
                    "embedding_eligible": "True",
                    "3d_eligibility": "standard_3d_ready",
                    "optimization_route": route,
                    "protonation_uncertain": "False",
                    "test_case": case,
                }
            )
        input_path = temp_root_path / "eligible_for_3d.csv"
        pd.DataFrame(rows).to_csv(input_path, index=False, encoding="utf-8")
        config_path = temp_root_path / "run_config.json"
        config_path.write_text(
            json.dumps(
                {
                    "input": "eligible_for_3d.csv",
                    "output_dir": "prepared",
                    "random_seed": 20260717,
                    "progress_interval": 0,
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        config = load_config(config_path)
        summary = run_pipeline(config)
        output = temp_root_path / "prepared"
        assert summary["output"]["successful_ligands"] == 5
        assert summary["output"]["failed_ligands"] == 0
        assert summary["output"]["sdf_records"] == 5
        assert summary["output"]["three_d_qc_passed_ligands"] == 5
        assert summary["output"]["pdbqt_files"] == 5

        success = pd.read_csv(output / "ligand_3d_pdbqt_success.csv")
        manifest = pd.read_csv(output / "pdbqt_manifest.csv")
        assert len(success) == len(manifest) == 5
        assert set(success["preparation_status"]) <= {"success", "success_with_warning"}
        assert set(success["pdbqt_qc_status"]) == {"passed"}
        assert set(success["geometry_qc_status"]) == {"passed"}
        assert set(success["sdf_roundtrip_status"]) == {"passed"}
        assert set(success["conformers_requested"].astype(int)) == {5}
        generated = success["conformers_generated"].astype(int)
        assert generated.between(1, 5).all()
        assert generated.max() > 1
        assert set(success["conformer_selection_policy"]) == {"lowest_energy_among_converged"}
        for _, prepared in success.iterrows():
            final_results = json.loads(prepared["final_forcefield_results_json"])
            converged = [
                item for item in final_results
                if int(item["status"]) == 0 and item["energy"] is not None
            ]
            assert converged
            expected_best = min(converged, key=lambda item: float(item["energy"]))
            assert int(prepared["selected_conformer_id"]) == int(expected_best["conformer_id"])
            assert abs(float(prepared["optimized_energy"]) - float(expected_best["energy"])) < 1e-8
        fallback = success.loc[success["test_case"] == "uff_fallback"].iloc[0]
        assert str(fallback["optimization_route_actual"]).startswith("UFF_fallback")
        assert bool(fallback["optimization_converged"])

        guard_config = dict(config)
        guard_config.update(
            {
                "num_conformers": 5,
                "mmff_max_iterations": 1,
                "uff_fallback_on_mmff_nonconvergence": False,
                "require_forcefield_convergence": True,
            }
        )
        guard_mol = Chem.AddHs(Chem.MolFromSmiles("CCCCCCCCCCCC"))
        embed_3d(guard_mol, "nonconvergence_guard", guard_config)
        try:
            optimize_geometry(guard_mol, "MMFF94s", guard_config)
        except LigandPreparationError as exc:
            assert "no_converged_conformer" in str(exc)
        else:
            raise AssertionError("strict convergence guard did not reject nonconverged conformers")

        supplier = Chem.SDMolSupplier(str(output / "ligands_3d_qc_pass.sdf"), removeHs=False)
        mols = [mol for mol in supplier if mol is not None]
        # Release RDKit's Windows file handle before TemporaryDirectory cleanup.
        del supplier
        assert len(mols) == 5
        expected = {protomer_id: canonical_without_h(Chem.MolFromSmiles(smiles)) for protomer_id, smiles, _, _ in SAMPLES}
        for mol in mols:
            assert mol.GetNumConformers() == 1
            assert mol.GetConformer().Is3D()
            assert sum(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms()) > 0
            assert canonical_without_h(mol) == expected[mol.GetProp("_Name")]

        source_supplier = Chem.SDMolSupplier(str(output / "source_3d_qc.sdf"), removeHs=False)
        source_mols = [mol for mol in source_supplier if mol is not None]
        del source_supplier
        assert len(source_mols) == 5
        for mol in source_mols:
            assert mol.GetNumConformers() == 1
            assert mol.GetConformer().Is3D()
            assert sum(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms()) > 0
            assert canonical_without_h(mol) == expected[mol.GetProp("_Name")]
            assert mol.GetProp("source_3d_qc_status") == "passed"
            assert mol.GetProp("source_3d_qc_stage") == "pre_meeko"
            assert mol.GetProp("geometry_qc_status") == "passed"

        for pdbqt_file in (output / "pdbqt").glob("*.pdbqt"):
            text = pdbqt_file.read_text(encoding="utf-8")
            assert "REMARK SMILES " in text
            assert "REMARK INDEX MAP" in text
            assert "ROOT\n" in text
            assert "ENDROOT" in text
            assert "TORSDOF" in text

        result = {
            "self_test": "passed",
            "samples": 5,
            "successful_ligands": 5,
            "failed_ligands": 0,
            "specified_rs_preserved": True,
            "specified_ez_preserved": True,
            "multiple_conformers_tested": True,
            "lowest_energy_converged_selection_tested": True,
            "strict_nonconvergence_rejection_tested": True,
            "uff_fallback_tested": True,
            "pre_meeko_source_sdf_tested": True,
            "meeko_pdbqt_qc_passed": True,
            "relative_paths_tested": True,
        }
    assert temp_root_path is not None and not temp_root_path.exists()
    result["temporary_outputs_cleaned"] = True
    return result


if __name__ == "__main__":
    print(json.dumps(run_test(), indent=2, ensure_ascii=False))
