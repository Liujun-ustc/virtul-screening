#!/usr/bin/env python3
"""在临时目录回归测试通用化合物库脚本；退出时自动清理测试文件。"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem

try:
    from openpyxl import Workbook
except ImportError:  # XLSX 是可选输入能力；自测必须如实报告是否覆盖
    Workbook = None


PIPELINE = Path(__file__).with_name("library_pipeline.py")


def run(config_path: Path, *extra: str) -> dict:
    command = [sys.executable, "-B", str(PIPELINE), "--config", str(config_path), *extra]
    completed = subprocess.run(command, text=True, capture_output=True, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(
            f"pipeline failed with exit code {completed.returncode}\n"
            f"stdout:\n{completed.stdout}\n"
            f"stderr:\n{completed.stderr}"
        )
    return json.loads(completed.stdout)


def assert_csv_rows(path: Path, expected: int) -> None:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        actual = sum(1 for _ in csv.DictReader(handle))
    assert actual == expected, (path, actual, expected)


def main() -> int:
    xlsx_test = "skipped_missing_openpyxl"
    with tempfile.TemporaryDirectory(prefix="chemical_library_skill_test_") as temp:
        root = Path(temp)

        csv_path = root / "mixed.csv"
        with csv_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["library", "compound_id", "smiles", "note"])
            writer.writeheader()
            writer.writerows(
                [
                    {"library": "A", "compound_id": "001", "smiles": "CCO", "note": "kept"},
                    {"library": "A", "compound_id": "002", "smiles": "F[C@H](Cl)Br", "note": "stereo"},
                    {"library": "B", "compound_id": "003", "smiles": "CCO.[Na+]", "note": "multi"},
                    {"library": "B", "compound_id": "004", "smiles": "C1CC", "note": "invalid"},
                    {"library": "B", "compound_id": "005", "smiles": "CCO |vendor_note|", "note": "duplicate"},
                    {"library": "B", "compound_id": "006", "smiles": "", "note": "empty"},
                ]
            )
        csv_config = {
            "schema_version": 1,
            "output_dir": str(root / "csv_run"),
            "multifragment_policy": "exclude",
            "sources": [
                {
                    "path": str(csv_path), "format": "csv",
                    "source_library_column": "library",
                    "id_column": "compound_id", "smiles_column": "smiles",
                    "split_pipe_annotation": True,
                }
            ],
            "filters": {
                "pains": {"enabled": True},
                "lipinski": {
                    "enabled": True, "mw_max": 500, "logp_max": 5,
                    "hbd_max": 5, "hba_max": 10, "max_allowed_violations": 1,
                },
                "veber": {"enabled": True, "tpsa_max": 140, "rotatable_bonds_max": 10},
            },
        }
        csv_config_path = root / "csv_config.json"
        csv_config_path.write_text(json.dumps(csv_config), encoding="utf-8")
        dry = run(csv_config_path, "--dry-run")
        assert dry["input_count"] == 6 and dry["writes_performed"] is False
        assert not (root / "csv_run").exists()
        result = run(csv_config_path)
        assert result["input_count"] == 6
        assert result["parsed_count"] == 4
        assert result["parse_failed_count"] == 1
        assert result["empty_count"] == 1
        assert result["multifragment_count_among_parsed"] == 1
        assert result["property_success_count"] == 3
        assert result["identity_generation_failure_count"] == 0
        assert result["unique_structure_count"] == 2
        assert result["merged_duplicate_record_count"] == 1
        assert_csv_rows(root / "csv_run" / "reports" / "multifragment_records.csv", 1)
        assert_csv_rows(root / "csv_run" / "reports" / "duplicate_structures.csv", 2)
        with (root / "csv_run" / "reports" / "invalid_records.csv").open(
            "r", encoding="utf-8-sig", newline=""
        ) as handle:
            invalid = list(csv.DictReader(handle))
        assert invalid and invalid[0]["rdkit_error_stage"] in {"parse", "parse_or_sanitize"}
        assert invalid[0]["rdkit_exception_message"]
        assert_csv_rows(root / "csv_run" / "reports" / "rdkit_error_summary.csv", 2)
        quality = json.loads((root / "csv_run" / "reports" / "quality_summary.json").read_text(encoding="utf-8"))
        assert quality["rdkit_environment"]["rdkit_version"]
        assert quality["rdkit_environment"]["python_executable"]
        assert quality["chemical_standardization_performed"] is False
        assert quality["source_library_input_counts"] == {"A": 2, "B": 4}
        assert quality["source_library_unique_coverage_counts"] == {"A": 2, "B": 1}
        assert quality["formal_charge_distribution_unique"] == {"0": 2}
        assert (root / "csv_run" / "processed" / "structure_properties.csv").is_file()
        with (root / "csv_run" / "processed" / "unique_structures.csv").open(
            "r", encoding="utf-8-sig", newline=""
        ) as handle:
            unique_rows = list(csv.DictReader(handle))
        assert {row["rdkit_status"] for row in unique_rows} == {"parsed"}
        stereo_row = next(row for row in unique_rows if row["ID"] == "002")
        assert "@" in stereo_row["isomeric_smiles"]
        assert stereo_row["InChIKey"]

        smi_path = root / "two_column.smi"
        smi_path.write_text("CCO CMPD0001\nCCN CMPD0002\n", encoding="utf-8")
        smi_config = {
            "schema_version": 1,
            "output_dir": str(root / "smi_run"),
            "sources": [
                {
                    "path": str(smi_path), "format": "smi", "source_library": "SMI fixture",
                    "has_header": False, "column_count": 2, "smiles_column": 0, "id_column": 1,
                }
            ],
        }
        smi_config_path = root / "smi_config.json"
        smi_config_path.write_text(json.dumps(smi_config), encoding="utf-8")
        smi_result = run(smi_config_path)
        assert smi_result["input_count"] == 2 and smi_result["unique_structure_count"] == 2

        sdf_path = root / "fixture.sdf"
        writer = Chem.SDWriter(str(sdf_path))
        for identifier, smiles in (("SDF-1", "c1ccccc1"), ("SDF-2", "CC(=O)O")):
            molecule = Chem.MolFromSmiles(smiles)
            molecule.SetProp("_Name", identifier)
            writer.write(molecule)
        writer.close()
        sdf_config = {
            "schema_version": 1,
            "output_dir": str(root / "sdf_run"),
            "sources": [
                {"path": str(sdf_path), "format": "sdf", "source_library": "SDF fixture", "id_property": "_Name"}
            ],
        }
        sdf_config_path = root / "sdf_config.json"
        sdf_config_path.write_text(json.dumps(sdf_config), encoding="utf-8")
        sdf_result = run(sdf_config_path)
        assert sdf_result["input_count"] == 2 and sdf_result["unique_structure_count"] == 2

        if Workbook is not None:
            xlsx_path = root / "fixture.xlsx"
            workbook = Workbook()
            worksheet = workbook.active
            worksheet.title = "Compounds"
            worksheet.append(["compound_id", "smiles"])
            worksheet.append(["XLSX-1", "CCO"])
            worksheet.append(["XLSX-2", "CCN"])
            workbook.save(xlsx_path)
            workbook.close()
            xlsx_config = {
                "schema_version": 1,
                "output_dir": str(root / "xlsx_run"),
                "sources": [
                    {
                        "path": str(xlsx_path), "format": "xlsx",
                        "source_library": "XLSX fixture", "sheet": "Compounds",
                        "header_row": 1, "id_column": "compound_id", "smiles_column": "smiles",
                    }
                ],
            }
            xlsx_config_path = root / "xlsx_config.json"
            xlsx_config_path.write_text(json.dumps(xlsx_config), encoding="utf-8")
            xlsx_result = run(xlsx_config_path)
            assert xlsx_result["input_count"] == 2 and xlsx_result["unique_structure_count"] == 2
            xlsx_test = "passed"

    print(
        json.dumps(
            {
                "self_test": "passed",
                "xlsx_test": xlsx_test,
                "temporary_outputs_cleaned": True,
            },
            ensure_ascii=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
