#!/usr/bin/env python3
"""Generate QC-checked 3D ligands and Meeko PDBQT files.

The standard input is ligand-protonation-handoff/eligible_for_3d.csv.
Paths in the JSON configuration are resolved relative to the config file.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
from pathlib import Path
from typing import Any

import meeko
import numpy as np
import pandas as pd
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolDescriptors


DEFAULT_CONFIG: dict[str, Any] = {
    "columns": {
        "id": "protomer_id",
        "smiles": "selected_protonated_isomeric_smiles",
        "explicit_h_smiles": "fully_explicit_protonated_isomeric_smiles",
        "embedding_eligible": "embedding_eligible",
        "3d_eligibility": "3d_eligibility",
        "expected_route": "optimization_route",
    },
    "accepted_3d_eligibility": ["standard_3d_ready", "eligible_with_warning"],
    "random_seed": 61453,
    "num_conformers": 5,
    "prune_rms_threshold": 0.5,
    "embed_max_iterations": 1000,
    "use_random_coords_fallback": True,
    "mmff_max_iterations": 500,
    "uff_max_iterations": 1000,
    "uff_fallback_on_mmff_nonconvergence": True,
    "require_forcefield_convergence": True,
    "minimum_atom_separation": 0.35,
    "minimum_coordinate_span": 0.5,
    "charge_sum_tolerance": 0.15,
    "meeko": {
        "charge_model": "gasteiger",
        "rigid_macrocycles": False,
        "add_index_map": True,
    },
    "progress_interval": 100,
}

TRUE_VALUES = {"true", "1", "yes", "y", "t"}
FALSE_VALUES = {"false", "0", "no", "n", "f", ""}


class LigandPreparationError(RuntimeError):
    """Per-record preparation failure with an auditable reason."""


def as_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in TRUE_VALUES:
        return True
    if text in FALSE_VALUES:
        return False
    raise ValueError(f"Cannot interpret boolean value: {value!r}")


def deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in base.items():
        result[key] = dict(value) if isinstance(value, dict) else value
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = deep_merge(result[key], value)
        else:
            result[key] = value
    return result


def resolve_from(base: Path, value: str) -> str:
    path = Path(value)
    if not path.is_absolute():
        path = base / path
    return str(path.resolve())


def load_config(path: Path) -> dict[str, Any]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    config = deep_merge(DEFAULT_CONFIG, raw)
    if "input" not in config or "output_dir" not in config:
        raise ValueError("Config requires 'input' and 'output_dir'")
    base = path.resolve().parent
    config["input"] = resolve_from(base, str(config["input"]))
    config["output_dir"] = resolve_from(base, str(config["output_dir"]))
    config["config_path"] = str(path.resolve())
    validate_config(config)
    return config


def validate_config(config: dict[str, Any]) -> None:
    required_column_keys = {
        "id",
        "smiles",
        "explicit_h_smiles",
        "embedding_eligible",
        "3d_eligibility",
        "expected_route",
    }
    missing = sorted(required_column_keys - set(config["columns"]))
    if missing:
        raise ValueError(f"Missing column mappings: {missing}")
    if not config["accepted_3d_eligibility"]:
        raise ValueError("accepted_3d_eligibility must not be empty")
    integer_positive = (
        "num_conformers",
        "embed_max_iterations",
        "mmff_max_iterations",
        "uff_max_iterations",
    )
    for key in integer_positive:
        if int(config[key]) <= 0:
            raise ValueError(f"{key} must be positive")
    seed = int(config["random_seed"])
    if seed < 0 or seed >= 2_147_483_647:
        raise ValueError("random_seed must be between 0 and 2147483646")
    for key in (
        "prune_rms_threshold",
        "minimum_atom_separation",
        "minimum_coordinate_span",
        "charge_sum_tolerance",
    ):
        if float(config[key]) <= 0:
            raise ValueError(f"{key} must be positive")
    if str(config["meeko"]["charge_model"]) not in {"gasteiger", "espaloma", "zero", "read"}:
        raise ValueError("Unsupported Meeko charge_model")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def stable_seed(base_seed: int, record_id: str) -> int:
    token = hashlib.sha256(record_id.encode("utf-8")).digest()
    offset = int.from_bytes(token[:4], "big")
    return int((base_seed + offset) % 2_147_483_646) + 1


def canonical_without_h(mol: Chem.Mol) -> str:
    copy = Chem.Mol(mol)
    copy = Chem.RemoveHs(copy, sanitize=True)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    return Chem.MolToSmiles(copy, canonical=True, isomericSmiles=True)


def explicit_h_count(mol: Chem.Mol) -> int:
    return sum(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms())


def formal_charge(mol: Chem.Mol) -> int:
    return int(sum(atom.GetFormalCharge() for atom in mol.GetAtoms()))


def parse_upstream_molecule(row: dict[str, Any], columns: dict[str, str]) -> tuple[Chem.Mol, dict[str, Any]]:
    smiles = str(row.get(columns["smiles"], "")).strip()
    if not smiles:
        raise LigandPreparationError("missing_selected_protonated_isomeric_smiles")
    parent = Chem.MolFromSmiles(smiles)
    if parent is None:
        raise LigandPreparationError("selected_protonated_smiles_parse_failed")
    Chem.SanitizeMol(parent)
    source_canonical = canonical_without_h(parent)
    source_charge = formal_charge(parent)
    with_h = Chem.AddHs(parent)
    with_h.RemoveAllConformers()
    rebuilt_h_count = explicit_h_count(with_h)

    explicit_text = str(row.get(columns["explicit_h_smiles"], "")).strip()
    upstream_h_count: int | None = None
    if explicit_text:
        params = Chem.SmilesParserParams()
        params.removeHs = False
        upstream = Chem.MolFromSmiles(explicit_text, params)
        if upstream is None:
            raise LigandPreparationError("upstream_explicit_h_smiles_parse_failed")
        Chem.SanitizeMol(upstream)
        upstream_h_count = explicit_h_count(upstream)
        if upstream_h_count != rebuilt_h_count:
            raise LigandPreparationError(
                f"explicit_h_count_mismatch: upstream={upstream_h_count} rebuilt={rebuilt_h_count}"
            )
        if canonical_without_h(upstream) != source_canonical:
            raise LigandPreparationError("upstream_explicit_h_heavy_structure_mismatch")
        if formal_charge(upstream) != source_charge:
            raise LigandPreparationError("upstream_explicit_h_formal_charge_mismatch")

    info = {
        "input_canonical_isomeric_smiles": source_canonical,
        "input_formal_charge": source_charge,
        "input_heavy_atom_count": int(with_h.GetNumHeavyAtoms()),
        "rebuilt_explicit_h_count": rebuilt_h_count,
        "upstream_explicit_h_count": "" if upstream_h_count is None else upstream_h_count,
        "explicit_h_crosscheck_status": "passed" if explicit_text else "not_available",
    }
    return with_h, info


def embed_3d(mol: Chem.Mol, record_id: str, config: dict[str, Any]) -> dict[str, Any]:
    seed = stable_seed(int(config["random_seed"]), record_id)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.maxIterations = int(config["embed_max_iterations"])
    params.enforceChirality = True
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    params.useMacrocycle14config = True
    params.pruneRmsThresh = float(config["prune_rms_threshold"])
    params.useRandomCoords = False
    mol.RemoveAllConformers()
    conformer_ids = list(
        AllChem.EmbedMultipleConfs(
            mol,
            numConfs=int(config["num_conformers"]),
            params=params,
        )
    )
    method = "ETKDGv3"
    warning = ""
    if not conformer_ids and as_bool(config["use_random_coords_fallback"]):
        mol.RemoveAllConformers()
        fallback = AllChem.ETKDGv3()
        fallback.randomSeed = seed
        fallback.maxIterations = int(config["embed_max_iterations"])
        fallback.enforceChirality = True
        fallback.useSmallRingTorsions = True
        fallback.useMacrocycleTorsions = True
        fallback.useMacrocycle14config = True
        fallback.pruneRmsThresh = float(config["prune_rms_threshold"])
        fallback.useRandomCoords = True
        conformer_ids = list(
            AllChem.EmbedMultipleConfs(
                mol,
                numConfs=int(config["num_conformers"]),
                params=fallback,
            )
        )
        method = "ETKDGv3_random_coords_fallback"
        warning = "embedding_random_coords_fallback"
    actual_ids = [int(conf.GetId()) for conf in mol.GetConformers()]
    if not conformer_ids or not actual_ids:
        raise LigandPreparationError("etkdgv3_generated_no_conformers")
    if set(map(int, conformer_ids)) != set(actual_ids):
        raise LigandPreparationError("embedded_conformer_id_mismatch")
    return {
        "embed_status": "success",
        "embed_method": method,
        "embed_return_code": 0,
        "embed_seed": seed,
        "embed_warning": warning,
        "conformers_requested": int(config["num_conformers"]),
        "conformers_generated": len(actual_ids),
        "embedded_conformer_ids": ";".join(map(str, actual_ids)),
        "prune_rms_threshold": float(config["prune_rms_threshold"]),
    }


def normalize_optimization_results(
    conformer_ids: list[int],
    raw_results: Any,
) -> list[dict[str, Any]]:
    if len(raw_results) != len(conformer_ids):
        raise LigandPreparationError(
            f"optimizer_result_count_mismatch:{len(raw_results)}!={len(conformer_ids)}"
        )
    normalized: list[dict[str, Any]] = []
    for conformer_id, (status, energy) in zip(conformer_ids, raw_results):
        value = float(energy)
        normalized.append(
            {
                "conformer_id": int(conformer_id),
                "status": int(status),
                "energy": value if math.isfinite(value) else None,
            }
        )
    return normalized


def converged_finite(results: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [
        item
        for item in results
        if int(item["status"]) == 0 and item["energy"] is not None
    ]


def finite_results(results: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [item for item in results if item["energy"] is not None]


def optimize_geometry(mol: Chem.Mol, expected_route: str, config: dict[str, Any]) -> dict[str, Any]:
    conformer_ids = [int(conf.GetId()) for conf in mol.GetConformers()]
    if not conformer_ids:
        raise LigandPreparationError("optimization_received_no_conformers")
    mmff_available = bool(AllChem.MMFFHasAllMoleculeParams(mol))
    uff_available = bool(AllChem.UFFHasAllMoleculeParams(mol))
    warnings: list[str] = []
    mmff_error = ""
    route = ""
    mmff_results: list[dict[str, Any]] = []
    uff_results: list[dict[str, Any]] = []
    final_results: list[dict[str, Any]] = []

    if mmff_available:
        try:
            mmff_results = normalize_optimization_results(
                conformer_ids,
                AllChem.MMFFOptimizeMoleculeConfs(
                    mol,
                    mmffVariant="MMFF94s",
                    maxIters=int(config["mmff_max_iterations"]),
                    numThreads=0,
                ),
            )
        except Exception as exc:  # RDKit force fields may fail on unusual chemistry.
            mmff_error = f"{type(exc).__name__}: {exc}"

        if mmff_results:
            if converged_finite(mmff_results):
                route = "MMFF94s"
                final_results = mmff_results
            elif as_bool(config["uff_fallback_on_mmff_nonconvergence"]) and uff_available:
                warnings.append("mmff94s_no_converged_conformer_uff_fallback")
                uff_results = normalize_optimization_results(
                    conformer_ids,
                    AllChem.UFFOptimizeMoleculeConfs(
                        mol,
                        maxIters=int(config["uff_max_iterations"]),
                        numThreads=0,
                    ),
                )
                route = "UFF_fallback_mmff_nonconverged"
                final_results = uff_results
            else:
                route = "MMFF94s_nonconverged"
                final_results = mmff_results
        else:
            if uff_available:
                warnings.append("mmff94s_error_uff_fallback")
                uff_results = normalize_optimization_results(
                    conformer_ids,
                    AllChem.UFFOptimizeMoleculeConfs(
                        mol,
                        maxIters=int(config["uff_max_iterations"]),
                        numThreads=0,
                    ),
                )
                route = "UFF_fallback_mmff_error"
                final_results = uff_results
            else:
                raise LigandPreparationError(f"mmff94s_optimization_error: {mmff_error}")
    elif uff_available:
        warnings.append("mmff94s_unavailable_uff_fallback")
        uff_results = normalize_optimization_results(
            conformer_ids,
            AllChem.UFFOptimizeMoleculeConfs(
                mol,
                maxIters=int(config["uff_max_iterations"]),
                numThreads=0,
            ),
        )
        route = "UFF_fallback_mmff_unavailable"
        final_results = uff_results
    else:
        raise LigandPreparationError("no_mmff94s_or_uff_parameters")

    if not final_results:
        raise LigandPreparationError("optimization_route_not_selected")
    converged_candidates = converged_finite(final_results)
    if converged_candidates:
        candidates = converged_candidates
        selection_policy = "lowest_energy_among_converged"
    else:
        if as_bool(config["require_forcefield_convergence"]):
            raise LigandPreparationError("no_converged_conformer_after_final_forcefield")
        candidates = finite_results(final_results)
        if not candidates:
            raise LigandPreparationError("no_finite_optimized_conformer_energy")
        selection_policy = "lowest_energy_nonconverged_review"
        warnings.append("selected_nonconverged_conformer_requires_review")

    selected = min(candidates, key=lambda item: float(item["energy"]))
    selected_conformer_id = int(selected["conformer_id"])
    final_code = int(selected["status"])
    energy = float(selected["energy"])
    converged = final_code == 0
    selected_conformer = Chem.Conformer(mol.GetConformer(selected_conformer_id))
    mol.RemoveAllConformers()
    mol.AddConformer(selected_conformer, assignId=True)

    expected = str(expected_route).strip()
    if expected:
        actual_family = "MMFF94s" if route == "MMFF94s" else "UFF_fallback"
        if expected != actual_family:
            warnings.append(f"upstream_forcefield_route_mismatch:{expected}->{actual_family}")

    return {
        "mmff94s_available": mmff_available,
        "uff_available": uff_available,
        "mmff94s_return_code": ";".join(str(item["status"]) for item in mmff_results),
        "uff_return_code": ";".join(str(item["status"]) for item in uff_results),
        "mmff94s_error": mmff_error,
        "optimization_route_actual": route,
        "optimization_return_code": final_code,
        "optimization_converged": converged,
        "optimized_energy": energy,
        "selected_conformer_id": selected_conformer_id,
        "conformer_selection_policy": selection_policy,
        "final_forcefield_conformer_count": len(final_results),
        "final_forcefield_converged_count": len(converged_candidates),
        "mmff94s_results_json": json.dumps(mmff_results, separators=(",", ":")),
        "uff_results_json": json.dumps(uff_results, separators=(",", ":")),
        "final_forcefield_results_json": json.dumps(final_results, separators=(",", ":")),
        "optimization_warning": " | ".join(warnings),
    }


def geometry_qc(mol: Chem.Mol, input_canonical: str, input_charge: int, config: dict[str, Any]) -> dict[str, Any]:
    if mol.GetNumConformers() != 1:
        raise LigandPreparationError("unexpected_conformer_count")
    conformer = mol.GetConformer()
    if not conformer.Is3D():
        raise LigandPreparationError("conformer_not_marked_3d")
    coords = np.asarray(conformer.GetPositions(), dtype=float)
    if coords.shape != (mol.GetNumAtoms(), 3) or not np.isfinite(coords).all():
        raise LigandPreparationError("nonfinite_or_malformed_coordinates")
    if len(coords) > 1:
        delta = coords[:, None, :] - coords[None, :, :]
        distances = np.sqrt(np.sum(delta * delta, axis=2))
        distances[np.diag_indices_from(distances)] = np.inf
        minimum = float(np.min(distances))
        maximum = float(np.max(distances[np.isfinite(distances)]))
    else:
        minimum = math.inf
        maximum = 0.0
    if minimum < float(config["minimum_atom_separation"]):
        raise LigandPreparationError(f"atom_overlap_detected_min_distance_{minimum:.4f}")
    if mol.GetNumAtoms() > 1 and maximum < float(config["minimum_coordinate_span"]):
        raise LigandPreparationError(f"coordinate_collapse_detected_span_{maximum:.4f}")

    sanitized = Chem.Mol(mol)
    Chem.SanitizeMol(sanitized)
    current_canonical = canonical_without_h(sanitized)
    if current_canonical != input_canonical:
        raise LigandPreparationError(
            f"stereochemistry_or_structure_changed_after_3d:{input_canonical}->{current_canonical}"
        )
    if formal_charge(sanitized) != int(input_charge):
        raise LigandPreparationError("formal_charge_changed_after_3d")

    block = Chem.MolToMolBlock(
        sanitized,
        confId=0,
        includeStereo=True,
        forceV3000=sanitized.GetNumAtoms() > 999,
    )
    roundtrip = Chem.MolFromMolBlock(block, sanitize=True, removeHs=False)
    if roundtrip is None:
        raise LigandPreparationError("sdf_molblock_roundtrip_parse_failed")
    if roundtrip.GetNumHeavyAtoms() != sanitized.GetNumHeavyAtoms():
        raise LigandPreparationError("sdf_roundtrip_heavy_atom_count_changed")
    if explicit_h_count(roundtrip) != explicit_h_count(sanitized):
        raise LigandPreparationError("sdf_roundtrip_explicit_h_count_changed")
    if canonical_without_h(roundtrip) != input_canonical:
        raise LigandPreparationError("sdf_roundtrip_stereochemistry_or_structure_changed")

    return {
        "geometry_qc_status": "passed",
        "coordinate_min_atom_distance": minimum,
        "coordinate_max_span": maximum,
        "radius_of_gyration": float(rdMolDescriptors.CalcRadiusOfGyration(sanitized)),
        "sdf_roundtrip_status": "passed",
        "sdf_roundtrip_atom_count": roundtrip.GetNumAtoms(),
        "sdf_roundtrip_explicit_h_count": explicit_h_count(roundtrip),
        "post_3d_canonical_isomeric_smiles": current_canonical,
        "post_3d_formal_charge": formal_charge(sanitized),
    }


def parse_pdbqt_atom(line: str) -> tuple[float, float, float, float, str, str]:
    atom_name = line[12:16].strip() if len(line) >= 16 else ""
    try:
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        charge = float(line[70:76])
        atom_type = line[77:].strip().split()[0]
    except (ValueError, IndexError):
        fields = line.split()
        if len(fields) < 10:
            raise LigandPreparationError("malformed_pdbqt_atom_line")
        x, y, z = map(float, fields[5:8])
        charge = float(fields[-2])
        atom_type = fields[-1]
    return x, y, z, charge, atom_type, atom_name


def pdbqt_qc(pdbqt: str, mol: Chem.Mol, config: dict[str, Any]) -> dict[str, Any]:
    lines = pdbqt.splitlines()
    atom_lines = [line for line in lines if line.startswith(("ATOM", "HETATM"))]
    if not atom_lines:
        raise LigandPreparationError("pdbqt_contains_no_atoms")
    if sum(line.startswith("ROOT") for line in lines) != 1:
        raise LigandPreparationError("pdbqt_root_count_invalid")
    if sum(line.startswith("ENDROOT") for line in lines) != 1:
        raise LigandPreparationError("pdbqt_endroot_count_invalid")
    torsion_lines = [line for line in lines if line.startswith("TORSDOF")]
    if len(torsion_lines) != 1:
        raise LigandPreparationError("pdbqt_torsdof_count_invalid")
    try:
        torsdof = int(torsion_lines[0].split()[1])
    except (ValueError, IndexError) as exc:
        raise LigandPreparationError("pdbqt_torsdof_not_integer") from exc
    branches = sum(line.startswith("BRANCH") for line in lines)
    endbranches = sum(line.startswith("ENDBRANCH") for line in lines)
    if branches != endbranches:
        raise LigandPreparationError("pdbqt_branch_pair_count_mismatch")
    if not any(line.startswith("REMARK SMILES ") for line in lines):
        raise LigandPreparationError("pdbqt_missing_smiles_remark")
    if as_bool(config["meeko"]["add_index_map"]) and not any(
        line.startswith("REMARK INDEX MAP") for line in lines
    ):
        raise LigandPreparationError("pdbqt_missing_index_map_remark")

    charges: list[float] = []
    heavy_atoms = 0
    atom_types: set[str] = set()
    for line in atom_lines:
        x, y, z, charge, atom_type, atom_name = parse_pdbqt_atom(line)
        if not all(math.isfinite(value) for value in (x, y, z, charge)):
            raise LigandPreparationError("pdbqt_nonfinite_coordinate_or_charge")
        if not atom_type:
            raise LigandPreparationError("pdbqt_missing_atom_type")
        charges.append(charge)
        atom_types.add(atom_type)
        is_hydrogen = atom_name.upper().startswith("H") or atom_type in {"H", "HD", "HS"}
        is_glue_pseudoatom = bool(re.fullmatch(r"G\d+", atom_type))
        if not is_hydrogen and not is_glue_pseudoatom:
            heavy_atoms += 1
    if heavy_atoms != mol.GetNumHeavyAtoms():
        raise LigandPreparationError(
            f"pdbqt_heavy_atom_count_mismatch:{heavy_atoms}!={mol.GetNumHeavyAtoms()}"
        )
    charge_total = float(sum(charges))
    molecule_charge = formal_charge(mol)
    delta = abs(charge_total - molecule_charge)
    if delta > float(config["charge_sum_tolerance"]):
        raise LigandPreparationError(
            f"pdbqt_charge_sum_mismatch:sum={charge_total:.4f} formal={molecule_charge}"
        )
    return {
        "pdbqt_qc_status": "passed",
        "pdbqt_atom_count": len(atom_lines),
        "pdbqt_heavy_atom_count": heavy_atoms,
        "pdbqt_charge_sum": charge_total,
        "charge_sum_delta": delta,
        "torsdof": torsdof,
        "branch_count": branches,
        "endbranch_count": endbranches,
        "pdbqt_atom_types": ";".join(sorted(atom_types)),
    }


def safe_component(value: str, max_length: int = 80) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("._")
    return (cleaned or "ligand")[:max_length]


def write_csv(rows: list[dict[str, Any]], path: Path, fallback_columns: list[str]) -> None:
    if rows:
        pd.DataFrame(rows).to_csv(path, index=False, encoding="utf-8-sig")
    else:
        pd.DataFrame(columns=fallback_columns).to_csv(path, index=False, encoding="utf-8-sig")


def set_sdf_properties(mol: Chem.Mol, record: dict[str, Any]) -> None:
    for key, value in record.items():
        if value is None:
            continue
        text = str(value)
        if text.lower() == "nan":
            text = ""
        try:
            mol.SetProp(str(key), text)
        except Exception:
            continue


def validate_input_table(data: pd.DataFrame, config: dict[str, Any]) -> None:
    columns = config["columns"]
    required = {
        columns["id"],
        columns["smiles"],
        columns["explicit_h_smiles"],
        columns["embedding_eligible"],
        columns["3d_eligibility"],
        columns["expected_route"],
    }
    missing = sorted(required - set(data.columns))
    if missing:
        raise ValueError(f"Missing required handoff columns: {missing}")
    ids = data[columns["id"]].astype(str).str.strip()
    if (ids == "").any():
        raise ValueError("protomer IDs must not be empty")
    duplicates = ids[ids.duplicated(keep=False)].unique().tolist()
    if duplicates:
        raise ValueError(f"protomer IDs must be unique; duplicates: {duplicates[:10]}")


def prepare_one(
    row: dict[str, Any],
    row_number: int,
    config: dict[str, Any],
    source_sdf_writer: Chem.SDWriter | None = None,
) -> tuple[Chem.Mol, str, dict[str, Any], dict[str, Any]]:
    columns = config["columns"]
    record_id = str(row[columns["id"]]).strip()
    if not as_bool(row[columns["embedding_eligible"]]):
        raise LigandPreparationError("upstream_embedding_eligible_false")
    eligibility = str(row[columns["3d_eligibility"]]).strip()
    if eligibility not in set(config["accepted_3d_eligibility"]):
        raise LigandPreparationError(f"upstream_3d_eligibility_not_accepted:{eligibility}")

    mol, input_info = parse_upstream_molecule(row, columns)
    embed_info = embed_3d(mol, record_id, config)
    optimize_info = optimize_geometry(mol, str(row.get(columns["expected_route"], "")), config)
    geometry_info = geometry_qc(
        mol,
        str(input_info["input_canonical_isomeric_smiles"]),
        int(input_info["input_formal_charge"]),
        config,
    )

    # This is deliberately written before Meeko.  It is the complete,
    # explicit-H, QC-passed 3D source topology and coordinate template needed
    # later to reconstruct docked-pose SDF files from Uni-Dock PDBQT output.
    # A later Meeko failure must not erase evidence that this molecule passed
    # the independent 3D-generation and geometry-QC stage.
    source_result = dict(row)
    source_result.update(input_info)
    source_result.update(embed_info)
    source_result.update(optimize_info)
    source_result.update(geometry_info)
    source_result.update(
        {
            "source_3d_qc_status": "passed",
            "source_3d_qc_stage": "pre_meeko",
        }
    )
    if source_sdf_writer is not None:
        source_mol = Chem.Mol(mol)
        source_mol.SetProp("_Name", record_id)
        set_sdf_properties(source_mol, source_result)
        source_sdf_writer.write(source_mol)

    meeko_config = config["meeko"]
    preparator = MoleculePreparation(
        charge_model=str(meeko_config["charge_model"]),
        rigid_macrocycles=as_bool(meeko_config["rigid_macrocycles"]),
        add_index_map=as_bool(meeko_config["add_index_map"]),
    )
    setups = preparator.prepare(Chem.Mol(mol))
    if len(setups) != 1:
        raise LigandPreparationError(f"unexpected_meeko_setup_count_{len(setups)}")
    pdbqt, success, error = PDBQTWriterLegacy.write_string(
        setups[0],
        add_index_map=as_bool(meeko_config["add_index_map"]),
        remove_smiles=False,
        bad_charge_ok=False,
    )
    if not success:
        raise LigandPreparationError(f"meeko_pdbqt_write_failed:{error}")
    pdbqt_info = pdbqt_qc(pdbqt, mol, config)

    warnings = [
        str(embed_info.get("embed_warning", "")),
        str(optimize_info.get("optimization_warning", "")),
    ]
    if eligibility == "eligible_with_warning":
        warnings.append("upstream_eligible_with_warning")
    if "protonation_uncertain" in row and as_bool(row.get("protonation_uncertain", False)):
        warnings.append("protonation_uncertain")
    warnings = [item for item in warnings if item]
    status = "success_with_warning" if warnings else "success"
    filename = f"R{row_number:07d}__{safe_component(record_id)}.pdbqt"
    result = dict(row)
    result.update(input_info)
    result.update(embed_info)
    result.update(optimize_info)
    result.update(geometry_info)
    result.update(pdbqt_info)
    result.update(
        {
            "preparation_status": status,
            "preparation_warning": " | ".join(warnings),
            "failure_reason": "",
            "pdbqt_filename": filename,
            "meeko_version": meeko.__version__,
            "meeko_charge_model": str(meeko_config["charge_model"]),
        }
    )
    manifest = {
        columns["id"]: record_id,
        "parent_record_id": str(row.get("parent_record_id", "")),
        "pdbqt_filename": filename,
        "pdbqt_relative_path": f"pdbqt/{filename}",
        "formal_charge": input_info["input_formal_charge"],
        **pdbqt_info,
        "preparation_status": status,
    }
    return mol, pdbqt, result, manifest


def run_pipeline(config: dict[str, Any], limit: int = 0, dry_run: bool = False) -> dict[str, Any]:
    input_path = Path(config["input"])
    output_dir = Path(config["output_dir"])
    if not input_path.is_file():
        raise FileNotFoundError(input_path)
    if output_dir.exists():
        raise FileExistsError(f"Output directory already exists: {output_dir}")
    data = pd.read_csv(input_path, dtype=str, keep_default_na=False)
    if limit:
        data = data.head(int(limit)).copy()
    validate_input_table(data, config)

    if dry_run:
        result = {
            "dry_run": True,
            "input": str(input_path),
            "rows": int(len(data)),
            "output_dir_available": not output_dir.exists(),
            "rdkit_version": rdBase.rdkitVersion,
            "meeko_version": meeko.__version__,
            "required_columns_present": True,
            "unique_protomer_ids": True,
        }
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return result

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    temp_dir = output_dir.with_name(f".{output_dir.name}.tmp-{os.getpid()}")
    if temp_dir.exists():
        raise FileExistsError(f"Temporary output directory already exists: {temp_dir}")
    temp_dir.mkdir()
    pdbqt_dir = temp_dir / "pdbqt"
    pdbqt_dir.mkdir()
    source_sdf_path = temp_dir / "source_3d_qc.sdf"
    source_sdf_writer = Chem.SDWriter(str(source_sdf_path))
    sdf_path = temp_dir / "ligands_3d_qc_pass.sdf"
    sdf_writer = Chem.SDWriter(str(sdf_path))
    success_rows: list[dict[str, Any]] = []
    failure_rows: list[dict[str, Any]] = []
    audit_rows: list[dict[str, Any]] = []
    manifest_rows: list[dict[str, Any]] = []
    input_columns = list(data.columns)
    try:
        for index, (_, series) in enumerate(data.iterrows(), start=1):
            row = {key: str(value) for key, value in series.to_dict().items()}
            try:
                mol, pdbqt, result, manifest = prepare_one(
                    row, index, config, source_sdf_writer=source_sdf_writer
                )
                (pdbqt_dir / result["pdbqt_filename"]).write_text(pdbqt, encoding="utf-8")
                output_mol = Chem.Mol(mol)
                output_mol.SetProp("_Name", str(row[config["columns"]["id"]]))
                set_sdf_properties(output_mol, result)
                sdf_writer.write(output_mol)
                success_rows.append(result)
                audit_rows.append(result)
                manifest_rows.append(manifest)
            except Exception as exc:
                failed = dict(row)
                failed.update(
                    {
                        "preparation_status": "failed",
                        "preparation_warning": "",
                        "failure_reason": f"{type(exc).__name__}: {exc}",
                        "pdbqt_filename": "",
                    }
                )
                failure_rows.append(failed)
                audit_rows.append(failed)
            interval = int(config["progress_interval"])
            if interval and (index % interval == 0 or index == len(data)):
                print(
                    f"PROGRESS processed={index}/{len(data)} "
                    f"success={len(success_rows)} failed={len(failure_rows)}",
                    flush=True,
                )
        source_sdf_writer.close()
        sdf_writer.close()

        if len(success_rows) + len(failure_rows) != len(data):
            raise RuntimeError("Input count invariant failed")
        sdf_supplier = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
        sdf_count = sum(mol is not None for mol in sdf_supplier)
        # RDKit's SDMolSupplier keeps the SDF file handle open on Windows.
        # Release it before the atomic directory rename and before cleanup.
        del sdf_supplier
        source_sdf_supplier = Chem.SDMolSupplier(str(source_sdf_path), removeHs=False)
        source_sdf_count = sum(mol is not None for mol in source_sdf_supplier)
        del source_sdf_supplier
        pdbqt_count = len(list(pdbqt_dir.glob("*.pdbqt")))
        if not (len(success_rows) == len(manifest_rows) == sdf_count == pdbqt_count):
            raise RuntimeError(
                "Output count invariant failed: "
                f"success={len(success_rows)} manifest={len(manifest_rows)} "
                f"sdf={sdf_count} pdbqt={pdbqt_count}"
            )
        if not (len(success_rows) <= source_sdf_count <= len(data)):
            raise RuntimeError(
                "Source 3D QC SDF count invariant failed: "
                f"success={len(success_rows)} source_3d_qc_sdf={source_sdf_count} "
                f"input={len(data)}"
            )

        audit_columns = input_columns + ["preparation_status", "preparation_warning", "failure_reason"]
        write_csv(audit_rows, temp_dir / "ligand_3d_pdbqt_audit.csv", audit_columns)
        write_csv(success_rows, temp_dir / "ligand_3d_pdbqt_success.csv", audit_columns)
        write_csv(failure_rows, temp_dir / "ligand_3d_pdbqt_failures.csv", audit_columns)
        write_csv(manifest_rows, temp_dir / "pdbqt_manifest.csv", [config["columns"]["id"]])

        resolved_config = {key: value for key, value in config.items()}
        (temp_dir / "resolved_config.json").write_text(
            json.dumps(resolved_config, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        route_counts = pd.Series(
            [row.get("optimization_route_actual", "") for row in success_rows], dtype="object"
        ).value_counts().to_dict()
        summary = {
            "input": {
                "path": str(input_path),
                "sha256": sha256_file(input_path),
                "rows_processed": int(len(data)),
                "original_input_modified": False,
            },
            "output": {
                "directory": str(output_dir),
                "successful_ligands": len(success_rows),
                "failed_ligands": len(failure_rows),
                "sdf_records": sdf_count,
                "three_d_qc_passed_ligands": source_sdf_count,
                "pdbqt_files": pdbqt_count,
                "manifest_rows": len(manifest_rows),
                "success_with_warning": sum(
                    row.get("preparation_status") == "success_with_warning" for row in success_rows
                ),
                "optimization_route_counts": route_counts,
            },
            "parameters": {
                "embedding": "ETKDGv3",
                "random_seed": int(config["random_seed"]),
                "num_conformers_requested_per_protomer": int(config["num_conformers"]),
                "prune_rms_threshold": float(config["prune_rms_threshold"]),
                "mmff_variant": "MMFF94s",
                "conformer_selection_policy": "lowest_energy_among_converged",
                "meeko_charge_model": str(config["meeko"]["charge_model"]),
                "require_forcefield_convergence": as_bool(config["require_forcefield_convergence"]),
            },
            "software": {
                "rdkit": rdBase.rdkitVersion,
                "meeko": meeko.__version__,
                "pandas": pd.__version__,
                "numpy": np.__version__,
            },
            "count_invariants_passed": True,
            "handoff": {
                "source_3d_qc_sdf": str((output_dir / "source_3d_qc.sdf").resolve()),
                "source_3d_qc_sdf_role": (
                    "pre-Meeko 3D-QC-passed source topology and coordinate template "
                    "for later docked-pose SDF reconstruction"
                ),
                "pdbqt_success_sdf": str((output_dir / "ligands_3d_qc_pass.sdf").resolve()),
                "pdbqt_dir": str((output_dir / "pdbqt").resolve()),
                "pdbqt_manifest": str((output_dir / "pdbqt_manifest.csv").resolve()),
                "ready_for": "small-scale Vina/Uni-Dock input validation",
                "docking_protocol_validated": False,
            },
        }
        (temp_dir / "ligand_3d_pdbqt_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        temp_dir.rename(output_dir)
        print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)
        return summary
    except Exception:
        try:
            source_sdf_writer.close()
        except Exception:
            pass
        try:
            sdf_writer.close()
        except Exception:
            pass
        shutil.rmtree(temp_dir, ignore_errors=True)
        raise


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate ETKDGv3/MMFF94s-UFF 3D ligands and Meeko PDBQT files."
    )
    parser.add_argument("--config", required=True, type=Path, help="JSON run configuration")
    parser.add_argument("--limit", type=int, default=0, help="Process the first N rows; 0 means all")
    parser.add_argument("--dry-run", action="store_true", help="Validate config and input only")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if args.limit < 0:
        raise SystemExit("--limit must be >= 0")
    config = load_config(args.config)
    run_pipeline(config, limit=args.limit, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
