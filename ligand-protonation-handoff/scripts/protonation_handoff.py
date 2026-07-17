"""Prepare a cleaned 2D library for 3D generation without generating coordinates."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
from importlib.metadata import version
from pathlib import Path
from typing import Any

import pandas as pd
from dimorphite_dl import protonate_smiles
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem


POLICIES = {"single_parent_preferred", "all"}
MULTIFRAGMENT_POLICIES = {"exclude", "allow_review"}
METAL_SYMBOLS = {
    "Li", "Na", "K", "Rb", "Cs", "Fr", "Be", "Mg", "Ca", "Sr", "Ba", "Ra",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "Hf", "Ta", "W", "Re",
    "Os", "Ir", "Pt", "Au", "Hg", "Al", "Ga", "In", "Sn", "Tl", "Pb", "Bi",
    "Po", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho",
    "Er", "Tm", "Yb", "Lu", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
}
TERTIARY_AMIDE = Chem.MolFromSmarts("[CX3](=[OX1])[NX3;H0]")
DEFINED_DOUBLE_BOND_STEREO = {
    Chem.BondStereo.STEREOE,
    Chem.BondStereo.STEREOZ,
    Chem.BondStereo.STEREOCIS,
    Chem.BondStereo.STEREOTRANS,
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def as_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def canonical_isomeric(smiles: str) -> tuple[Chem.Mol, str]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("RDKit could not parse SMILES")
    return mol, Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)


def formal_charge(mol: Chem.Mol) -> int:
    return int(sum(atom.GetFormalCharge() for atom in mol.GetAtoms()))


def state_key(smiles: str) -> str:
    return hashlib.sha256(smiles.encode("utf-8")).hexdigest()[:20]


def state_inchikey(mol: Chem.Mol) -> str:
    try:
        return str(Chem.MolToInchiKey(mol))
    except Exception:
        return ""


def metal_symbols(mol: Chem.Mol) -> list[str]:
    return sorted({atom.GetSymbol() for atom in mol.GetAtoms()} & METAL_SYMBOLS)


def radical_electrons(mol: Chem.Mol) -> int:
    return int(sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()))


def unspecified_stereo_count(mol: Chem.Mol) -> int:
    try:
        return sum(
            1
            for info in Chem.FindPotentialStereo(mol, cleanIt=True, flagPossible=True)
            if str(info.specified).endswith("Unspecified")
        )
    except Exception:
        return sum(
            1
            for _, label in Chem.FindMolChiralCenters(
                mol, includeUnassigned=True, useLegacyImplementation=False
            )
            if label == "?"
        )


def defined_stereo_profile(mol: Chem.Mol) -> dict[str, int]:
    """Count stereo explicitly encoded in a sanitized RDKit molecule.

    Chiral tags and E/Z bond assignments are counted instead of comparing raw
    ``@``/``@@`` text. Canonical atom ordering can reverse those text tokens
    without changing the represented stereoisomer.
    """
    work = Chem.Mol(mol)
    Chem.AssignStereochemistry(work, cleanIt=True, force=True)
    tagged_atoms = [
        atom
        for atom in work.GetAtoms()
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
    ]
    carbon = sum(atom.GetAtomicNum() == 6 for atom in tagged_atoms)
    double_bonds = sum(
        bond.GetStereo() in DEFINED_DOUBLE_BOND_STEREO for bond in work.GetBonds()
    )
    return {
        "defined_atom_stereo_count": len(tagged_atoms),
        "defined_carbon_stereo_count": carbon,
        "defined_noncarbon_stereo_count": len(tagged_atoms) - carbon,
        "defined_double_bond_stereo_count": double_bonds,
    }


def stereo_inheritance_qc(parent_mol: Chem.Mol, state_mol: Chem.Mol) -> dict[str, Any]:
    """Check inheritance of already specified stereo across protonation.

    Stable carbon and E/Z count changes are blocking review findings. A full
    graph match with chirality enabled detects inversion when the protonated
    graph is directly comparable. Some normal protonation changes (for example
    N-oxide O-protonation) prevent that direct match; retained defined-stereo
    counts are then accepted as inheritance with a representation-change note.
    """
    parent = defined_stereo_profile(parent_mol)
    state = defined_stereo_profile(state_mol)
    graph_match = bool(state_mol.HasSubstructMatch(parent_mol, useChirality=False))
    chiral_match = bool(
        graph_match and state_mol.HasSubstructMatch(parent_mol, useChirality=True)
    )
    stable_count_match = (
        parent["defined_carbon_stereo_count"]
        == state["defined_carbon_stereo_count"]
        and parent["defined_double_bond_stereo_count"]
        == state["defined_double_bond_stereo_count"]
    )
    noncarbon_count_match = (
        parent["defined_noncarbon_stereo_count"]
        == state["defined_noncarbon_stereo_count"]
    )
    parent_has_defined = bool(
        parent["defined_atom_stereo_count"]
        or parent["defined_double_bond_stereo_count"]
    )
    state_has_defined = bool(
        state["defined_atom_stereo_count"]
        or state["defined_double_bond_stereo_count"]
    )

    if not stable_count_match:
        status = "failed_carbon_or_double_bond_stereo_count_changed"
        reason = "defined carbon stereocenter or E/Z count changed"
    elif graph_match and parent_has_defined and not chiral_match:
        status = "failed_defined_stereo_mismatch"
        reason = "same heavy-atom graph matched only when chirality was ignored"
    elif not noncarbon_count_match:
        status = "review_noncarbon_stereo_changed"
        reason = "defined non-carbon stereo count changed during protonation"
    elif not parent_has_defined and not state_has_defined:
        status = "not_applicable"
        reason = "parent has no explicitly defined atom or E/Z stereochemistry"
    elif graph_match and chiral_match:
        status = "preserved"
        reason = "defined stereochemistry matched on the comparable graph"
    else:
        status = "preserved_representation_changed"
        reason = (
            "defined stereo counts were retained, but protonation changed the "
            "charge/valence representation enough to prevent a direct graph match"
        )

    result: dict[str, Any] = {
        "stereo_graph_match": graph_match,
        "stereo_chiral_match": chiral_match,
        "stereo_inheritance_status": status,
        "stereo_inheritance_reason": reason,
    }
    result.update({f"parent_{key}": value for key, value in parent.items()})
    result.update({f"state_{key}": value for key, value in state.items()})
    return result


def resolve_config_path(value: str, config_path: Path) -> Path:
    path = Path(value)
    if not path.is_absolute():
        path = config_path.parent / path
    return path.resolve()


def load_config(config_path: Path) -> dict[str, Any]:
    config = json.loads(config_path.read_text(encoding="utf-8"))
    required = {
        "input", "output_dir", "ph_min", "ph_max", "precision",
        "max_variants", "protomer_policy",
    }
    missing = sorted(required - config.keys())
    if missing:
        raise ValueError(f"Missing required config keys: {missing}")
    config["input"] = str(resolve_config_path(config["input"], config_path))
    config["output_dir"] = str(resolve_config_path(config["output_dir"], config_path))
    if float(config["ph_min"]) > float(config["ph_max"]):
        raise ValueError("ph_min must be <= ph_max")
    if float(config["precision"]) <= 0:
        raise ValueError("precision must be > 0")
    if int(config["max_variants"]) < 1:
        raise ValueError("max_variants must be >= 1")
    if config["protomer_policy"] not in POLICIES:
        raise ValueError(f"protomer_policy must be one of {sorted(POLICIES)}")
    config.setdefault("multifragment_policy", "exclude")
    if config["multifragment_policy"] not in MULTIFRAGMENT_POLICIES:
        raise ValueError(
            f"multifragment_policy must be one of {sorted(MULTIFRAGMENT_POLICIES)}"
        )
    config.setdefault("exclude_metals", True)
    config.setdefault("exclude_inorganic", True)
    config.setdefault("exclude_radicals", True)
    # chemical-library-cleaning 的标准成功状态是 "parsed"；其他上游状态值
    # 仍可通过配置显式覆盖，避免两个技能默认接口不兼容。
    config.setdefault("valid_rdkit_statuses", ["parsed"])
    config.setdefault("blocking_structure_flags", [])
    config.setdefault(
        "columns",
        {"id": "ID", "smiles": "isomeric_smiles", "inchikey": "InChIKey", "rdkit_status": "rdkit_status"},
    )
    for key in ("id", "smiles", "inchikey", "rdkit_status"):
        if key not in config["columns"]:
            raise ValueError(f"Missing columns.{key} mapping")
    return config


def write_table(rows: list[dict[str, Any]], path: Path, base_columns: list[str], extras: list[str]) -> None:
    columns = list(base_columns)
    for name in extras:
        if name not in columns:
            columns.append(name)
    for row in rows:
        for name in row:
            if name not in columns:
                columns.append(name)
    pd.DataFrame(rows, columns=columns).to_csv(path, index=False)


def row_has_blocking_flag(value: Any, blocking_flags: list[str]) -> bool:
    text = str(value or "")
    return any(flag and flag in text for flag in blocking_flags)


def prepare_input(
    data: pd.DataFrame, config: dict[str, Any]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    columns = config["columns"]
    valid_statuses = {str(value).strip().lower() for value in config["valid_rdkit_statuses"]}
    accepted: list[dict[str, Any]] = []
    excluded: list[dict[str, Any]] = []
    for position, (_, series) in enumerate(data.iterrows(), start=1):
        row = series.to_dict()
        parent_id = str(row.get("parent_record_id") or f"P{position:07d}")
        row["parent_record_id"] = parent_id
        reasons: list[str] = []
        status = str(row.get(columns["rdkit_status"], "")).strip().lower()
        smiles = str(row.get(columns["smiles"], "")).strip()
        inchikey = str(row.get(columns["inchikey"], "")).strip()
        if status not in valid_statuses:
            reasons.append("rdkit_not_valid")
        if not smiles or not inchikey:
            reasons.append("missing_structure_identity")
        mol = None
        normalized = ""
        if smiles:
            try:
                mol, normalized = canonical_isomeric(smiles)
            except Exception:
                reasons.append("handoff_rdkit_parse_failed")
        if mol is not None:
            parent_stereo = defined_stereo_profile(mol)
            fragments = len(Chem.GetMolFrags(mol))
            metals = metal_symbols(mol)
            inorganic = not any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())
            radicals = radical_electrons(mol)
            if fragments > 1 and config["multifragment_policy"] == "exclude":
                reasons.append("multifragment_unresolved")
            if metals and as_bool(config["exclude_metals"]):
                reasons.append("metal_unresolved")
            if inorganic and as_bool(config["exclude_inorganic"]):
                reasons.append("inorganic_unresolved")
            if radicals and as_bool(config["exclude_radicals"]):
                reasons.append("radical_unresolved")
            flags = row.get("structure_flags", "")
            if row_has_blocking_flag(flags, list(config["blocking_structure_flags"])):
                reasons.append("blocking_structure_flag")
            row.update(
                {
                    "parent_isomeric_smiles": smiles,
                    "parent_normalized_isomeric_smiles": normalized,
                    "handoff_fragment_count": fragments,
                    "handoff_metal_symbols": " | ".join(metals),
                    "handoff_inorganic": inorganic,
                    "handoff_radical_electrons": radicals,
                    "multifragment_review": fragments > 1,
                    "chemical_entity_review": bool(
                        fragments > 1 or metals or inorganic or radicals
                    ),
                    **{f"parent_{key}": value for key, value in parent_stereo.items()},
                }
            )
        if reasons:
            row["exclusion_reason"] = " | ".join(dict.fromkeys(reasons))
            excluded.append(row)
        else:
            accepted.append(row)
    parent_ids = [row["parent_record_id"] for row in accepted + excluded]
    if len(parent_ids) != len(set(parent_ids)):
        raise ValueError("parent_record_id values must be unique")
    return accepted, excluded


def enumerate_states(
    input_rows: list[dict[str, Any]], config: dict[str, Any]
) -> tuple[
    list[dict[str, Any]],
    list[dict[str, Any]],
    list[dict[str, Any]],
    list[dict[str, Any]],
]:
    all_states: list[dict[str, Any]] = []
    selected: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []
    state_failures: list[dict[str, Any]] = []
    ph_min = float(config["ph_min"])
    ph_max = float(config["ph_max"])
    precision = float(config["precision"])
    max_variants = int(config["max_variants"])
    for count, parent in enumerate(input_rows, start=1):
        try:
            parent_mol, parent_key = canonical_isomeric(parent["parent_isomeric_smiles"])
            raw_variants = protonate_smiles(
                parent["parent_isomeric_smiles"],
                ph_min=ph_min,
                ph_max=ph_max,
                precision=precision,
                max_variants=max_variants,
                validate_output=True,
            )
            unique: dict[str, dict[str, Any]] = {}
            parse_failures = 0
            for raw_order, raw_smiles in enumerate(raw_variants, start=1):
                try:
                    mol, normalized = canonical_isomeric(raw_smiles)
                except Exception as exc:
                    parse_failures += 1
                    failed_state = dict(parent)
                    failed_state.update(
                        {
                            "raw_output_order": raw_order,
                            "generated_protonated_smiles": raw_smiles,
                            "state_failure_reason": f"{type(exc).__name__}: {exc}",
                        }
                    )
                    state_failures.append(failed_state)
                    continue
                if normalized not in unique:
                    unique[normalized] = {
                        "raw_generated_smiles": raw_smiles,
                        "raw_output_order": raw_order,
                        "normalized_smiles": normalized,
                        "mol": mol,
                        "raw_variant_count": 1,
                    }
                else:
                    unique[normalized]["raw_variant_count"] += 1
            if not unique:
                raise ValueError("Dimorphite-DL returned no RDKit-parseable states")
            unique_states = list(unique.values())
            candidate_count = len(unique_states)
            limit_reached = len(raw_variants) >= max_variants
            known_issue = bool(
                TERTIARY_AMIDE is not None and parent_mol.HasSubstructMatch(TERTIARY_AMIDE)
            )
            parent_rows: list[dict[str, Any]] = []
            for state_number, item in enumerate(unique_states, start=1):
                mol = item.pop("mol")
                stereo_qc = stereo_inheritance_qc(parent_mol, mol)
                record = dict(parent)
                record.update(
                    {
                        "protomer_id": f"{parent['parent_record_id']}__protomer_{state_number:02d}",
                        "protomer_number": state_number,
                        "generated_protonated_smiles": item["raw_generated_smiles"],
                        "protonated_isomeric_smiles": item["normalized_smiles"],
                        "protonation_state_key": state_key(item["normalized_smiles"]),
                        "state_InChIKey": state_inchikey(mol),
                        "selected_formal_charge": formal_charge(mol),
                        "raw_output_order": item["raw_output_order"],
                        "raw_variant_count": item["raw_variant_count"],
                        "candidate_count_raw": len(raw_variants),
                        "candidate_count_unique": candidate_count,
                        "candidate_parse_failures": parse_failures,
                        "variant_limit_reached": limit_reached,
                        "state_matches_parent": item["normalized_smiles"] == parent_key,
                        "dimorphite_known_issue_tertiary_amide": known_issue,
                        "ph_min": ph_min,
                        "ph_max": ph_max,
                        "precision": precision,
                        "max_variants": max_variants,
                        **stereo_qc,
                    }
                )
                parent_rows.append(record)
                all_states.append(record)
            uncertain = candidate_count > 1 or limit_reached
            if config["protomer_policy"] == "all":
                chosen_rows = parent_rows
                reason = "all_unique_states_retained"
            else:
                matches = [row for row in parent_rows if row["state_matches_parent"]]
                if candidate_count == 1:
                    chosen_rows = [parent_rows[0]]
                    reason = "single_generated_state"
                elif matches:
                    chosen_rows = [matches[0]]
                    reason = "parent_state_retained_from_multiple"
                else:
                    chosen_rows = [parent_rows[0]]
                    reason = "first_dimorphite_output_parent_absent"
            for chosen in chosen_rows:
                retained = dict(chosen)
                retained.update(
                    {
                        "selected_protonated_isomeric_smiles": chosen["protonated_isomeric_smiles"],
                        "protonation_selection_mode": config["protomer_policy"],
                        "selection_reason": reason,
                        "protonation_uncertain": uncertain,
                    }
                )
                selected.append(retained)
        except Exception as exc:
            failed = dict(parent)
            failed["protonation_failure_reason"] = f"{type(exc).__name__}: {exc}"
            failures.append(failed)
        if count % 500 == 0 or count == len(input_rows):
            print(
                f"PROGRESS {count}/{len(input_rows)} states={len(all_states)} "
                f"retained={len(selected)} failures={len(failures)}",
                flush=True,
            )
    return all_states, selected, failures, state_failures


def add_hydrogens_and_qc(
    selected: list[dict[str, Any]], config: dict[str, Any]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[tuple[Chem.Mol, dict[str, Any]]]]:
    qc_rows: list[dict[str, Any]] = []
    excluded: list[dict[str, Any]] = []
    sdf_molecules: list[tuple[Chem.Mol, dict[str, Any]]] = []
    for record in selected:
        qc = dict(record)
        try:
            mol, _ = canonical_isomeric(record["selected_protonated_isomeric_smiles"])
            with_h = Chem.AddHs(mol)
            explicit_smiles = Chem.MolToSmiles(
                with_h, isomericSmiles=True, canonical=True, allHsExplicit=True
            )
            parser = Chem.SmilesParserParams()
            parser.removeHs = False
            roundtrip = Chem.MolFromSmiles(explicit_smiles, parser)
            if roundtrip is None:
                raise ValueError("Explicit-H SMILES failed removeHs=False round-trip parsing")
            original_h = sum(atom.GetAtomicNum() == 1 for atom in with_h.GetAtoms())
            roundtrip_h = sum(atom.GetAtomicNum() == 1 for atom in roundtrip.GetAtoms())
            if original_h != roundtrip_h:
                raise ValueError(
                    f"Explicit-H round-trip mismatch: before={original_h} after={roundtrip_h}"
                )
            roundtrip_without_h = Chem.RemoveHs(Chem.Mol(roundtrip))
            explicit_h_stereo = stereo_inheritance_qc(mol, roundtrip_without_h)
            explicit_h_stereo_status = explicit_h_stereo["stereo_inheritance_status"]
            qc.update(
                {
                    "explicit_h_stereo_status": explicit_h_stereo_status,
                    "explicit_h_stereo_reason": explicit_h_stereo["stereo_inheritance_reason"],
                }
            )
            if explicit_h_stereo_status.startswith("failed_"):
                raise ValueError(
                    "Explicit-H round-trip changed defined stereochemistry: "
                    f"{explicit_h_stereo_status}"
                )
            mmff = bool(AllChem.MMFFHasAllMoleculeParams(roundtrip))
            uff = bool(AllChem.UFFHasAllMoleculeParams(roundtrip))
            if mmff:
                route = "MMFF94s"
            elif uff:
                route = "UFF_fallback"
            else:
                route = "forcefield_unavailable"
            stereo_unspecified = unspecified_stereo_count(mol)
            warnings: list[str] = []
            if as_bool(record.get("protonation_uncertain", False)):
                warnings.append("protonation_uncertain")
            if as_bool(record.get("variant_limit_reached", False)):
                warnings.append("variant_limit_reached")
            if as_bool(record.get("dimorphite_known_issue_tertiary_amide", False)):
                warnings.append("dimorphite_known_issue_tertiary_amide")
            if stereo_unspecified:
                warnings.append("unspecified_stereochemistry")
            stereo_status = str(record.get("stereo_inheritance_status", ""))
            if stereo_status.startswith("failed_"):
                warnings.append("specified_stereo_inheritance_failed")
            elif stereo_status.startswith("review_"):
                warnings.append(stereo_status)
            if explicit_h_stereo_status.startswith("review_"):
                warnings.append("explicit_h_stereo_roundtrip_review")
            if as_bool(record.get("multifragment_review", False)):
                warnings.append("multifragment_review")
            if as_bool(record.get("chemical_entity_review", False)):
                eligibility = "chemical_entity_review"
            elif stereo_status.startswith("failed_") or stereo_status == "review_noncarbon_stereo_changed":
                eligibility = "stereo_inheritance_review"
            elif route == "forcefield_unavailable":
                eligibility = "embedding_only_review"
            elif warnings:
                eligibility = "eligible_with_warning"
            else:
                eligibility = "standard_3d_ready"
            qc.update(
                {
                    "addhs_status": "success",
                    "addhs_error": "",
                    "explicit_atom_count": roundtrip.GetNumAtoms(),
                    "explicit_hydrogen_count": roundtrip_h,
                    "fully_explicit_protonated_isomeric_smiles": explicit_smiles,
                    "explicit_h_roundtrip_preserved": True,
                    "explicit_h_stereo_preserved": explicit_h_stereo_status
                    in {"preserved", "not_applicable"},
                    "embedding_eligible": True,
                    "mmff94s_parameterized": mmff,
                    "uff_parameterized": uff,
                    "optimization_route": route,
                    "unspecified_stereo_count": stereo_unspecified,
                    "3d_eligibility": eligibility,
                    "3d_qc_reason": " | ".join(warnings),
                    "3d_input_parser_requirement": "SmilesParserParams.removeHs=False",
                }
            )
            qc_rows.append(qc)
            if eligibility in {"standard_3d_ready", "eligible_with_warning"}:
                sdf_molecules.append((roundtrip, qc))
        except Exception as exc:
            failure_reason = (
                "explicit_h_stereo_inheritance_failed"
                if "stereochemistry" in str(exc).lower()
                else "addhs_or_explicit_h_roundtrip_failed"
            )
            qc.update(
                {
                    "addhs_status": "failed",
                    "addhs_error": f"{type(exc).__name__}: {exc}",
                    "embedding_eligible": False,
                    "3d_eligibility": "excluded_from_3d",
                    "3d_qc_reason": failure_reason,
                }
            )
            excluded.append(qc)
    return qc_rows, excluded, sdf_molecules


def write_explicit_h_sdf(items: list[tuple[Chem.Mol, dict[str, Any]]], path: Path) -> None:
    writer = Chem.SDWriter(str(path))
    try:
        for mol, record in items:
            out = Chem.Mol(mol)
            out.RemoveAllConformers()
            out.SetProp("_Name", str(record["protomer_id"]))
            for key in (
                "parent_record_id", "protomer_id", "protonation_state_key",
                "selected_protonated_isomeric_smiles", "protonation_uncertain",
                "stereo_inheritance_status", "explicit_h_stereo_status",
                "3d_eligibility", "optimization_route",
            ):
                out.SetProp(key, str(record.get(key, "")))
            out.SetProp("contains_3d_coordinates", "False")
            out.SetProp("read_with_removeHs", "False")
            writer.write(out)
    finally:
        writer.close()


def run_pipeline(config: dict[str, Any], limit: int = 0, dry_run: bool = False) -> dict[str, Any]:
    input_path = Path(config["input"])
    output_dir = Path(config["output_dir"])
    if not input_path.is_file():
        raise FileNotFoundError(input_path)
    if output_dir.exists():
        raise FileExistsError(f"Output directory already exists: {output_dir}")
    data = pd.read_csv(input_path, dtype=str, keep_default_na=False)
    required_columns = set(config["columns"].values())
    missing = sorted(required_columns - set(data.columns))
    if missing:
        raise ValueError(f"Missing input columns: {missing}")
    if limit:
        data = data.head(limit).copy()
    if dry_run:
        result = {
            "dry_run": True,
            "input": str(input_path),
            "rows_to_process": int(len(data)),
            "columns": list(data.columns),
            "output_dir": str(output_dir),
            "protomer_policy": config["protomer_policy"],
            "pH_range": [float(config["ph_min"]), float(config["ph_max"])],
        }
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return result

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    temp_dir = output_dir.with_name(f".{output_dir.name}.tmp-{os.getpid()}")
    if temp_dir.exists():
        raise FileExistsError(f"Temporary output directory already exists: {temp_dir}")
    temp_dir.mkdir()
    RDLogger.DisableLog("rdApp.error")
    try:
        base_columns = list(data.columns)
        input_rows, handoff_excluded = prepare_input(data, config)
        input_extras = [
            "parent_record_id", "parent_isomeric_smiles", "parent_normalized_isomeric_smiles",
            "parent_defined_atom_stereo_count", "parent_defined_carbon_stereo_count",
            "parent_defined_noncarbon_stereo_count", "parent_defined_double_bond_stereo_count",
            "handoff_fragment_count", "handoff_metal_symbols", "handoff_inorganic",
            "handoff_radical_electrons", "multifragment_review", "exclusion_reason",
        ]
        write_table(input_rows, temp_dir / "protonation_input.csv", base_columns, input_extras)
        write_table(
            handoff_excluded, temp_dir / "protonation_excluded.csv", base_columns, input_extras
        )
        if len(input_rows) + len(handoff_excluded) != len(data):
            raise RuntimeError("Handoff QC count invariant failed")

        all_states, selected, parent_failures, state_failures = enumerate_states(input_rows, config)
        state_extras = [
            "parent_record_id", "parent_isomeric_smiles", "parent_normalized_isomeric_smiles",
            "protomer_id", "protomer_number", "generated_protonated_smiles",
            "protonated_isomeric_smiles", "protonation_state_key", "state_InChIKey",
            "selected_formal_charge", "raw_output_order", "raw_variant_count",
            "candidate_count_raw", "candidate_count_unique", "candidate_parse_failures",
            "variant_limit_reached", "state_matches_parent",
            "dimorphite_known_issue_tertiary_amide", "ph_min", "ph_max", "precision",
            "max_variants", "selected_protonated_isomeric_smiles",
            "protonation_selection_mode", "selection_reason", "protonation_uncertain",
            "state_defined_atom_stereo_count", "state_defined_carbon_stereo_count",
            "state_defined_noncarbon_stereo_count", "state_defined_double_bond_stereo_count",
            "stereo_graph_match", "stereo_chiral_match", "stereo_inheritance_status",
            "stereo_inheritance_reason",
        ]
        write_table(all_states, temp_dir / "protonated_states_all.csv", base_columns, state_extras)
        write_table(selected, temp_dir / "protonated_states_selected.csv", base_columns, state_extras)
        write_table(
            parent_failures,
            temp_dir / "protonation_parent_failures.csv",
            base_columns,
            input_extras + ["protonation_failure_reason"],
        )
        write_table(
            state_failures,
            temp_dir / "protonation_state_failures.csv",
            base_columns,
            input_extras
            + ["raw_output_order", "generated_protonated_smiles", "state_failure_reason"],
        )
        successful_parent_ids = {row["parent_record_id"] for row in all_states}
        if len(successful_parent_ids) + len(parent_failures) != len(input_rows):
            raise RuntimeError("Protonation parent count invariant failed")
        if config["protomer_policy"] == "single_parent_preferred":
            if len(selected) != len(successful_parent_ids):
                raise RuntimeError("Single-state policy did not retain exactly one state per parent")
        else:
            if len(selected) != len(all_states):
                raise RuntimeError("All-state policy did not retain every unique generated state")

        qc_rows, excluded_3d, sdf_items = add_hydrogens_and_qc(selected, config)
        eligible = [
            row
            for row in qc_rows
            if row["3d_eligibility"] in {"standard_3d_ready", "eligible_with_warning"}
        ]
        embedding_review = [
            row for row in qc_rows if row["3d_eligibility"] == "embedding_only_review"
        ]
        chemical_entity_review = [
            row for row in qc_rows if row["3d_eligibility"] == "chemical_entity_review"
        ]
        stereo_review = [
            row
            for row in qc_rows
            if str(row.get("stereo_inheritance_status", "")).startswith(("failed_", "review_"))
        ]
        stereo_blocking_review = [
            row for row in qc_rows if row["3d_eligibility"] == "stereo_inheritance_review"
        ]
        qc_extras = state_extras + [
            "addhs_status", "addhs_error", "explicit_atom_count", "explicit_hydrogen_count",
            "fully_explicit_protonated_isomeric_smiles", "explicit_h_roundtrip_preserved",
            "embedding_eligible", "mmff94s_parameterized", "uff_parameterized",
            "explicit_h_stereo_preserved", "explicit_h_stereo_status",
            "explicit_h_stereo_reason", "optimization_route", "unspecified_stereo_count", "3d_eligibility",
            "3d_qc_reason", "3d_input_parser_requirement",
        ]
        write_table(qc_rows, temp_dir / "protonated_explicit_h_qc.csv", base_columns, qc_extras)
        write_table(eligible, temp_dir / "eligible_for_3d.csv", base_columns, qc_extras)
        write_table(
            embedding_review, temp_dir / "embedding_only_review.csv", base_columns, qc_extras
        )
        write_table(
            chemical_entity_review,
            temp_dir / "chemical_entity_review.csv",
            base_columns,
            qc_extras,
        )
        write_table(
            stereo_review,
            temp_dir / "stereo_inheritance_review.csv",
            base_columns,
            qc_extras,
        )
        write_table(excluded_3d, temp_dir / "excluded_from_3d.csv", base_columns, qc_extras)
        write_explicit_h_sdf(sdf_items, temp_dir / "eligible_for_3d_explicit_h_2d.sdf")
        if len(qc_rows) + len(excluded_3d) != len(selected):
            raise RuntimeError("AddHs/3D QC count invariant failed")

        summary = {
            "input": {
                "path": str(input_path),
                "sha256": sha256_file(input_path),
                "size_bytes": input_path.stat().st_size,
                "rows_processed": int(len(data)),
                "original_input_modified": False,
            },
            "parameters": {
                "pH_range": [float(config["ph_min"]), float(config["ph_max"])],
                "precision": float(config["precision"]),
                "max_variants": int(config["max_variants"]),
                "protomer_policy": config["protomer_policy"],
                "multifragment_policy": config["multifragment_policy"],
            },
            "versions": {
                "python": os.sys.version.split()[0],
                "rdkit": rdBase.rdkitVersion,
                "dimorphite_dl": version("dimorphite_dl"),
                "pandas": pd.__version__,
            },
            "counts": {
                "handoff_input": int(len(data)),
                "protonation_input": len(input_rows),
                "handoff_excluded": len(handoff_excluded),
                "parents_protonated": len(successful_parent_ids),
                "protonation_parent_failures": len(parent_failures),
                "protonation_state_parse_failures": len(state_failures),
                "unique_generated_states": len(all_states),
                "retained_states": len(selected),
                "multiple_state_parents": len(
                    {
                        row["parent_record_id"]
                        for row in all_states
                        if int(row["candidate_count_unique"]) > 1
                    }
                ),
                "protonation_uncertain_retained": sum(
                    as_bool(row["protonation_uncertain"]) for row in selected
                ),
                "variant_limit_reached_parents": len(
                    {
                        row["parent_record_id"]
                        for row in all_states
                        if as_bool(row["variant_limit_reached"])
                    }
                ),
                "dimorphite_known_issue_tertiary_amide_parents": len(
                    {
                        row["parent_record_id"]
                        for row in all_states
                        if as_bool(row["dimorphite_known_issue_tertiary_amide"])
                    }
                ),
                "addhs_success": len(qc_rows),
                "addhs_or_roundtrip_failures": len(excluded_3d),
                "eligible_for_standard_3d": len(eligible),
                "embedding_only_review": len(embedding_review),
                "chemical_entity_review": len(chemical_entity_review),
                "input_parents_with_defined_carbon_stereo": sum(
                    int(row.get("parent_defined_carbon_stereo_count", 0)) > 0
                    for row in input_rows
                ),
                "input_parents_with_defined_EZ_stereo": sum(
                    int(row.get("parent_defined_double_bond_stereo_count", 0)) > 0
                    for row in input_rows
                ),
                "generated_states_stereo_preserved": sum(
                    row.get("stereo_inheritance_status") == "preserved" for row in all_states
                ),
                "generated_states_stereo_preserved_representation_changed": sum(
                    row.get("stereo_inheritance_status")
                    == "preserved_representation_changed"
                    for row in all_states
                ),
                "generated_states_stereo_not_applicable": sum(
                    row.get("stereo_inheritance_status") == "not_applicable" for row in all_states
                ),
                "generated_states_stereo_review": sum(
                    str(row.get("stereo_inheritance_status", "")).startswith("review_")
                    for row in all_states
                ),
                "generated_states_stereo_failed": sum(
                    str(row.get("stereo_inheritance_status", "")).startswith("failed_")
                    for row in all_states
                ),
                "retained_states_stereo_review": len(stereo_review),
                "retained_states_stereo_preserved_representation_changed": sum(
                    row.get("stereo_inheritance_status")
                    == "preserved_representation_changed"
                    for row in selected
                ),
                "retained_states_stereo_blocked_from_standard_3d": len(stereo_blocking_review),
            },
            "handoff": {
                "preferred_csv": str((output_dir / "eligible_for_3d.csv").resolve()),
                "explicit_h_sdf": str(
                    (output_dir / "eligible_for_3d_explicit_h_2d.sdf").resolve()
                ),
                "smiles_column": "fully_explicit_protonated_isomeric_smiles",
                "parser_requirement": "Chem.SmilesParserParams().removeHs = False",
                "contains_3d_coordinates": False,
            },
        }
        (temp_dir / "protonation_qc_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        temp_dir.rename(output_dir)
        print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)
        return summary
    except Exception:
        shutil.rmtree(temp_dir, ignore_errors=True)
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    config = load_config(args.config.resolve())
    run_pipeline(config, limit=args.limit, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
