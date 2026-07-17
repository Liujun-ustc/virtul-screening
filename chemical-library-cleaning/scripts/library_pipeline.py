#!/usr/bin/env python3
"""可审计的二维小分子库构建与清洗流程。

设计原则：输入只读、字段映射显式、所有排除均有审计、过滤默认关闭。
该脚本不进行中和、互变异构体规范化、质子化、3D 构象或对接准备。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import logging
import math
import os
import re
import shutil
import statistics
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Iterator

try:
    import rdkit as rdkit_package
    from rdkit import Chem, rdBase
    from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize
except ImportError as exc:  # pragma: no cover - 给没有 RDKit 的环境提供明确错误
    raise SystemExit("需要 Python 3 和 RDKit；请在已安装 RDKit 的环境中运行。") from exc


BASE_FIELDS = [
    "source_library", "ID", "SMILES", "smiles_raw", "smiles_main",
    "smiles_annotation", "smiles_origin", "source_file", "source_shard",
    "original_row_number", "input_format", "original_record_json", "precheck_error",
]
QC_FIELDS = [
    "rdkit_status", "rdkit_parse_reason", "fragment_count",
    "contains_multifragment", "structure_flags", "multifragment_policy",
    "structure_transform", "working_smiles", "excluded_by_policy",
    "rdkit_error_stage", "rdkit_exception_type", "rdkit_exception_message",
    "rdkit_diagnostics",
]
STRUCTURE_FIELDS = [
    "canonical_smiles", "isomeric_smiles", "InChIKey",
    "structure_identity_status", "structure_identity_reason",
]
PROPERTY_FIELDS = [
    "molecular_weight", "logP", "HBD", "HBA", "TPSA",
    "rotatable_bonds", "formal_charge", "heavy_atoms", "rings",
]
PROPERTY_STATUS_FIELDS = ["property_calculation_status", "property_calculation_reason"]
ALL_FIELDS = BASE_FIELDS + QC_FIELDS + STRUCTURE_FIELDS + PROPERTY_FIELDS + PROPERTY_STATUS_FIELDS

# 由 main() 创建的同级临时目录。异常退出时只清理这个本次运行创建的目录。
_ACTIVE_STAGING_DIR: Path | None = None


def text_value(value: Any) -> str:
    """转换为文本，但不主动去除原始字段中的空白。"""
    if value is None:
        return ""
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value)


def compact_json(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), default=str)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def safe_slug(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip()).strip("._")
    return slug or "library"


def ordered_unique(values: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(value for value in values if value != ""))


def _compact_diagnostic(value: Any, limit: int = 2000) -> str:
    """把 RDKit 日志/异常压缩成可写入 CSV 的单行诊断信息。"""
    text = " ".join(str(value or "").split())
    # RDKit 日志前缀包含当前时分秒；去掉它才能让相同错误在汇总表中合并。
    text = re.sub(r"\[\d{2}:\d{2}:\d{2}\]\s*", "", text)
    return text if len(text) <= limit else text[: limit - 3] + "..."


def rdkit_call(operation) -> tuple[Any, str]:
    """执行一次 RDKit 操作并捕获其 Python logger 输出。

    RDKit 的 SMILES 解析错误有时只写日志、不抛 Python 异常；仅依赖
    ``except Exception`` 会丢失真正原因。该函数临时把 RDKit 日志导入
    Python logger，调用结束后恢复 C++ 默认日志流，避免污染后续运行。
    """
    stream = io.StringIO()
    logger = logging.getLogger("rdkit")
    handler = logging.StreamHandler(stream)
    old_level = logger.level
    old_propagate = logger.propagate
    logger.addHandler(handler)
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    redirected = callable(getattr(rdBase, "LogToPythonLogger", None))
    if redirected:
        rdBase.LogToPythonLogger()
    try:
        result = operation()
    finally:
        if redirected and callable(getattr(rdBase, "LogToCppStreams", None)):
            rdBase.LogToCppStreams()
        logger.removeHandler(handler)
        logger.setLevel(old_level)
        logger.propagate = old_propagate
    return result, _compact_diagnostic(stream.getvalue())


def chemistry_problem_text(molecule: Any) -> str:
    """返回 RDKit 对已解析但尚未 sanitize 的分子给出的化学问题。"""
    if molecule is None:
        return ""
    try:
        problems, logs = rdkit_call(lambda: Chem.DetectChemistryProblems(molecule))
        messages = [
            f"{problem.GetType()}:{_compact_diagnostic(problem.Message())}"
            for problem in problems
        ]
        return "; ".join(ordered_unique(messages + ([logs] if logs else [])))
    except Exception as exc:
        return f"problem_detection_failed:{type(exc).__name__}:{_compact_diagnostic(exc)}"


def set_rdkit_error(row: dict[str, Any], stage: str, exc_type: str, message: Any, diagnostics: Any = "") -> None:
    """统一写入错误阶段、异常类型、异常文本和 RDKit 诊断日志。"""
    row["rdkit_error_stage"] = stage
    row["rdkit_exception_type"] = exc_type
    row["rdkit_exception_message"] = _compact_diagnostic(message)
    row["rdkit_diagnostics"] = _compact_diagnostic(diagnostics)


def write_csv(path: Path, fields: list[str], rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


def resolve_path(raw: str, config_dir: Path) -> Path:
    path = Path(raw).expanduser()
    return path.resolve() if path.is_absolute() else (config_dir / path).resolve()


def require_keys(mapping: dict[str, Any], keys: Iterable[str], context: str) -> None:
    missing = [key for key in keys if key not in mapping]
    if missing:
        raise ValueError(f"{context} 缺少配置项：{missing}")


def validate_config(config: dict[str, Any], config_path: Path) -> tuple[Path, list[dict[str, Any]]]:
    require_keys(config, ["schema_version", "output_dir", "sources"], "顶层配置")
    if config["schema_version"] != 1:
        raise ValueError("仅支持 schema_version = 1")
    if not isinstance(config["sources"], list) or not config["sources"]:
        raise ValueError("sources 必须是非空列表")

    policy = config.get("multifragment_policy", "flag_only")
    if policy not in {"flag_only", "exclude", "largest_fragment"}:
        raise ValueError("multifragment_policy 只能是 flag_only、exclude 或 largest_fragment")

    standardization = config.get("standardization", {})
    forbidden_true = [key for key in ("neutralize", "tautomer_canonicalize") if standardization.get(key)]
    if forbidden_true:
        raise ValueError(f"本二维清洗脚本不执行这些化学变换：{forbidden_true}")

    filters = config.get("filters", {})
    lipinski = filters.get("lipinski", {})
    if lipinski.get("enabled"):
        require_keys(
            lipinski,
            ["mw_max", "logp_max", "hbd_max", "hba_max", "max_allowed_violations"],
            "Lipinski 配置",
        )
        try:
            lipinski_values = {
                key: float(lipinski[key])
                for key in ("mw_max", "logp_max", "hbd_max", "hba_max")
            }
            max_allowed = int(lipinski["max_allowed_violations"])
        except (TypeError, ValueError) as exc:
            raise ValueError("Lipinski 阈值必须是可转换为数值的配置") from exc
        if any(not math.isfinite(value) for value in lipinski_values.values()):
            raise ValueError("Lipinski 阈值必须是有限数值")
        if any(lipinski_values[key] < 0 for key in ("mw_max", "hbd_max", "hba_max")):
            raise ValueError("Lipinski 的 MW/HBD/HBA 上限不能为负数")
        if max_allowed < 0:
            raise ValueError("Lipinski max_allowed_violations 不能为负数")
    veber = filters.get("veber", {})
    if veber.get("enabled"):
        require_keys(veber, ["tpsa_max", "rotatable_bonds_max"], "Veber 配置")
        try:
            veber_values = {key: float(veber[key]) for key in ("tpsa_max", "rotatable_bonds_max")}
        except (TypeError, ValueError) as exc:
            raise ValueError("Veber 阈值必须是可转换为数值的配置") from exc
        if any(not math.isfinite(value) or value < 0 for value in veber_values.values()):
            raise ValueError("Veber 的 TPSA/rotatable_bonds 上限必须是非负有限数值")

    config_dir = config_path.parent.resolve()
    output_dir = resolve_path(str(config["output_dir"]), config_dir)
    if output_dir.exists():
        raise FileExistsError(f"输出目录已存在，拒绝覆盖：{output_dir}")

    normalized_sources: list[dict[str, Any]] = []
    seen_paths: set[Path] = set()
    for index, raw_source in enumerate(config["sources"], start=1):
        source = dict(raw_source)
        require_keys(source, ["path", "format"], f"sources[{index}]")
        path = resolve_path(str(source["path"]), config_dir)
        if not path.is_file():
            raise FileNotFoundError(f"输入文件不存在：{path}")
        if path in seen_paths:
            raise ValueError(f"同一个输入文件在 sources 中重复配置：{path}")
        seen_paths.add(path)
        fmt = str(source["format"]).lower()
        if fmt not in {"csv", "tsv", "smi", "xlsx", "sdf"}:
            raise ValueError(f"不支持的输入格式：{fmt}")
        static_library = str(source.get("source_library", "")).strip()
        mapped_library = str(source.get("source_library_column", "")).strip()
        if not static_library and not mapped_library:
            raise ValueError(
                f"sources[{index}] 必须显式提供 source_library 或 source_library_column"
            )
        if fmt in {"smi", "sdf"} and not static_library:
            raise ValueError(f"{fmt} 输入必须显式提供静态 source_library")
        if fmt in {"csv", "tsv", "xlsx"}:
            require_keys(source, ["id_column", "smiles_column"], f"sources[{index}]")
        if fmt == "xlsx":
            require_keys(source, ["sheet", "header_row"], f"sources[{index}]")
        if fmt == "smi":
            require_keys(source, ["has_header", "id_column", "smiles_column"], f"sources[{index}]")
            if not source["has_header"]:
                require_keys(source, ["column_count"], f"sources[{index}]")
        if fmt == "sdf":
            require_keys(source, ["id_property"], f"sources[{index}]")
        source["path"] = path
        source["format"] = fmt
        source["_source_index"] = index
        normalized_sources.append(source)
    partial_dirs = list(output_dir.parent.glob(f".{output_dir.name}.partial-*"))
    if partial_dirs:
        raise FileExistsError(
            f"检测到上次运行遗留的临时输出目录，请人工检查后处理：{partial_dirs}"
        )
    return output_dir, normalized_sources


def split_smiles(raw_smiles: str, split_pipe_annotation: bool) -> tuple[str, str, list[str]]:
    flags: list[str] = []
    main = raw_smiles.strip()
    if main != raw_smiles:
        flags.append("outer_whitespace_trimmed_in_smiles_main")
    annotation = ""
    if split_pipe_annotation and "|" in main:
        pipe_index = main.find("|")
        annotation = main[pipe_index:].strip()
        main = main[:pipe_index].strip()
        flags.append("pipe_annotation_split")
    return main, annotation, flags


def make_base_record(
    source: dict[str, Any], row_number: int, identifier: Any, smiles: Any,
    original: dict[str, Any], precheck_error: str = "", smiles_origin: str = "text_field",
) -> dict[str, Any]:
    raw_smiles = text_value(smiles)
    main, annotation, flags = split_smiles(raw_smiles, bool(source.get("split_pipe_annotation", False)))
    source_library = str(source.get("source_library", ""))
    if source.get("source_library_column"):
        source_library = text_value(original.get(str(source["source_library_column"]), source_library))
        if not source_library.strip() and not precheck_error:
            precheck_error = "empty_source_library"
    return {
        "source_library": source_library,
        "ID": text_value(identifier),
        "SMILES": raw_smiles,
        "smiles_raw": raw_smiles,
        "smiles_main": main,
        "smiles_annotation": annotation,
        "smiles_origin": smiles_origin,
        "source_file": str(source["path"]),
        "source_shard": text_value(source.get("source_shard", source["path"].parent.name)),
        "original_row_number": row_number,
        "input_format": source["format"],
        "original_record_json": compact_json(original),
        "precheck_error": precheck_error,
        "_pre_flags": flags,
    }


def iter_delimited(source: dict[str, Any], delimiter: str) -> Iterator[dict[str, Any]]:
    encoding = source.get("encoding", "utf-8-sig")
    with source["path"].open("r", encoding=encoding, newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter, restkey="__extra_fields__")
        fields = list(reader.fieldnames or [])
        if not fields or any(not str(field).strip() for field in fields):
            raise ValueError(f"{source['path']} 的表头含空列名，不能安全映射：{fields}")
        source["_observed_headers"] = fields
        mapped_columns = [source["id_column"], source["smiles_column"]]
        if source.get("source_library_column"):
            mapped_columns.append(source["source_library_column"])
        for column in mapped_columns:
            if column not in fields:
                raise ValueError(f"{source['path']} 缺少指定列 {column!r}；实际列：{fields}")
        for row_number, row in enumerate(reader, start=2):
            precheck_errors: list[str] = []
            if row.get("__extra_fields__") is not None:
                precheck_errors.append("delimited_row_has_extra_fields")
            if row.get(source["id_column"]) is None:
                precheck_errors.append("missing_ID_cell")
            if row.get(source["smiles_column"]) is None:
                precheck_errors.append("missing_SMILES_cell")
            yield make_base_record(
                source, row_number, row.get(source["id_column"]), row.get(source["smiles_column"]), row,
                ";".join(precheck_errors),
            )


def iter_smi(source: dict[str, Any]) -> Iterator[dict[str, Any]]:
    """读取严格映射的空白分隔 SMI；默认仅接受两列，避免猜测多列语义。"""
    encoding = source.get("encoding", "utf-8-sig")
    comment_prefixes = tuple(source.get("comment_prefixes", []))
    has_header = bool(source["has_header"])
    id_spec = source["id_column"]
    smiles_spec = source["smiles_column"]
    column_count = int(source.get("column_count", 2))
    if column_count != 2:
        raise ValueError("空白分隔 .smi 当前仅安全支持两列；多列文件请先明确转换为 CSV/TSV")

    with source["path"].open("r", encoding=encoding, newline="") as handle:
        header: list[str] | None = None
        for row_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip() or (comment_prefixes and line.lstrip().startswith(comment_prefixes)):
                continue
            if has_header and header is None:
                header = line.split()
                if len(header) != 2 or id_spec not in header or smiles_spec not in header:
                    raise ValueError(
                        f"{source['path']} 的 SMI 表头与配置不一致：表头={header}, "
                        f"ID={id_spec!r}, SMILES={smiles_spec!r}"
                    )
                source["_observed_headers"] = header
                continue
            parts = line.rsplit(None, 1)
            if len(parts) != 2:
                yield make_base_record(
                    source, row_number, "", "", {"raw_line": line}, "smi_column_split_failed"
                )
                continue
            if has_header:
                assert header is not None
                original = {header[0]: parts[0], header[1]: parts[1]}
                identifier, smiles = original[id_spec], original[smiles_spec]
            else:
                id_index, smiles_index = int(id_spec), int(smiles_spec)
                if {id_index, smiles_index} != {0, 1}:
                    raise ValueError("两列无表头 SMI 的 id_column/smiles_column 必须是 0 和 1")
                source["_observed_headers"] = ["column_0", "column_1"]
                original = {"column_0": parts[0], "column_1": parts[1]}
                identifier, smiles = parts[id_index], parts[smiles_index]
            yield make_base_record(source, row_number, identifier, smiles, original)


def iter_xlsx(source: dict[str, Any]) -> Iterator[dict[str, Any]]:
    try:
        from openpyxl import load_workbook
    except ImportError as exc:
        raise RuntimeError("读取 XLSX 需要 openpyxl") from exc

    workbook = load_workbook(source["path"], read_only=True, data_only=True)
    try:
        if source["sheet"] not in workbook.sheetnames:
            raise ValueError(f"工作表不存在：{source['sheet']!r}；实际：{workbook.sheetnames}")
        worksheet = workbook[source["sheet"]]
        header_row = int(source["header_row"])
        header_values = next(worksheet.iter_rows(min_row=header_row, max_row=header_row, values_only=True))
        headers = [text_value(value).strip() for value in header_values]
        if not headers or any(not header for header in headers):
            raise ValueError(f"Excel 表头含空列名，不能安全映射：{headers}")
        if len(headers) != len(set(headers)):
            raise ValueError(f"Excel 表头含重复名称，不能安全映射：{headers}")
        source["_observed_headers"] = headers
        mapped_columns = [source["id_column"], source["smiles_column"]]
        if source.get("source_library_column"):
            mapped_columns.append(source["source_library_column"])
        for column in mapped_columns:
            if column not in headers:
                raise ValueError(f"Excel 缺少指定列 {column!r}；实际列：{headers}")
        id_index = headers.index(source["id_column"])
        smiles_index = headers.index(source["smiles_column"])
        for row_number, values in enumerate(
            worksheet.iter_rows(min_row=header_row + 1, values_only=True), start=header_row + 1
        ):
            if not any(value is not None and text_value(value).strip() for value in values):
                continue
            original = {headers[i] or f"unnamed_{i + 1}": text_value(value) for i, value in enumerate(values)}
            identifier = values[id_index] if id_index < len(values) else None
            smiles = values[smiles_index] if smiles_index < len(values) else None
            record = make_base_record(source, row_number, identifier, smiles, original)
            if isinstance(identifier, (int, float)):
                record["_pre_flags"].append("numeric_excel_id_leading_zero_may_be_unrecoverable")
            yield record
    finally:
        workbook.close()


def iter_sdf(source: dict[str, Any]) -> Iterator[dict[str, Any]]:
    supplier = Chem.SDMolSupplier(str(source["path"]), sanitize=False, removeHs=False, strictParsing=True)
    id_property = str(source["id_property"])
    for record_index, molecule in enumerate(supplier, start=1):
        if molecule is None:
            yield make_base_record(
                source, record_index, "", "", {"sdf_record_index": record_index},
                "sdf_molblock_parse_failed", "sdf_molblock",
            )
            continue
        properties = molecule.GetPropsAsDict(includePrivate=True, includeComputed=False)
        identifier = molecule.GetProp(id_property) if molecule.HasProp(id_property) else ""
        try:
            smiles = Chem.MolToSmiles(molecule, canonical=False, isomericSmiles=True)
            error = ""
        except Exception as exc:  # RDKit 对损坏 mol block 的异常类型不统一
            smiles, error = "", f"sdf_to_smiles_failed:{type(exc).__name__}"
        original = {"sdf_record_index": record_index, "properties": properties}
        yield make_base_record(source, record_index, identifier, smiles, original, error, "sdf_molblock")


def iter_source(source: dict[str, Any]) -> Iterator[dict[str, Any]]:
    if source["format"] == "csv":
        yield from iter_delimited(source, source.get("delimiter", ","))
    elif source["format"] == "tsv":
        yield from iter_delimited(source, source.get("delimiter", "\t"))
    elif source["format"] == "smi":
        yield from iter_smi(source)
    elif source["format"] == "xlsx":
        yield from iter_xlsx(source)
    elif source["format"] == "sdf":
        yield from iter_sdf(source)


def parse_and_apply_fragment_policy(row: dict[str, Any], policy: str) -> dict[str, Any]:
    flags = list(row.pop("_pre_flags", []))
    row.update({field: "" for field in QC_FIELDS})
    row["multifragment_policy"] = policy
    row["contains_multifragment"] = False
    row["excluded_by_policy"] = False

    if not row["smiles_main"].strip():
        row["rdkit_status"] = "empty"
        row["rdkit_parse_reason"] = row["precheck_error"] or "empty_smiles_main"
        set_rdkit_error(row, "precheck", "EmptyStructure", row["rdkit_parse_reason"])
        flags.append("empty_structure")
        row["excluded_by_policy"] = True
        row["structure_flags"] = ";".join(ordered_unique(flags))
        row["_mol"] = None
        return row
    if row["precheck_error"]:
        row["rdkit_status"] = "failed"
        row["rdkit_parse_reason"] = row["precheck_error"]
        set_rdkit_error(row, "precheck", "InputFormatError", row["precheck_error"])
        flags.append("input_format_error")
        row["excluded_by_policy"] = True
        row["structure_flags"] = ";".join(ordered_unique(flags))
        row["_mol"] = None
        return row

    try:
        molecule, parse_logs = rdkit_call(
            lambda: Chem.MolFromSmiles(row["smiles_main"], sanitize=False)
        )
        if molecule is None:
            set_rdkit_error(
                row, "parse", "MolFromSmilesReturnedNone",
                "RDKit MolFromSmiles returned None", parse_logs,
            )
            raise ValueError("MolFromSmiles_returned_none")
        problems = chemistry_problem_text(molecule)
        try:
            _, sanitize_logs = rdkit_call(lambda: Chem.SanitizeMol(molecule))
        except Exception as exc:
            diagnostics = "; ".join(ordered_unique([problems, sanitize_logs]))
            set_rdkit_error(row, "sanitize", type(exc).__name__, str(exc), diagnostics)
            raise
    except Exception as exc:
        row["rdkit_status"] = "failed"
        row["rdkit_parse_reason"] = f"rdkit_parse_or_sanitize_failed:{type(exc).__name__}:{exc}"
        if not row["rdkit_error_stage"]:
            set_rdkit_error(row, "parse_or_sanitize", type(exc).__name__, str(exc))
        flags.append("rdkit_parse_failed")
        row["excluded_by_policy"] = True
        row["structure_flags"] = ";".join(ordered_unique(flags))
        row["_mol"] = None
        return row

    fragment_count = len(Chem.GetMolFrags(molecule))
    is_multi = fragment_count > 1
    row["rdkit_status"] = "parsed"
    row["rdkit_parse_reason"] = ""
    row["rdkit_diagnostics"] = ""
    row["fragment_count"] = fragment_count
    row["contains_multifragment"] = is_multi
    working_molecule = molecule
    if is_multi:
        flags.append("multifragment")
        if policy == "exclude":
            row["excluded_by_policy"] = True
        elif policy == "largest_fragment":
            chooser = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
            working_molecule = chooser.choose(molecule)
            row["structure_transform"] = "largest_fragment_prefer_organic"
    if not row["excluded_by_policy"]:
        row["working_smiles"] = Chem.MolToSmiles(
            working_molecule, canonical=False, isomericSmiles=True
        )
    row["structure_flags"] = ";".join(ordered_unique(flags))
    row["_mol"] = working_molecule if not row["excluded_by_policy"] else None
    return row


def generate_identity_and_calculate(row: dict[str, Any]) -> dict[str, Any]:
    row.update({field: "" for field in STRUCTURE_FIELDS + PROPERTY_FIELDS + PROPERTY_STATUS_FIELDS})
    molecule = row.get("_mol")
    if molecule is None:
        return row
    try:
        identity_values, identity_logs = rdkit_call(
            lambda: {
                "canonical_smiles": Chem.MolToSmiles(
                    molecule, canonical=True, isomericSmiles=False
                ),
                "isomeric_smiles": Chem.MolToSmiles(
                    molecule, canonical=True, isomericSmiles=True
                ),
                "InChIKey": Chem.MolToInchiKey(molecule),
            }
        )
        row.update(identity_values)
        if not row["InChIKey"]:
            raise ValueError("empty_InChIKey")
        if identity_logs:
            row["rdkit_diagnostics"] = identity_logs
        row["structure_identity_status"] = "success"
    except Exception as exc:
        row["structure_identity_status"] = "failed"
        row["structure_identity_reason"] = f"identity_generation_failed:{type(exc).__name__}:{exc}"
        set_rdkit_error(row, "identity_generation", type(exc).__name__, str(exc), row.get("rdkit_diagnostics", ""))
        return row

    try:
        properties, property_logs = rdkit_call(
            lambda: {
                "molecular_weight": round(Descriptors.MolWt(molecule), 4),
                "logP": round(Crippen.MolLogP(molecule), 4),
                "HBD": Lipinski.NumHDonors(molecule),
                "HBA": Lipinski.NumHAcceptors(molecule),
                "TPSA": round(rdMolDescriptors.CalcTPSA(molecule), 4),
                "rotatable_bonds": Lipinski.NumRotatableBonds(molecule),
                "formal_charge": Chem.GetFormalCharge(molecule),
                "heavy_atoms": molecule.GetNumHeavyAtoms(),
                "rings": rdMolDescriptors.CalcNumRings(molecule),
            }
        )
        row.update(properties)
        if property_logs:
            row["rdkit_diagnostics"] = property_logs
        row["property_calculation_status"] = "success"
    except Exception as exc:
        row["property_calculation_status"] = "failed"
        row["property_calculation_reason"] = f"descriptor_failed:{type(exc).__name__}:{exc}"
        set_rdkit_error(row, "descriptor_calculation", type(exc).__name__, str(exc), row.get("rdkit_diagnostics", ""))
    return row


def without_internal(row: dict[str, Any]) -> dict[str, Any]:
    return {key: value for key, value in row.items() if not key.startswith("_")}


def deduplicate(rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        groups[row["InChIKey"]].append(row)
    unique_rows: list[dict[str, Any]] = []
    audit_rows: list[dict[str, Any]] = []
    for inchikey, group in groups.items():
        representative = dict(group[0])
        sources = ordered_unique(str(row["source_library"]) for row in group)
        ids = ordered_unique(str(row["ID"]) for row in group)
        source_records = [
            {
                "source_library": row["source_library"], "ID": row["ID"],
                "source_file": row["source_file"], "original_row_number": row["original_row_number"],
                "SMILES": row["SMILES"], "original_record_json": row["original_record_json"],
            }
            for row in group
        ]
        representative.update(
            {
                "duplicate_count": len(group),
                "source_libraries": " | ".join(sources),
                "source_IDs": " | ".join(ids),
                "source_libraries_json": compact_json(sources),
                "source_IDs_json": compact_json(ids),
                "source_records_json": compact_json(source_records),
                "dedup_representative_input_row": group[0]["_pipeline_row"],
            }
        )
        unique_rows.append(representative)
        if len(group) > 1:
            for member in group:
                audit = dict(member)
                audit.update(
                    {
                        "dedup_group_InChIKey": inchikey,
                        "dedup_group_size": len(group),
                        "dedup_action": "kept_representative" if member is group[0] else "merged_duplicate",
                        "dedup_representative_input_row": group[0]["_pipeline_row"],
                        "dedup_representative_source_library": group[0]["source_library"],
                        "dedup_representative_ID": group[0]["ID"],
                    }
                )
                audit_rows.append(audit)
    return unique_rows, audit_rows


def build_id_quality_audit(rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """审计空 ID、来源库内重复 ID 和跨来源库重复 ID；不把它们当作结构重复。"""
    empty_rows = [row for row in rows if not str(row.get("ID", "")).strip()]
    within_groups: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    global_groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        identifier = str(row.get("ID", "")).strip()
        if not identifier:
            continue
        within_groups[(str(row["source_library"]), identifier)].append(row)
        global_groups[identifier].append(row)

    audit_rows: list[dict[str, Any]] = []
    for row in empty_rows:
        output = dict(row)
        output.update({"id_issue": "empty_ID", "id_scope": "record", "id_group_size": 1})
        audit_rows.append(output)
    for group in within_groups.values():
        if len(group) < 2:
            continue
        for row in group:
            output = dict(row)
            output.update({"id_issue": "duplicate_ID_within_source_library", "id_scope": "source_library", "id_group_size": len(group)})
            audit_rows.append(output)
    cross_source_groups = 0
    for group in global_groups.values():
        if len({str(row["source_library"]) for row in group}) < 2:
            continue
        cross_source_groups += 1
        for row in group:
            output = dict(row)
            output.update({"id_issue": "same_ID_across_source_libraries", "id_scope": "all_sources", "id_group_size": len(group)})
            audit_rows.append(output)

    stats = {
        "empty_ID_record_count": len(empty_rows),
        "duplicate_ID_within_source_library_group_count": sum(1 for group in within_groups.values() if len(group) > 1),
        "cross_source_library_duplicate_ID_group_count": cross_source_groups,
    }
    return audit_rows, stats


def property_statistics(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    def percentile(values: list[float], fraction: float) -> float:
        position = (len(values) - 1) * fraction
        lower, upper = math.floor(position), math.ceil(position)
        return values[lower] if lower == upper else values[lower] + (values[upper] - values[lower]) * (position - lower)

    output: list[dict[str, Any]] = []
    for field in PROPERTY_FIELDS:
        values: list[float] = []
        for row in rows:
            try:
                value = float(row[field])
                if math.isfinite(value):
                    values.append(value)
            except (KeyError, TypeError, ValueError):
                pass
        values.sort()
        if not values:
            output.append({"property": field, "valid_count": 0, "invalid_count": len(rows)})
            continue
        stats = {
            "property": field, "valid_count": len(values), "invalid_count": len(rows) - len(values),
            "mean": statistics.fmean(values), "std_population": statistics.pstdev(values),
            "min": values[0], "p01": percentile(values, 0.01), "p05": percentile(values, 0.05),
            "p25": percentile(values, 0.25), "median": percentile(values, 0.5),
            "p75": percentile(values, 0.75), "p95": percentile(values, 0.95),
            "p99": percentile(values, 0.99), "max": values[-1],
        }
        output.append({key: round(value, 4) if isinstance(value, float) else value for key, value in stats.items()})
    return output


def rdkit_error_statistics(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """按错误阶段/类型/文本汇总，便于快速定位失败模式。"""
    groups: Counter[tuple[str, str, str, str]] = Counter()
    for row in rows:
        stage = str(row.get("rdkit_error_stage", ""))
        exc_type = str(row.get("rdkit_exception_type", ""))
        message = str(row.get("rdkit_exception_message", ""))
        diagnostics = str(row.get("rdkit_diagnostics", ""))
        if stage or exc_type or message or diagnostics:
            groups[(stage, exc_type, message, diagnostics)] += 1
    return [
        {
            "error_stage": key[0],
            "exception_type": key[1],
            "exception_message": key[2],
            "rdkit_diagnostics": key[3],
            "record_count": count,
        }
        for key, count in sorted(groups.items())
    ]


def apply_pains(rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], int]:
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    catalog = FilterCatalog.FilterCatalog(params)
    free, flagged, audit = [], [], []
    for row in rows:
        # 使用已经成功计算性质的内部分子对象，避免再次解析并引入不一致。
        molecule = row.get("_mol") or Chem.MolFromSmiles(row["isomeric_smiles"])
        matches = list(catalog.GetMatches(molecule)) if molecule is not None else []
        names = ordered_unique(match.GetDescription() for match in matches)
        sets = ordered_unique(
            match.GetProp("FilterSet") if match.HasProp("FilterSet") else ""
            for match in matches
        )
        output = dict(row)
        output.update(
            {"pains_status": "flagged" if names else "free", "pains_match_count": len(names),
             "pains_rule_names": ";".join(names), "pains_filter_sets": ";".join(sets)}
        )
        (flagged if names else free).append(output)
        for match in matches:
            audit.append(
                {"InChIKey": row["InChIKey"], "source_libraries": row["source_libraries"],
                 "source_IDs": row["source_IDs"], "pains_rule_name": match.GetDescription(),
                 "pains_filter_set": match.GetProp("FilterSet")}
            )
    return free, flagged, audit, catalog.GetNumEntries()


def apply_threshold_filter(
    rows: list[dict[str, Any]], thresholds: dict[str, float], max_violations: int, prefix: str,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    passed, flagged, audit = [], [], []
    pass_label = "usable" if prefix == "lipinski" else "pass"
    for row in rows:
        violations: list[str] = []
        for field, maximum in thresholds.items():
            try:
                value = float(row[field])
                if not math.isfinite(value) or value > maximum:
                    violations.append(field)
            except (KeyError, TypeError, ValueError):
                violations.append(field)
        is_pass = len(violations) <= max_violations
        output = dict(row)
        output.update(
            {f"{prefix}_status": pass_label if is_pass else "flagged",
             f"{prefix}_violation_count": len(violations),
             f"{prefix}_violation_reasons": ";".join(violations)}
        )
        (passed if is_pass else flagged).append(output)
        for field in violations:
            audit.append(
                {"InChIKey": row["InChIKey"], "source_libraries": row["source_libraries"],
                 "source_IDs": row["source_IDs"], "rule": field,
                 "observed_value": row.get(field, ""), "maximum_allowed": thresholds[field]}
            )
    return passed, flagged, audit


def _run() -> int:
    global _ACTIVE_STAGING_DIR
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=Path, help="JSON 配置文件")
    parser.add_argument("--dry-run", action="store_true", help="只验证映射和计数，不写文件")
    parser.add_argument("--limit", type=int, default=0, help="测试时限制总记录数；0 表示不限制")
    args = parser.parse_args()

    config_path = args.config.resolve()
    config = json.loads(config_path.read_text(encoding="utf-8-sig"))
    output_dir, sources = validate_config(config, config_path)
    max_records = int(config.get("execution", {}).get("max_records_in_memory", 500000))
    if max_records < 1:
        raise ValueError("execution.max_records_in_memory 必须大于 0")

    input_hashes_before = {str(source["path"]): sha256_file(source["path"]) for source in sources}
    records: list[dict[str, Any]] = []
    per_source_counts: Counter[str] = Counter()
    per_source_file_counts: Counter[str] = Counter()
    for source in sources:
        for record in iter_source(source):
            records.append(record)
            per_source_counts[str(record["source_library"])] += 1
            per_source_file_counts[str(record["source_file"])] += 1
            if len(records) > max_records:
                raise RuntimeError(
                    f"记录数超过内存安全上限 {max_records}；请分片处理或显式调整配置，不要冒险耗尽内存"
                )
            if args.limit and len(records) >= args.limit:
                break
        if args.limit and len(records) >= args.limit:
            break

    dry_summary = {
        "dry_run": args.dry_run,
        "input_count": len(records),
        "source_counts": dict(per_source_counts),
        "source_file_counts": dict(per_source_file_counts),
        "source_inspection": [
            {
                "path": str(source["path"]),
                "format": source["format"],
                "sheet": source.get("sheet", ""),
                "header_row": source.get("header_row", ""),
                "id_column": source.get("id_column", ""),
                "smiles_column": source.get("smiles_column", ""),
                "source_library": source.get("source_library", ""),
                "source_library_column": source.get("source_library_column", ""),
                "observed_headers": source.get("_observed_headers", []),
                "records_read": per_source_file_counts.get(str(source["path"]), 0),
            }
            for source in sources
        ],
        "output_dir": str(output_dir),
        "output_dir_exists": output_dir.exists(),
        "multifragment_policy": config.get("multifragment_policy", "flag_only"),
        "filters_enabled": {
            name: bool(config.get("filters", {}).get(name, {}).get("enabled", False))
            for name in ("pains", "lipinski", "veber")
        },
        "writes_performed": False,
    }
    if args.dry_run:
        print(json.dumps(dry_summary, ensure_ascii=False, indent=2))
        return 0

    # 先写入同级临时目录；只有所有输出、哈希和 manifest 都成功后才提交。
    final_output_dir = output_dir
    final_output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging_dir = final_output_dir.parent / f".{final_output_dir.name}.partial-{os.getpid()}"
    if staging_dir.exists():
        raise FileExistsError(f"临时输出目录已存在，拒绝覆盖：{staging_dir}")
    staging_dir.mkdir(parents=False, exist_ok=False)
    _ACTIVE_STAGING_DIR = staging_dir
    output_dir = staging_dir
    extracted_dir = output_dir / "extracted"
    processed_dir = output_dir / "processed"
    reports_dir = output_dir / "reports"
    generated: list[dict[str, Any]] = []

    def record_output(path: Path, row_count: int | None = None) -> None:
        generated.append({"path": str(path.relative_to(output_dir)), "row_count": row_count})

    # 提取层保留规范字段和完整原始记录 JSON；每个来源独立输出，再合并。
    write_csv(extracted_dir / "all_extracted.csv", BASE_FIELDS, records)
    record_output(extracted_dir / "all_extracted.csv", len(records))
    for source_index, source in enumerate(sources, start=1):
        source_rows = [row for row in records if row["source_file"] == str(source["path"])]
        source_label = str(source.get("source_library") or source.get("source_library_column"))
        path = extracted_dir / f"{source_index:02d}_{safe_slug(source_label)}.csv"
        write_csv(path, BASE_FIELDS, source_rows)
        record_output(path, len(source_rows))

    policy = config.get("multifragment_policy", "flag_only")
    id_audit_rows, id_audit_stats = build_id_quality_audit(records)
    processed_rows: list[dict[str, Any]] = []
    for pipeline_row, row in enumerate(records, start=1):
        row["_pipeline_row"] = pipeline_row
        processed_rows.append(generate_identity_and_calculate(parse_and_apply_fragment_policy(row, policy)))

    write_csv(processed_dir / "all_records_qc.csv", ALL_FIELDS, map(without_internal, processed_rows))
    record_output(processed_dir / "all_records_qc.csv", len(processed_rows))
    empty_rows = [row for row in processed_rows if row["rdkit_status"] == "empty"]
    failed_rows = [row for row in processed_rows if row["rdkit_status"] == "failed"]
    parsed_rows = [row for row in processed_rows if row["rdkit_status"] == "parsed"]
    multi_rows = [row for row in parsed_rows if row["contains_multifragment"]]
    work_rows = [row for row in parsed_rows if not row["excluded_by_policy"]]
    identity_generation_failures = [
        row for row in work_rows if row["structure_identity_status"] == "failed"
    ]
    property_failures = [
        row for row in work_rows
        if row["structure_identity_status"] == "success" and row["property_calculation_status"] == "failed"
    ]
    property_rows = [
        row for row in work_rows
        if row["structure_identity_status"] == "success" and row["property_calculation_status"] == "success"
    ]

    audit_sets = [
        ("empty_structures.csv", empty_rows), ("invalid_records.csv", failed_rows),
        ("multifragment_records.csv", multi_rows),
        ("identity_generation_failures.csv", identity_generation_failures),
        ("property_calculation_failures.csv", property_failures),
    ]
    for filename, rows in audit_sets:
        path = reports_dir / filename
        write_csv(path, ALL_FIELDS, map(without_internal, rows))
        record_output(path, len(rows))

    rdkit_errors = rdkit_error_statistics(processed_rows)
    rdkit_error_path = reports_dir / "rdkit_error_summary.csv"
    write_csv(
        rdkit_error_path,
        ["error_stage", "exception_type", "exception_message", "rdkit_diagnostics", "record_count"],
        rdkit_errors,
    )
    record_output(rdkit_error_path, len(rdkit_errors))

    id_audit_path = reports_dir / "id_quality_audit.csv"
    write_csv(
        id_audit_path,
        BASE_FIELDS + ["id_issue", "id_scope", "id_group_size"],
        map(without_internal, id_audit_rows),
    )
    record_output(id_audit_path, len(id_audit_rows))

    properties_path = processed_dir / "structure_properties.csv"
    write_csv(properties_path, ALL_FIELDS, map(without_internal, property_rows))
    record_output(properties_path, len(property_rows))

    unique_rows, duplicate_audit = deduplicate(property_rows)
    aggregate_fields = [
        "duplicate_count", "source_libraries", "source_IDs", "source_libraries_json",
        "source_IDs_json", "source_records_json", "dedup_representative_input_row",
    ]
    unique_fields = ALL_FIELDS + aggregate_fields
    duplicate_fields = ALL_FIELDS + [
        "dedup_group_InChIKey", "dedup_group_size", "dedup_action",
        "dedup_representative_input_row", "dedup_representative_source_library",
        "dedup_representative_ID",
    ]
    unique_path = processed_dir / "unique_structures.csv"
    duplicate_path = reports_dir / "duplicate_structures.csv"
    write_csv(unique_path, unique_fields, map(without_internal, unique_rows))
    write_csv(duplicate_path, duplicate_fields, map(without_internal, duplicate_audit))
    record_output(unique_path, len(unique_rows))
    record_output(duplicate_path, len(duplicate_audit))

    stats = property_statistics(unique_rows)
    stats_fields = [
        "property", "valid_count", "invalid_count", "mean", "std_population", "min",
        "p01", "p05", "p25", "median", "p75", "p95", "p99", "max",
    ]
    stats_path = reports_dir / "property_statistics.csv"
    write_csv(stats_path, stats_fields, stats)
    record_output(stats_path, len(stats))

    property_source_counts = Counter(str(row["source_library"]) for row in property_rows)
    unique_source_coverage: Counter[str] = Counter()
    for row in unique_rows:
        for source_library in json.loads(str(row["source_libraries_json"])):
            unique_source_coverage[str(source_library)] += 1
    formal_charge_distribution = Counter(str(row["formal_charge"]) for row in unique_rows)

    filters = config.get("filters", {})
    filter_summary: dict[str, Any] = {}
    current_rows = unique_rows
    current_fields = unique_fields
    if filters.get("pains", {}).get("enabled"):
        free, flagged, audit, catalog_count = apply_pains(current_rows)
        fields = current_fields + ["pains_status", "pains_match_count", "pains_rule_names", "pains_filter_sets"]
        for filename, rows, report in (
            ("pains_free.csv", free, False), ("pains_flagged.csv", flagged, False),
            ("pains_rule_matches.csv", audit, True),
        ):
            path = (reports_dir if report else processed_dir) / filename
            write_csv(path, list(audit[0].keys()) if report and audit else (fields if not report else ["InChIKey", "source_libraries", "source_IDs", "pains_rule_name", "pains_filter_set"]), rows)
            record_output(path, len(rows))
        filter_summary["pains"] = {"input": len(current_rows), "free": len(free), "flagged": len(flagged), "catalog_entry_count": catalog_count}
        current_rows, current_fields = free, fields

    lipinski = filters.get("lipinski", {})
    if lipinski.get("enabled"):
        thresholds = {
            "molecular_weight": float(lipinski["mw_max"]), "logP": float(lipinski["logp_max"]),
            "HBD": float(lipinski["hbd_max"]), "HBA": float(lipinski["hba_max"]),
        }
        max_violations = int(lipinski["max_allowed_violations"])
        usable, flagged, audit = apply_threshold_filter(current_rows, thresholds, max_violations, "lipinski")
        fields = current_fields + ["lipinski_status", "lipinski_violation_count", "lipinski_violation_reasons"]
        for filename, rows, report in (
            ("lipinski_usable.csv", usable, False), ("lipinski_flagged.csv", flagged, False),
            ("lipinski_violations.csv", audit, True),
        ):
            path = (reports_dir if report else processed_dir) / filename
            audit_fields = ["InChIKey", "source_libraries", "source_IDs", "rule", "observed_value", "maximum_allowed"]
            write_csv(path, audit_fields if report else fields, rows)
            record_output(path, len(rows))
        filter_summary["lipinski"] = {"input": len(current_rows), "usable": len(usable), "flagged": len(flagged), "thresholds": thresholds, "max_allowed_violations": max_violations}
        current_rows, current_fields = usable, fields

    veber = filters.get("veber", {})
    if veber.get("enabled"):
        thresholds = {"TPSA": float(veber["tpsa_max"]), "rotatable_bonds": float(veber["rotatable_bonds_max"])}
        passed, flagged, audit = apply_threshold_filter(current_rows, thresholds, 0, "veber")
        fields = current_fields + ["veber_status", "veber_violation_count", "veber_violation_reasons"]
        for filename, rows, report in (
            ("veber_pass.csv", passed, False), ("veber_flagged.csv", flagged, False),
            ("veber_violations.csv", audit, True),
        ):
            path = (reports_dir if report else processed_dir) / filename
            audit_fields = ["InChIKey", "source_libraries", "source_IDs", "rule", "observed_value", "maximum_allowed"]
            write_csv(path, audit_fields if report else fields, rows)
            record_output(path, len(rows))
        filter_summary["veber"] = {"input": len(current_rows), "pass": len(passed), "flagged": len(flagged), "thresholds": thresholds}

    # 多片段是 parsed 的子集，不参与 input = parsed + failed + empty 的互斥守恒式。
    summary = {
        "input_count": len(processed_rows),
        "source_file_counts": dict(per_source_file_counts),
        "source_inspection": [
            {
                "path": str(source["path"]),
                "format": source["format"],
                "sheet": source.get("sheet", ""),
                "header_row": source.get("header_row", ""),
                "id_column": source.get("id_column", ""),
                "smiles_column": source.get("smiles_column", ""),
                "source_library": source.get("source_library", ""),
                "source_library_column": source.get("source_library_column", ""),
                "observed_headers": source.get("_observed_headers", []),
                "records_read": per_source_file_counts.get(str(source["path"]), 0),
            }
            for source in sources
        ],
        "id_quality": id_audit_stats,
        "source_library_input_counts": dict(sorted(per_source_counts.items())),
        "source_library_property_success_counts": dict(sorted(property_source_counts.items())),
        "source_library_unique_coverage_counts": dict(sorted(unique_source_coverage.items())),
        "formal_charge_distribution_unique": dict(sorted(formal_charge_distribution.items())),
        "parsed_count": len(parsed_rows), "parse_failed_count": len(failed_rows), "empty_count": len(empty_rows),
        "parse_conservation_ok": len(processed_rows) == len(parsed_rows) + len(failed_rows) + len(empty_rows),
        "multifragment_count_among_parsed": len(multi_rows), "multifragment_policy": policy,
        "fragment_policy_excluded_count": sum(bool(row["excluded_by_policy"]) for row in parsed_rows),
        "work_library_count": len(work_rows),
        "identity_generation_failure_count": len(identity_generation_failures),
        "property_failure_count": len(property_failures), "property_success_count": len(property_rows),
        "rdkit_error_group_count": len(rdkit_errors),
        "unique_structure_count": len(unique_rows), "merged_duplicate_record_count": len(property_rows) - len(unique_rows),
        "duplicate_group_count": len({row["dedup_group_InChIKey"] for row in duplicate_audit}),
        "filters": filter_summary,
        "identity_policy": {
            "canonical_smiles": "canonical=True, isomericSmiles=False",
            "isomeric_smiles": "canonical=True, isomericSmiles=True",
            "deduplication_key": "full InChIKey",
            "stereo_note": "specified stereochemistry is encoded; unspecified stereochemistry remains unspecified",
        },
        "descriptor_definitions": {
            "molecular_weight": "RDKit Descriptors.MolWt; average molecular weight",
            "logP": "RDKit Crippen.MolLogP",
            "HBD": "RDKit Lipinski.NumHDonors",
            "HBA": "RDKit Lipinski.NumHAcceptors",
            "TPSA": "RDKit rdMolDescriptors.CalcTPSA",
            "rotatable_bonds": "RDKit Lipinski.NumRotatableBonds default definition",
            "formal_charge": "sum of atom formal charges",
            "heavy_atoms": "molecule.GetNumHeavyAtoms",
            "rings": "RDKit rdMolDescriptors.CalcNumRings; SSSR ring count",
        },
        "chemical_transformations": {
            "neutralization": False, "tautomer_canonicalization": False,
            "largest_fragment": policy == "largest_fragment",
        },
        "chemical_standardization_performed": False,
        "raw_inputs_modified": False,
        "rdkit_version": rdBase.rdkitVersion,
        "python_version": sys.version,
        "rdkit_environment": {
            "rdkit_version": rdBase.rdkitVersion,
            "rdkit_build": getattr(rdBase, "rdkitBuild", ""),
            "rdkit_module_path": str(getattr(rdkit_package, "__file__", "")),
            "python_executable": sys.executable,
            "python_version": sys.version,
            "inchi_key_function_available": hasattr(Chem, "MolToInchiKey"),
        },
    }
    summary_path = reports_dir / "quality_summary.json"
    write_json(summary_path, summary)
    record_output(summary_path)

    input_hashes_after = {str(source["path"]): sha256_file(source["path"]) for source in sources}
    if input_hashes_before != input_hashes_after:
        raise RuntimeError("运行期间检测到原始输入文件哈希变化；结果不可视为可复现")

    for item in generated:
        item["sha256"] = sha256_file(output_dir / item["path"])
    manifest = {
        "schema_version": 1,
        "run_id": datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ"),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "config_path": str(config_path), "config_sha256": sha256_file(config_path),
        "input_sha256": input_hashes_after, "output_dir": str(final_output_dir),
        "generated_files": generated, "summary": summary,
        "rollback_scope": "only files listed in generated_files and this manifest inside output_dir",
    }
    manifest_path = output_dir / "run_manifest.json"
    write_json(manifest_path, manifest)
    staging_dir.rename(final_output_dir)
    _ACTIVE_STAGING_DIR = None
    print(json.dumps({"output_dir": str(final_output_dir), **summary}, ensure_ascii=False, indent=2))
    return 0


def main() -> int:
    try:
        return _run()
    except Exception:
        # 只删除本次运行登记的临时目录，不触碰原始输入或既有正式输出。
        if _ACTIVE_STAGING_DIR is not None and _ACTIVE_STAGING_DIR.exists():
            shutil.rmtree(_ACTIVE_STAGING_DIR)
        raise


if __name__ == "__main__":
    raise SystemExit(main())
