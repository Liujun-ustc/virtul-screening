# 数据契约与质量控制

## 输出层级

| 层级 | 必须保留的内容 | 典型位置 |
|---|---|---|
| 原始输入 | 供应商原文件及其原始字段 | `raw/` |
| 提取层 | `source_library, ID, SMILES`；每库一份和合并一份 | `extracted/` |
| 解析层 | 原始 SMILES 副本、主体、注释、RDKit 状态与片段状态 | `processed/` |
| 结构层 | canonical/isomeric SMILES、完整 InChIKey、九项性质 | `processed/` |
| 去重层 | 唯一结构、聚合来源/ID、重复成员审计 | `processed/` + `reports/` |
| 过滤层 | 通过集、标记集、规则匹配或违反原因 | `processed/` + `reports/` |

## 字段契约

### 必须原样保留

```text
source_library,ID,SMILES
```

### 推荐的输入追溯字段

```text
source_file,source_shard,original_row_number
```

它们不是所有供应商文件都必须具备的原始字段；对分片 `.smi` 库，应在派生结果中记录文件名、分片目录和原始行号，确保每个结构可追溯回具体输入文件。

### 空白分隔 `.smi` 输入

常见两列分片格式为：

```text
smiles compound_id
Cn1c(=O)c2... CMPD0001
```

将第一列映射为 `SMILES`，第二列映射为 `ID`，并由清单或运行配置赋予 `source_library`。逐行从右侧按空白切分一次；记录格式异常行而不是跳过它们。不要以逗号读取此类文件，也不要把文件名误作化合物 ID。

### SMILES 处理后新增

```text
smiles_raw,smiles_main,smiles_annotation,
rdkit_status,rdkit_parse_reason,fragment_count,
contains_multifragment,structure_flags,
rdkit_error_stage,rdkit_exception_type,rdkit_exception_message,
rdkit_diagnostics
```

### 结构与性质后新增

```text
canonical_smiles,isomeric_smiles,InChIKey,
molecular_weight,logP,HBD,HBA,TPSA,rotatable_bonds,
formal_charge,heavy_atoms,rings
```

### 去重后新增

```text
duplicate_count,source_libraries,source_IDs,dedup_representative_input_row
```

来源聚合字段使用稳定且可读的分隔符，例如 ` | `；不要丢失原始行的 `source_library` 和 `ID`。

## 最低审计产物

每轮处理都至少保留一个 UTF-8 JSON 汇总，包含输入/输出路径、各阶段记录数、规则、RDKit 版本和“原始输入未修改”的声明。按需保留下列文件：

```text
<library>_extraction_summary.json
<library>_rdkit_summary.json
<library>_invalid_records.csv
<library>_empty_structure.csv
<library>_multifragment.csv
<library>_removed_records.csv
<library>_identity_generation_failures.csv
<library>_property_calculation_failures.csv
duplicate_structures.csv
<library>_quality_summary.json
rdkit_error_summary.csv
pains_rule_matches.csv
lipinski_violations.csv
veber_violations.csv
```

文件名可随项目调整，但语义不能丢失。

## 推荐的质量检查

1. 每个来源库：工作表/表头、非空记录、空 ID、空 SMILES、库内重复 ID。对 `.smi` 还检查两列切分失败行和清单内分片是否齐全。
2. 合并前后：每库记录数之和等于合并记录数；跨库重复 ID 只报告。
3. RDKit：解析成功、失败和空结构三类构成互斥守恒；多片段是解析成功记录的子集，不能再与前三类相加；失败原因可追溯。
4. 结构层：每个进入去重的记录都有 `canonical_smiles`、`isomeric_smiles` 与完整 `InChIKey`；失败项不混入唯一库。
5. 去重：唯一数 + 被合并记录数 = 去重输入数；重复成员审计涵盖所有重复组成员。
6. 性质：九项字段均可转换为数值；输出分位数和异常值计数，而不只给均值。
7. 过滤：通过数 + 标记数 = 输入数；多规则命中可导致“规则命中数”大于“命中分子数”，必须分别报告。

## 过滤政策模板

在报告中以结构化方式记录政策，例如：

```json
{
  "pains": {"catalog": "RDKit PAINS_A + PAINS_B + PAINS_C", "action": "flag_and_split"},
  "lipinski": {"mw_max": 500, "logp_max": 5, "hbd_max": 5, "hba_max": 10, "max_allowed_violations": 1},
  "veber": {"tpsa_max": 140, "rotatable_bonds_max": 10, "action": "flag_and_split"},
  "multifragment_policy": "flag_only",
  "standardization": {"neutralize": false, "tautomer_canonicalize": false}
}
```

这只是记录格式示例。阈值与允许违反数必须来自用户或项目协议；不要把示例当成对所有项目的默认筛选标准。

## 与下游的边界

本技能的最终产物是二维结构和元数据。将以下任务明确移交给下一阶段：互变异构体枚举、pH 相关质子化、三维构象生成、显式氢、格式转换为 PDBQT、指纹、相似性、药效团、docking、重评分与命中排序。

与 `ligand-protonation-handoff` 的标准接口字段为 `ID`、`isomeric_smiles`、完整 `InChIKey` 和 `rdkit_status`；可交接记录的成功状态值固定为 `parsed`。`isomeric_smiles` 和完整 InChIKey 保留输入中已经指定的立体化学，但不会补全未指定的 R/S 或 E/Z。
