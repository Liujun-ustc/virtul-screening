# 数据契约与质量控制

## 输入

必需映射：

```text
ID, isomeric_smiles, InChIKey, rdkit_status
```

保留所有上游字段，包括 `source_library`、聚合来源/ID、原始 SMILES、性质和筛选标记。聚合来源字段不是硬性必需；已有字段原样向下传递。

标准技能接口约定：`chemical-library-cleaning` 的成功记录使用 `rdkit_status=parsed`，本技能默认接受该值。若输入来自其他流程，必须通过 `valid_rdkit_statuses` 显式声明其成功值。

## 交接排除

| 情况 | 默认处置 | 原因代码 |
|---|---|---|
| RDKit 状态不在有效集合 | 排除 | `rdkit_not_valid` |
| SMILES 或 InChIKey 缺失 | 排除 | `missing_structure_identity` |
| 交接时 RDKit 解析失败 | 排除 | `handoff_rdkit_parse_failed` |
| 未解决多片段 | 排除 | `multifragment_unresolved` |
| 金属、无机物或自由基 | 按显式配置排除 | `metal_unresolved` 等 |
| 阻断型结构标记 | 按配置排除 | `blocking_structure_flag` |

若允许多片段、金属、无机物或自由基进入复核，只标记 `chemical_entity_review=true`；不能称为已去盐、单一实体或标准 3D 输入，也不能混入 `eligible_for_3d.csv`。

## 质子化谱系

必须逐 `parent_record_id` 调用 Dimorphite-DL。每个唯一状态至少包含：

```text
parent_record_id, parent_isomeric_smiles,
protomer_id, protomer_number,
generated_protonated_smiles, protonated_isomeric_smiles,
protonation_state_key, state_InChIKey,
candidate_count_raw, candidate_count_unique,
raw_output_order, raw_variant_count,
variant_limit_reached, state_matches_parent,
ph_min, ph_max, precision, max_variants
```

`protonation_state_key` 由规范化 isomeric SMILES 生成，用于区分本轮具体状态。`state_InChIKey` 只作为附加身份信息；标准 InChI 可能规范化部分质子化差异，不能替代状态键。

## 选择与不确定性

- 唯一候选且未达到状态上限：`protonation_uncertain=false`。
- 多个唯一候选：无论选择母体状态还是第一条输出，`protonation_uncertain=true`。
- 达到 `max_variants`：保守标记 `variant_limit_reached=true` 和 `protonation_uncertain=true`。
- `all` 模式：保留全部唯一候选；若母体存在多个候选，每行仍保留 `protonation_uncertain=true`，表示真实状态选择未被唯一确定。

Dimorphite-DL 输出没有概率或能量排名。“第一条”只是可复现的用户策略。

## 已指定立体化学继承 QC

Dimorphite-DL 在本流程中只枚举同一母体在指定 pH 参数下的质子化状态，不枚举 R/S、E/Z 或互变异构体。立体 QC 只是确认输入中已有信息未被软件解析或格式往返意外丢失，不构成新的立体处理步骤。对每个生成状态比较母体和状态的：

```text
defined_atom_stereo_count
defined_carbon_stereo_count
defined_noncarbon_stereo_count
defined_double_bond_stereo_count
stereo_graph_match
stereo_chiral_match
stereo_inheritance_status
```

不要直接比较 SMILES 中 `@` 与 `@@` 的文字，因为 canonical 原子顺序改变时符号可能改变而实际构型不变。优先检查已定义碳手性/E/Z 计数，并在图可比时用 RDKit `HasSubstructMatch(..., useChirality=True)` 验证。

- `preserved`：已定义立体在可比图上匹配；
- `not_applicable`：母体和状态都没有已定义立体；
- `preserved_representation_changed`：计数保留，但正常质子化后的价态/电荷表示阻止直接图匹配；仍视为继承通过，不作为立体问题警告；
- `review_noncarbon_stereo_changed`：N/P/S 等非碳立体发生变化；进入人工复核；
- `failed_carbon_or_double_bond_stereo_count_changed` 或 `failed_defined_stereo_mismatch`：不得进入标准 3D 队列。

未指定立体中心只用 `unspecified_stereo_count` 标记，不自动补全，也不因该标记单独排除第一轮 3D 生成。

## AddHs 与显式氢往返

对每个保留状态：

1. 解析 `selected_protonated_isomeric_smiles`；
2. 执行 `Chem.AddHs`；
3. 写出 `fully_explicit_protonated_isomeric_smiles`；
4. 使用 `SmilesParserParams.removeHs=False` 重新解析；
5. 比较 AddHs 前后显式氢数量，只有一致才算成功。

同时输出不含 3D 坐标的 `eligible_for_3d_explicit_h_2d.sdf`。下游必须以 `removeHs=False` 读取。显式氢 SMILES 只用于可审计交接；默认 SMILES 解析不会自动保留这些氢。

## 3D 前资格

`embedding_eligible=true` 表示通过二维结构、化学实体和 AddHs/往返检查，可以尝试 ETKDGv3；它不保证嵌入成功。

`MMFFHasAllMoleculeParams` 与 `UFFHasAllMoleculeParams` 只决定优化路线：

```text
MMFF94s 可用 → optimization_route=MMFF94s
否则 UFF 可用 → optimization_route=UFF_fallback
两者均不可用 → optimization_route=forcefield_unavailable
```

标准交接文件 `eligible_for_3d.csv` 只包含 `standard_3d_ready` 和 `eligible_with_warning`。无力场路线者进入 `embedding_only_review.csv`，由用户决定是否使用其他优化方法或只做嵌入测试。

## 最低输出

```text
protonation_input.csv
protonation_excluded.csv
protonated_states_all.csv
protonated_states_selected.csv
protonation_parent_failures.csv
protonation_state_failures.csv
protonated_explicit_h_qc.csv
stereo_inheritance_review.csv
eligible_for_3d.csv
embedding_only_review.csv
chemical_entity_review.csv
excluded_from_3d.csv
eligible_for_3d_explicit_h_2d.sdf
protonation_qc_summary.json
```

检查计数守恒：

```text
质子化输入 + 交接排除 = 原始二维输入
成功产生状态的母体 + 质子化失败母体 = 质子化输入
AddHs/QC 成功 + AddHs/QC 失败 = 保留状态数
```

单一模式还要检查每个成功母体恰有一条保留状态；全部模式检查保留状态数等于规范化去重后的全部状态数。

## 科学边界

- Dimorphite-DL 枚举的是其模型和 pH 参数下的候选电离状态，不等于完整互变异构体或微观状态分布。
- 三级酰胺属于 Dimorphite-DL 2.x 官方已知风险结构；标记后进入人工或替代工具复核，尤其是最终命中物。
- 未指定立体化学只做警告，不在此技能中自动枚举或补全。
- 质子化必须继承输入中已经指定的稳定碳手性和 E/Z；立体继承失败进入复核队列，不可静默送入标准 3D 队列。
- 完整 InChIKey 是结构身份哈希，只能反映输入中已有的立体层；它不可逆，也不能从未指定构型推断 R/S 或 E/Z。
- 对接 top hits 应重新审查 protomer、互变异构体、立体化学和实验缓冲液 pH。
