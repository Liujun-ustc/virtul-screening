---
name: ligand-protonation-handoff
description: Prepare a cleaned 2D small-molecule library for 3D ligand generation. Use after chemical-library-cleaning has produced valid isomeric SMILES and before conformer generation, PDBQT conversion, or docking. Apply an auditable handoff gate, enumerate pH-dependent states with Dimorphite-DL one parent at a time, require a user choice between one retained state or all generated states, add explicit hydrogens with RDKit, and classify structures for ETKDGv3 embedding and MMFF94s/UFF optimization.
---

# 配体质子化与 3D 前交接

将已清洗的二维库转化为可审计的质子化、显式氢配体库，并判定哪些记录可进入 3D 构象生成。本技能不生成 3D 坐标、不生成 PDBQT，也不进行对接。

开始前阅读 [数据契约与 QC](references/data-contract-and-qc.md)；建立运行配置时阅读 [配置契约](references/config-schema.md)。正式执行器是 `scripts/protonation_handoff.py`，回归测试是 `scripts/self_test.py`。

## 不可变原则

- 将上游原始 SMILES、`isomeric_smiles`、完整 `InChIKey`、来源、ID 和筛选标记视为只读；只生成新目录。
- 不静默中和、去盐、选最大碎片、规范化互变异构体或补全未指定立体化学。
- 使用 `isomeric_smiles` 作为母体输入，保留为 `parent_isomeric_smiles`；不要用可能丢失立体信息的普通 canonical SMILES 替代。
- Dimorphite-DL 只负责当前 pH 参数下的候选质子化状态；继承输入中已指定的 R/S、E/Z，不把质子化描述为立体异构体或互变异构体枚举。
- 逐母体调用 Dimorphite-DL，并立即附加 `parent_record_id`；不要把多母体输入的展平输出事后猜回来源。
- 记录 pH、`precision`、`max_variants`、工具版本、状态上限命中、输入哈希和计数守恒。
- 将“保留第一个状态”描述为规模控制启发式，不解释为最稳定、占比最高或结合最好的状态。

## 工作流

### 1. 建立交接 QC

仅让 RDKit 状态有效、`isomeric_smiles`/完整 `InChIKey` 非空且符合已声明化学实体政策的记录进入质子化。直接承接 `chemical-library-cleaning` 时，标准成功状态是 `rdkit_status=parsed`，本执行器默认接受该值；其他上游状态命名必须通过 `valid_rdkit_statuses` 显式覆盖。默认排除未解决的多片段、金属、无机物和自由基，分别保留在 `protonation_excluded.csv`。

若上游聚合来源列不存在，保留已有单一来源字段即可；不要为了满足固定表头而伪造来源。保留全部输入列，并新增交接字段。

### 2. 先取得用户选择

若当前请求尚未明确，先询问：

1. 目标 pH 范围、`precision` 和 `max_variants`；
2. protomer 保存策略：
   - `single_parent_preferred`：每个母体保留一个状态；
   - `all`：保留当前参数和上限内生成的全部唯一状态。

不要擅自替用户选择保存策略。选择后写入 JSON 配置，再运行脚本。

### 3. 枚举并选择状态

对每个母体单独调用 Dimorphite-DL。用 RDKit 重新解析每个输出，以 canonical isomeric SMILES 在母体内部去重，同时保留原始输出顺序和文本。

对每个生成状态只执行立体继承 QC，不重新分辨、补全或枚举立体异构体。默认预期是 Dimorphite-DL 在原母体立体结构上仅改变质子和电荷。QC 统计母体与状态中已经定义的碳手性、非碳手性和 E/Z；在重原子图可直接比较时使用 RDKit `useChirality=True` 验证。不要按 `@`/`@@` 文本是否相同判断反转，因为 canonical 原子顺序变化可以改变符号而不改变构型。

- 已定义碳手性或 E/Z 数量变化，或同一图仅在忽略手性时匹配：标记 `failed_*`，不得进入标准 3D 队列；
- 正常质子化导致价态/电荷表示不能直接图匹配，但已定义立体数量保留：标记 `preserved_representation_changed`，视为立体继承通过，不解释为产生了新立体异构体；
- 非碳立体发生变化：标记 `review_noncarbon_stereo_changed`，进入人工复核；
- 输入没有指定的潜在立体中心仍只记录 `unspecified_stereo_count`，不自动枚举。

`single_parent_preferred` 执行：

```text
只有一个唯一状态
→ 直接保留，protonation_uncertain=false

有多个唯一状态
→ 若母体规范化状态存在：保留母体状态
→ 否则：保留第一条唯一输出
→ 无论选择哪一个，protonation_uncertain=true
```

达到 `max_variants` 时保守标记 `variant_limit_reached=true` 和 `protonation_uncertain=true`。`all` 模式也要保留母体映射；一个母体对应多行并不代表多个供应商化合物。

对三级酰胺记录 `dimorphite_known_issue_tertiary_amide=true`，作为 Dimorphite-DL 2.x 已知局限的复核提示；不要因此自动修改结构。完整 InChIKey 与 `isomeric_smiles` 只保留输入中已指定的立体化学，不能推断未指定构型；后续以 `unspecified_stereo_count` 明确标记潜在未指定的原子或双键立体信息。

### 4. 选择后 AddHs

仅对按策略保留的状态运行 `Chem.AddHs`。同时保存：

```text
selected_protonated_isomeric_smiles
fully_explicit_protonated_isomeric_smiles
```

将显式氢 SMILES 用 `SmilesParserParams.removeHs=False` 重新解析，验证显式氢数往返一致。默认 `MolFromSmiles` 会移除显式氢，因此未经该验证的显式氢文本不能作为可靠交接。
同时比较 AddHs 前状态与显式氢往返后的去氢结构，确认已定义碳手性和 E/Z 未因格式往返而丢失。

### 5. 分离嵌入资格和优化资格

分别记录：

```text
embedding_eligible
mmff94s_parameterized
uff_parameterized
optimization_route
3d_eligibility
```

分类规则：

- `standard_3d_ready`：可嵌入，MMFF94s 或 UFF 可用，无需额外警告；
- `eligible_with_warning`：可嵌入且有力场路线，但存在质子化、立体化学或工具已知问题警告；
- `embedding_only_review`：结构可尝试 ETKDGv3，但 MMFF94s/UFF 均不支持；不混入标准队列；
- `chemical_entity_review`：用户允许了多片段、金属、无机物或自由基进入复核；不混入标准队列；
- `stereo_inheritance_review`：已指定碳手性/E/Z 丢失、反转，或非碳立体发生变化；不混入标准队列；
- `excluded_from_3d`：解析、sanitize、AddHs、显式氢往返或化学实体政策失败。

MMFF/UFF 参数缺失不等同于 ETKDGv3 不能嵌入。真正的 ETKDGv3 成功与否仍由下一阶段实际运行结果决定。

### 6. 交付给 3D 阶段

正式标准队列使用 `eligible_for_3d.csv`。若下游读取 `fully_explicit_protonated_isomeric_smiles`，必须设置 `removeHs=False`；若读取 `eligible_for_3d_explicit_h_2d.sdf`，必须使用 `SDMolSupplier(..., removeHs=False)`。

项目中已经验证过的另一条稳健路线是：从 `selected_protonated_isomeric_smiles` 重新解析，在 3D 脚本内立即 `AddHs`，再运行 ETKDGv3。两条路线都可用，但不能声称默认 SMILES 解析会保留显式氢。

## 执行

先预检，再运行小样本，最后执行整库：

```text
python scripts/protonation_handoff.py --config run_config.json --dry-run
python scripts/protonation_handoff.py --config run_config.json --limit 100
python scripts/protonation_handoff.py --config run_config.json
```

每次使用全新的输出目录。执行完成后报告输入、排除、成功母体、唯一状态、保留状态、AddHs、标准 3D 队列、力场复核、化学实体复核和失败队列的数量。不要把输出称为 docking-ready；它仍需实际 ETKDGv3、力场优化、3D QC 和格式转换。
