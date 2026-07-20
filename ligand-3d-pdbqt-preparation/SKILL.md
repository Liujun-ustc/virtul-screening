---
name: ligand-3d-pdbqt-preparation
description: Generate docking-input 3D ligands and PDBQT files from ligand-protonation-handoff outputs. Use after eligible_for_3d.csv has been produced and before Vina, Uni-Dock, or AutoDock-GPU. Rebuild explicit hydrogens with RDKit, embed a reproducible ETKDGv3 conformer ensemble per retained protomer, optimize all conformers with MMFF94s and UFF fallback, retain the lowest-energy converged conformer, run geometry/stereochemistry/SDF round-trip QC, parameterize ligands with Meeko, validate charges and torsion trees, and preserve provenance in auditable manifests.
---

# 配体 3D 与 PDBQT 制备

将 `ligand-protonation-handoff` 的标准 2D 交接文件转换为经过 QC 的 3D SDF 和逐配体 PDBQT。本技能不选择质子化状态、不枚举立体异构体、不准备受体，也不执行对接。

开始前阅读 [数据契约与 QC](references/data-contract-and-qc.md)；建立配置时阅读 [配置契约](references/config-schema.md)。执行器是 `scripts/ligand_3d_pdbqt.py`，回归测试是 `scripts/self_test.py`。

## 不可变原则

- 只读取上游文件并写入全新输出目录；保留全部来源、ID、质子化和警告字段。
- 默认读取 `selected_protonated_isomeric_smiles` 后立即 `Chem.AddHs`。若存在 `fully_explicit_protonated_isomeric_smiles`，将其作为显式氢计数和重原子结构交叉检查，不依赖默认 SMILES 解析保留氢。
- 每个 `protomer_id` 默认请求 5 个可复现的 ETKDGv3 构象，优化全部已生成构象，并优先从已收敛构象中保留力场能量最低者；不要把该构象解释为溶液中的全局最低能或唯一生物活性构象。
- 优先使用 MMFF94s；仅在缺少参数、优化异常或配置允许的未收敛情况下使用 UFF。始终记录实际路线、返回码和能量。
- Meeko 只进行 AutoDock 参数化和 PDBQT 写出；它不生成 3D、不重新质子化，也不代替上游化学实体 QC。Meeko 后的 PDBQT 是 Vina/Uni-Dock 的“对接引擎输入”，不是最终化学结构档案；最终化学拓扑、键级、芳香性、立体化学和显式氢仍以 `source_3d_qc.sdf` 为准。
- 任何嵌入、优化、立体继承、坐标、SDF 往返、Meeko 或 PDBQT QC 失败均不得静默进入标准成功集。

## 工作流

### 1. 验证上游交接

使用 `eligible_for_3d.csv`。要求 `protomer_id` 唯一、质子化 SMILES 非空、`embedding_eligible=true`，且 `3d_eligibility` 属于配置允许的标准队列。拒绝把 `embedding_only_review`、`chemical_entity_review` 或 `stereo_inheritance_review` 自动混入。

### 2. 重建显式氢

解析 `selected_protonated_isomeric_smiles`，执行 `Chem.AddHs`，并与上游显式氢 SMILES比较氢数、重原子图、形式电荷和已指定立体化学。清除任何已有构象后再进入嵌入。

### 3. ETKDGv3 嵌入

按 `protomer_id` 派生稳定随机种子，默认请求 5 个 ETKDGv3 构象，并用 RMSD 阈值去除近重复构象；实际生成数可以少于请求数。常规嵌入未生成任何构象时，只有配置允许才使用 `useRandomCoords=True` 回退，并记录警告。不要用二维坐标或未经优化的随机坐标冒充标准 3D 输出。

### 4. 力场优化

执行：

```text
MMFF94s 参数完整 → MMFF94s 优化
MMFF94s 不可用/异常 → UFF 回退
MMFF94s 没有任何已收敛构象 → 按显式配置决定是否对全部构象执行 UFF 回退
最终存在已收敛构象 → 只在已收敛集合中选择最低能者
两者均不可用或最终没有已收敛构象 → 默认失败，不进入标准输出
```

随后删除未选构象，只把选中的一个构象交给 3D QC 和 Meeko。力场能量只用于同一 protomer、同一最终力场下的构象选择和异常检查，不用于不同分子间的结合能力排名。

### 5. 3D QC

验证坐标均为有限值、结构未塌缩、原子没有近乎重叠、形式电荷不变、已指定 R/S 与 E/Z 未丢失，并执行带氢 SDF mol block 往返。平面芳香分子仍是有效 3D 分子；不要要求所有原子具有非零 z 坐标。

3D QC 通过后、调用 Meeko 前，立即写入 `source_3d_qc.sdf`。它保留完整化学拓扑、显式氢、选中的优化后 3D 坐标及上游来源字段；后续可将 Uni-Dock pose PDBQT 的坐标映射回此模板，重建用于 GNINA `--score_only` 等步骤的 docked-pose SDF。它本身仍是**对接前**坐标，不能直接当作 docked pose 或 GNINA 重评分输入。

### 6. Meeko 与 PDBQT QC

使用 Meeko 分配 AutoDock 原子类型、部分电荷、可旋转键和扭转树，并写入 SMILES 与原子索引映射。检查：

- `ROOT`/`ENDROOT` 和唯一 `TORSDOF`；
- `BRANCH` 与 `ENDBRANCH` 数量配对；
- 坐标、部分电荷和原子类型可解析且有限；
- PDBQT 重原子数与 3D 分子一致；
- 部分电荷总和与形式电荷在配置容差内；
- SMILES 和索引映射备注存在。

### 7. Uni-Dock pose 到 GNINA pose SDF 的交接

将 `source_3d_qc.sdf` 视为后续 pose 重建的**化学拓扑模板**，将 Meeko 生成并实际送入 Uni-Dock 的单分子 PDBQT 视为**原子序号/对接输入记录**，将 Uni-Dock 输出的 `*_out.pdbqt` 视为**dock 后坐标和 Vina 分数来源**。不要把 PDBQT 直接转换为 SDF 后当作化学正确的 pose；应将输出 pose 的重原子坐标映射回来源 SDF，再重建显式氢并执行结构 QC。

需要为 GNINA `--score_only` 等下游步骤重建 pose SDF 时，读取 [Uni-Dock pose 到 GNINA SDF 交接](references/unidock-pose-to-gnina-sdf.md)。该步骤属于下游 pose 导出/重建，不在本 Skill 中自动执行。

## 执行

使用 JSON 配置，路径相对配置文件解析：

```text
python scripts/ligand_3d_pdbqt.py --config run_config.json --dry-run
python scripts/ligand_3d_pdbqt.py --config run_config.json --limit 100
python scripts/ligand_3d_pdbqt.py --config run_config.json
```

每次使用不存在的新输出目录。脚本先写同级临时目录，所有计数守恒和输出 QC 通过后再提交。

## 交付边界

标准交付包括：

- `source_3d_qc.sdf`：所有通过 3D 优化和 3D QC 的配体，在 Meeko 前写出；是后续 pose-SDF 重建的来源模板。
- `ligands_3d_qc_pass.sdf`、`pdbqt/` 与 `pdbqt_manifest.csv`：已同时通过 3D QC 和 Meeko/PDBQT QC 的对接输入成功集；其中单分子 PDBQT 与 manifest 还应保留到 pose-SDF 重建完成，以维持输入 PDBQT 原子序号、来源配体和 Uni-Dock 输出之间的可追溯映射。
- 成功/失败审计表和汇总 JSON。

PDBQT 成功集可进入 Vina/Uni-Dock 输入测试，但仍需受体、对接盒、redocking 验证和小规模试对接；不要仅凭 PDBQT 生成成功声称整个 docking protocol 已验证。
