# Uni-Dock pose PDBQT 到 GNINA pose SDF 交接

## 目标

在不改变 Uni-Dock 已产生 pose 坐标的前提下，构建可供 GNINA `--score_only`、PLIP 或结构分析使用的 docked-pose SDF。该 SDF 必须同时具有：

- Uni-Dock 输出的 docked 3D 坐标；
- 来源质子化配体的键级、芳香性、形式电荷、已指定立体化学和显式氢；
- 可追溯的 `protomer_id`、输入 PDBQT、输出 pose PDBQT、pose rank 和 Vina score。

`--score_only` 是对已有 pose 重评分，而不是再次对接或优化 pose。

## Meeko 后的配体是什么

Meeko 读取经 3D QC 的 RDKit 分子，写出 PDBQT，并分配 AutoDock 原子类型、Gasteiger 部分电荷、可旋转键和扭转树。这个 PDBQT 的直接用途是作为 Vina/Uni-Dock 的配体输入；其原子序号和索引映射也用于将 dock 后坐标追溯到来源分子。

PDBQT 不应取代来源 SDF 作为化学结构真值：对接格式并不保存完整、可靠的键级和芳香性信息，且通常省略非极性氢。因此，不要把 `*_out.pdbqt` 直接转换为 SDF 后用于 GNINA 或化学分析。

## 必需文件及其角色

| 文件 | 在本交接中的作用 | 是否修改 |
| --- | --- | --- |
| `source_3d_qc.sdf` | 主化学拓扑模板；提供完整质子化结构、显式氢、键级、芳香性、形式电荷和立体化学。 | 只读 |
| `pdbqt/<protomer>.pdbqt` | 实际送入 Uni-Dock 的 Meeko PDBQT；提供输入原子序号和对接前坐标，用于可靠映射。 | 只读 |
| `pdbqt_manifest.csv` | 将 `protomer_id` 映射到输入 PDBQT 文件名/路径。 | 只读 |
| Uni-Dock `*_out.pdbqt` | 每个 `MODEL` 的 docked 原子坐标，及 `REMARK VINA RESULT` 中的评分/RMSD。 | 只读 |
| 本轮 Uni-Dock pose/score 表（若已生成） | 用于交叉核对输出文件、pose rank 和 Vina score；建议保留。 | 只读 |
| 受体 PDBQT | GNINA 实际重评分所需的受体；不参与配体拓扑重建。 | 只读 |

`ligands_3d_qc_pass.sdf` 是 PDBQT 成功集的便利副本，但 `source_3d_qc.sdf` 才是首选模板：它包含所有独立通过 3D QC 的配体，即使某条记录在后续 Meeko 步骤失败也保留该事实。

## 重建步骤

```text
source_3d_qc.sdf + 输入 Meeko PDBQT
        ↓  建立“PDBQT serial → 来源重原子索引”映射
Uni-Dock *_out.pdbqt 的每个 MODEL
        ↓  将 docked 重原子坐标写回来源拓扑
        ↓  在 docked 重原子几何周围重新生成显式氢
        ↓  结构与坐标 QC
docked_pose.sdf + pose manifest
        ↓
GNINA --score_only（不改变 pose）
```

实施时必须：

1. 用稳定的 `protomer_id` 或 manifest 中的 PDBQT 文件名关联记录；不要依赖供应商原始名称或含特殊字符的完整文件名。
2. 读取输入 PDBQT 的原子序号与对接前坐标。将其与 `source_3d_qc.sdf` 的**重原子**逐一映射；若使用 Meeko `REMARK INDEX MAP`，仍应核对原子数和元素一致。项目脚本可采用“相同元素 + 对接前坐标”的严格匹配作为独立验证。
3. 逐个读取输出 PDBQT 的 `MODEL`；每个模型都应包含 `REMARK VINA RESULT`、唯一原子序号和完整重原子集合。
4. 仅用输出 pose 的重原子坐标替换来源模板中的相应坐标；随后从更新后的重原子几何重新生成显式氢。不要把对接前来源 SDF 坐标误认为 docked pose。
5. 为每个 pose 写出 Vina score、pose rank、输入/输出文件路径、映射误差和 QC 状态。

## 必做 QC

- 输入 PDBQT、输出 pose 和来源 SDF 的重原子数一致；元素集合和映射完整。
- 每个输出 `MODEL` 均有唯一 serial，且含一个可解析的 Vina score。
- 重建后 isomeric SMILES、InChIKey、形式电荷和重原子数与来源质子化 SDF 一致。
- 写入坐标与输出 PDBQT 坐标的最大偏差在设定容差内。
- 重建后 SDF 可被 RDKit 再次读取、sanitize，并保留 3D 坐标与显式氢。

## 产物与边界

输出至少包括一个多记录 `docked_poses.sdf`、可选的单-pose SDF 文件，以及 `pose_manifest.csv`。这些记录是 GNINA 重评分和 PLIP 分析的正确配体输入。

不要在这里重新运行 ETKDG、重新选择 protomer、重新质子化、重新优化整个配体，或把 GNINA `--score_only` 误当成 redocking。若要重新采样或改变 pose，必须单独运行 docking/refinement 并明确记录。
