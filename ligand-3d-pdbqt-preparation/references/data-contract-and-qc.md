# 数据契约与质量控制

## 输入接口

标准输入是 `ligand-protonation-handoff` 生成的 `eligible_for_3d.csv`。默认必需列：

```text
protomer_id
selected_protonated_isomeric_smiles
fully_explicit_protonated_isomeric_smiles
embedding_eligible
3d_eligibility
```

保留其他所有列，包括：

```text
parent_record_id, parent_isomeric_smiles, protonation_state_key,
state_InChIKey, protonation_uncertain, variant_limit_reached,
stereo_inheritance_status, source_library, source_libraries, source_IDs
```

允许通过配置改列名，但不要在脚本中写死供应商、项目路径或固定记录数。`protomer_id` 必须非空且唯一；一个母体在 `all` 策略下可有多个 protomer，每个 protomer 独立生成一个对接实体。

## 3D 输入复核

对每行执行：

1. 解析 `selected_protonated_isomeric_smiles`；
2. 记录 canonical isomeric SMILES、形式电荷和已指定立体信息；
3. 执行 `Chem.AddHs`；
4. 若显式氢 SMILES 非空，以 `SmilesParserParams.removeHs=False` 解析；
5. 比较上游显式氢数、去氢结构和形式电荷；
6. 清除任何输入构象。

交叉检查失败说明上下游接口不一致，不能通过重新加氢静默掩盖。

## 嵌入与优化状态

每条记录至少输出：

```text
embed_status, embed_method, embed_return_code, embed_seed,
conformers_requested, conformers_generated, embedded_conformer_ids,
mmff94s_available, uff_available, optimization_route_actual,
optimization_return_code, optimization_converged, optimized_energy,
selected_conformer_id, conformer_selection_policy,
final_forcefield_converged_count, final_forcefield_results_json,
geometry_qc_status, sdf_roundtrip_status
```

ETKDGv3失败后可以按配置使用随机坐标回退。该回退仍使用ETKDG参数和后续力场优化，并必须标记 `embedding_random_coords_fallback`。

默认每个 protomer 请求 5 个构象；RMSD 去重后实际生成数可以少于 5。MMFF94s/UFF 返回码 `0` 表示对应构象达到优化收敛标准。只在同一最终力场的已收敛构象集合中比较能量并选择最低者；不把 MMFF94s 能量和 UFF 能量直接混合排名。若 MMFF94s 没有任何已收敛构象且配置允许，才对全部构象执行 UFF 回退。最终仍无已收敛构象时默认失败；只有显式关闭收敛要求才可进入带警告复核路径。

## 3D结构QC

最低检查：

- 构象存在且标记为3D；
- 每个坐标为有限值；
- 最大原子间跨度高于最小阈值；
- 任意不同原子不出现低于阈值的近重叠；
- 分子可再次sanitize；
- 形式电荷与输入一致；
- 去氢canonical isomeric SMILES保持一致；
- 已指定碳手性和E/Z在SDF mol block往返后保持；
- SDF往返保留重原子数和显式氢数。

`ETKDGv3 + MMFF94s/UFF`提供合理起始几何。保留的是有限采样集合中的力场最低能已收敛构象，不证明它是溶液全局最低能构象或受体结合构象。对于宏环、高柔性分子或最终命中物，应考虑更多构象或专门构象采样。

## PDBQT QC

Meeko输出至少记录：

```text
meeko_version, charge_model, pdbqt_filename,
pdbqt_atom_count, pdbqt_heavy_atom_count, pdbqt_charge_sum,
formal_charge, charge_sum_delta, torsdof,
branch_count, endbranch_count, pdbqt_qc_status
```

PDBQT会合并非极性氢，因此总原子数可小于SDF；重原子数必须一致。Gasteiger部分电荷按PDBQT精度写出，电荷总和允许小的舍入误差。

## Meeko 前的 3D-QC 来源 SDF

`source_3d_qc.sdf` 在 ETKDGv3、力场优化、几何 QC 和带氢 SDF 往返均通过后立即写出，**早于** Meeko 参数化。每条记录包含完整化学拓扑、显式氢、最终选中的优化后 3D 坐标、上游来源字段，以及：

```text
source_3d_qc_status = passed
source_3d_qc_stage = pre_meeko
```

因此，后续即使 Meeko/PDBQT 失败，已通过独立 3D QC 的记录仍会保留在该文件中。该文件是 Uni-Dock 输出 PDBQT 坐标映射回完整分子拓扑、重建 docked-pose SDF 的模板；它含有的是**对接前**坐标，不能直接作为 GNINA `--score_only` 的 pose SDF。

## 最低输出

```text
ligand_3d_pdbqt_audit.csv
ligand_3d_pdbqt_success.csv
ligand_3d_pdbqt_failures.csv
source_3d_qc.sdf
ligands_3d_qc_pass.sdf
pdbqt/
pdbqt_manifest.csv
resolved_config.json
ligand_3d_pdbqt_summary.json
```

计数守恒：

```text
成功记录 + 失败记录 = 实际处理输入
3D QC 通过记录 = source_3d_qc.sdf 分子数
PDBQT 成功记录 = ligands_3d_qc_pass.sdf 分子数 = PDBQT文件数 = manifest行数
PDBQT 成功记录 <= 3D QC 通过记录 <= 实际处理输入
```

## 科学边界

- 不在本阶段重新选择质子化状态、互变异构体或立体异构体。
- 不因3D嵌入自动为原本未指定的手性中心赋予实验含义；保留上游警告。
- UFF回退是覆盖范围策略，不代表比MMFF94s更准确。
- Meeko扭转键识别是规则驱动的AutoDock参数化；宏环、共价配体和特殊元素仍需复核。
- PDBQT成功只证明配体输入准备通过，不证明受体、对接盒、采样强度或评分函数已经验证。
