# 配置契约

正式执行使用JSON配置。相对路径以配置文件所在目录为基准。

## 最小示例

```json
{
  "input": "protonation_run/eligible_for_3d.csv",
  "output_dir": "ligand_3d_pdbqt_run_001"
}
```

## 完整示例

```json
{
  "input": "protonation_run/eligible_for_3d.csv",
  "output_dir": "ligand_3d_pdbqt_run_001",
  "columns": {
    "id": "protomer_id",
    "smiles": "selected_protonated_isomeric_smiles",
    "explicit_h_smiles": "fully_explicit_protonated_isomeric_smiles",
    "embedding_eligible": "embedding_eligible",
    "3d_eligibility": "3d_eligibility",
    "expected_route": "optimization_route"
  },
  "accepted_3d_eligibility": ["standard_3d_ready", "eligible_with_warning"],
  "random_seed": 61453,
  "num_conformers": 5,
  "prune_rms_threshold": 0.5,
  "embed_max_iterations": 1000,
  "use_random_coords_fallback": true,
  "mmff_max_iterations": 500,
  "uff_max_iterations": 1000,
  "uff_fallback_on_mmff_nonconvergence": true,
  "require_forcefield_convergence": true,
  "minimum_atom_separation": 0.35,
  "minimum_coordinate_span": 0.5,
  "charge_sum_tolerance": 0.15,
  "meeko": {
    "charge_model": "gasteiger",
    "rigid_macrocycles": false,
    "add_index_map": true
  },
  "progress_interval": 100
}
```

## 参数含义

- `input`：上游 `eligible_for_3d.csv`。
- `output_dir`：必须不存在；脚本不会覆盖旧运行。
- `columns`：适配字段名称；标准上游输出无需修改。
- `accepted_3d_eligibility`：只允许标准队列，默认两种成功状态。
- `random_seed`：基础种子；脚本结合 `protomer_id` 派生逐记录稳定种子。
- `num_conformers`：每个 protomer 请求的 ETKDGv3 构象数，默认 `5`；RMSD 去重后实际生成数可以更少。设为 `1` 可作为快速模式，但不再执行多构象比较。
- `prune_rms_threshold`：ETKDGv3 构象近重复去除阈值，单位 Å，默认 `0.5`。
- `embed_max_iterations`：ETKDGv3嵌入最大迭代。
- `use_random_coords_fallback`：常规ETKDGv3失败后是否尝试随机坐标回退。
- `mmff_max_iterations` / `uff_max_iterations`：优化迭代上限。
- `uff_fallback_on_mmff_nonconvergence`：MMFF94s有参数但未收敛时是否继续UFF。
- `require_forcefield_convergence`：最终力场没有任何已收敛构象时是否阻断标准输出；默认 `true`。设为 `false` 时才允许选择最低能未收敛构象，并强制标记复核警告。
- `minimum_atom_separation`：不同原子近重叠阈值，单位Å。
- `minimum_coordinate_span`：防止全部坐标塌缩的最低最大跨度，单位Å。
- `charge_sum_tolerance`：PDBQT部分电荷总和与形式电荷允许差值。
- `meeko.charge_model`：默认 `gasteiger`；更改模型必须记录并验证。
- `meeko.rigid_macrocycles`：是否保持宏环刚性；默认使用Meeko宏环处理。
- `meeko.add_index_map`：应保持 `true`，用于结果结构恢复和审计。
- `progress_interval`：进度输出间隔；`0`表示不输出周期进度。

## 执行

```text
python scripts/ligand_3d_pdbqt.py --config run_config.json --dry-run
python scripts/ligand_3d_pdbqt.py --config run_config.json --limit 5
python scripts/ligand_3d_pdbqt.py --config run_config.json
```

先运行 `--dry-run` 检查依赖、字段和ID唯一性，再以小样本验证。正式运行必须使用新的输出目录；失败时临时目录会自动清理。
