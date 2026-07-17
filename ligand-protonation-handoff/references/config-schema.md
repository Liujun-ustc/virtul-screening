# 配置契约

正式执行使用 JSON 配置，不在脚本中写死项目路径。最小示例：

```json
{
  "input": "cleaned_unique_library.csv",
  "output_dir": "protonation_handoff_run_001",
  "ph_min": 7.0,
  "ph_max": 8.0,
  "precision": 1.0,
  "max_variants": 128,
  "protomer_policy": "single_parent_preferred",
  "multifragment_policy": "exclude",
  "exclude_metals": true,
  "exclude_inorganic": true,
  "exclude_radicals": true,
  "valid_rdkit_statuses": ["parsed"],
  "blocking_structure_flags": [],
  "columns": {
    "id": "ID",
    "smiles": "isomeric_smiles",
    "inchikey": "InChIKey",
    "rdkit_status": "rdkit_status"
  }
}
```

## 必须由用户确认的参数

- `ph_min` / `ph_max`：建模 pH 范围；不要静默使用工具默认值。
- `precision`：Dimorphite-DL 的 pKa 精度因子。
- `max_variants`：每个母体的最大生成状态数；达到该数时视为可能截断。
- `protomer_policy`：只能是 `single_parent_preferred` 或 `all`。

`single_parent_preferred` 执行用户定义的规模控制策略：唯一状态直接保留；多状态时优先保留与母体规范化 isomeric SMILES 相同的状态，否则保留 Dimorphite-DL 第一条唯一状态。只要存在多个唯一候选或达到状态上限，`protonation_uncertain=true`。

`all` 保留当前参数和 `max_variants` 上限内生成的所有 RDKit 可解析、规范化去重后的状态。它不表示已穷尽全部真实微观状态。

无论选择哪种策略，都必须执行已指定立体化学继承 QC。`all` 模式尤其不能因为“全部保留”而放行丢失母体碳手性或 E/Z 的状态；这些状态进入 `stereo_inheritance_review.csv`。未指定立体信息只做警告，不在本技能中枚举。

## 化学实体政策

- `multifragment_policy=exclude`：默认；多片段进入 `protonation_excluded.csv`。
- `multifragment_policy=allow_review`：保留并送入 `chemical_entity_review.csv`，适用于明确批准的特殊项目；不能解释为已经去盐，也不会混入标准 3D 队列。
- `exclude_metals`、`exclude_inorganic`、`exclude_radicals`：控制是否阻止相应记录进入质子化。
- `blocking_structure_flags`：填写上游 `structure_flags` 中必须阻断的文本标记；空列表表示只保留标记、不据此排除。

`columns` 和 `valid_rdkit_statuses` 用于显式适配不同数据库的字段名称与成功状态值。不要在脚本中加入供应商名称、项目路径或固定记录数；每次运行都通过配置声明映射。若输入来自 `chemical-library-cleaning` 的标准输出，直接使用 `rdkit_status`，其成功值为 `parsed`；执行器缺省也接受 `parsed`。其他上游若使用 `valid`、`success` 等值，必须在配置中明确列出，不能靠猜测自动放行。

## 执行

```text
python scripts/protonation_handoff.py --config run_config.json --dry-run
python scripts/protonation_handoff.py --config run_config.json --limit 100
python scripts/protonation_handoff.py --config run_config.json
```

输出目录必须不存在。脚本先写同级临时目录，全部计数守恒和 QC 通过后再提交为最终目录。

## 3D 交接

`eligible_for_3d.csv` 和 `eligible_for_3d_explicit_h_2d.sdf` 均不含 3D 坐标。若使用 CSV 中的 `fully_explicit_protonated_isomeric_smiles`，下游必须这样读取：

```python
params = Chem.SmilesParserParams()
params.removeHs = False
mol = Chem.MolFromSmiles(explicit_h_smiles, params)
```

若使用 SDF，下游使用 `Chem.SDMolSupplier(path, removeHs=False)`，并在 ETKDGv3 前清除任何占位构象。项目现有 3D 脚本采用另一条同样可靠的路线：读取 `selected_protonated_isomeric_smiles` 后在内存中重新 `Chem.AddHs`，随后立即运行 ETKDGv3。
