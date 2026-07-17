# 执行配置契约

配置使用 JSON，`schema_version` 固定为 1。相对路径以配置文件所在目录解析。`output_dir` 必须尚不存在。

## 最小 CSV 示例

```json
{
  "schema_version": 1,
  "output_dir": "./run_001",
  "multifragment_policy": "flag_only",
  "sources": [
    {
      "path": "./input.csv",
      "format": "csv",
      "source_library": "User supplied library",
      "id_column": "ID",
      "smiles_column": "SMILES",
      "split_pipe_annotation": false
    }
  ],
  "filters": {
    "pains": {"enabled": false},
    "lipinski": {"enabled": false},
    "veber": {"enabled": false}
  }
}
```

## 带管道注释且含来源列的 CSV

仅当已确认管道后的文本是供应商附加注释时启用拆分：

```json
{
  "path": "mixed_vendor_library.csv",
  "format": "csv",
  "source_library_column": "source_library",
  "id_column": "ID",
  "smiles_column": "SMILES",
  "split_pipe_annotation": true
}
```

若配置 `source_library_column`，该列中每一行的非空值就是该记录的来源标签；空来源会作为输入错误进入审计。若不配置该项，则必须提供静态 `source_library`。当不同来源需要不同多片段或过滤政策时，应拆分为不同运行；仅在政策相同的情况下使用混合来源文件。

## 空白分隔的两列 SMI

有表头：

```json
{
  "path": "library_part_001.smi",
  "format": "smi",
  "source_library": "Library batch 001",
  "has_header": true,
  "smiles_column": "smiles",
  "id_column": "compound_id",
  "split_pipe_annotation": false
}
```

无表头时：

```json
{
  "path": "library.smi",
  "format": "smi",
  "source_library": "Explicit source name",
  "has_header": false,
  "column_count": 2,
  "smiles_column": 0,
  "id_column": 1
}
```

空白分隔 SMI 仅安全支持两列。多列文件先明确分隔符和字段语义，再转换为 CSV/TSV。

## XLSX

XLSX 读取需要额外安装 `openpyxl`；缺少时执行器会停止并报告依赖错误，不会把工作簿猜测为其他格式。

```json
{
  "path": "library.xlsx",
  "format": "xlsx",
  "source_library": "Vendor library name",
  "sheet": "Compound List",
  "header_row": 1,
  "id_column": "ID",
  "smiles_column": "SMILES",
  "split_pipe_annotation": false
}
```

## SDF

```json
{
  "path": "library.sdf",
  "format": "sdf",
  "source_library": "SDF source name",
  "id_property": "_Name",
  "split_pipe_annotation": false
}
```

SDF 的 `SMILES` 是由 mol block 派生的表示，不是原文件中的原始 SMILES；`smiles_origin` 会明确记录这一点，原 SDF 文件与属性 JSON 保留追溯。

## 多片段政策

```json
"multifragment_policy": "flag_only"
```

允许值：

- `flag_only`：默认，不改结构；记录保留在性质/去重工作库并带有多片段标记，供后续按政策分流。
- `exclude`：从性质/去重工作库排除，保留审计。
- `largest_fragment`：显式结构变换，使用 RDKit `LargestFragmentChooser(preferOrganic=True)`。

## 可选过滤

阈值必须显式给出；下面只是配置格式示例，不是通用推荐：

```json
{
  "pains": {"enabled": true},
  "lipinski": {
    "enabled": true,
    "mw_max": 500,
    "logp_max": 5,
    "hbd_max": 5,
    "hba_max": 10,
    "max_allowed_violations": 1
  },
  "veber": {
    "enabled": true,
    "tpsa_max": 140,
    "rotatable_bonds_max": 10
  }
}
```

启用多个过滤时，通用脚本按 PAINS-free → Lipinski usable → Veber pass 顺序传递；每个上游全集和 flagged 集均保留。

## 资源安全

```json
"execution": {"max_records_in_memory": 500000}
```

该脚本为内存内去重实现。超过上限会主动停止。百万级以上库应先分片验证，再采用磁盘数据库或外部排序实现全局去重。
