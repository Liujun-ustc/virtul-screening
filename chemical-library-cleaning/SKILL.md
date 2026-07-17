---
name: chemical-library-cleaning
description: Build and clean small-molecule screening libraries from Excel, CSV, SMI, or SDF inputs. Use when inspecting source files, extracting ID/SMILES records, preserving provenance, validating RDKit structures, handling annotations and multi-fragment records, calculating descriptors, deduplicating, producing QC reports, or applying PAINS, Lipinski, and Veber filters before downstream screening. Excludes similarity screening, 3D preparation, protonation, docking, and hit ranking.
---

# 化合物库构建与清洗

## 概述

构建一个可追溯的二维小分子库，供后续虚拟筛选使用。此技能止于“清洗后的二维结构库、审计文件和交接说明”，不执行 active/decoy 构建、指纹相似性、三维构象、质子化、PDBQT、分子对接或候选物排序。

正式执行器位于 `scripts/library_pipeline.py`。配置文件使用 JSON；不要为了一个新项目复制并改写脚本，优先建立新的显式配置。`scripts/self_test.py` 是不接触用户项目数据的回归测试。

开始实际工作前，阅读 [数据契约与 QC 参考](references/data-contract-and-qc.md)。它定义了字段、审计文件和过滤政策的最低要求。

## 不可变原则

1. 原始输入只读。不要覆盖或修改 XLSX、CSV、SMI、SDF 和供应商原始字段；所有结果写入新文件。
2. 全程保留来源可追溯性。每条记录至少保留 `source_library`、原始 `ID` 与原始 `SMILES`；结构去重后保留所有来源库和所有原始 ID。
3. 不要静默丢弃记录。任何解析失败、空结构、多片段、结构身份生成失败、性质计算失败或规则命中，都要有独立审计表和明确原因。
4. 不要默认改变化学实体。除非用户明确要求，不中和、不去盐、不选最大片段、不规范化互变异构体，也不改变质子化状态；这些决定会影响下游对接。
5. 先分别处理各来源库，再合并。跨库 ID 重复不等于结构重复，不能据此直接删除；若输入已经是混合库，必须保留来源列并在配置中显式映射。
6. 过滤规则是项目政策，而不是普适真理。保存阈值、版本、输入文件、计数和结果去向；天然产物或药物库的命中应优先标记与分流，而不是不可逆删除。
7. 回滚时只删除当前步骤新生成的派生文件。绝不删除原始文件，也不清除先前步骤的审计证据。
8. 输出目录必须是新的、不存在的目录。脚本先写入同级临时目录，成功后才提交为最终目录；失败时只清理自己创建的临时目录。

## 适用边界与先决条件

确认用户的目标只是二维库构建/清洗。若请求延伸到指纹、相似性、活性分子、decoy、构象、质子化或 docking，在交付清洗库后停止，并说明这些属于下一阶段。

使用 Python 3 和 RDKit；读取 XLSX 时还需要 `openpyxl`，CSV、TSV、SMI 和 SDF 不依赖它。开始批处理前，应记录解释器路径、Python 版本和 RDKit 版本，并以一个小样本验证输入字段、输出位置和失败审计。最小数据可以只有 ID 与 SMILES，但配置仍必须提供明确的 `source_library`（或输入中的 `source_library_column`）；不能从文件名猜来源。

对 Excel 使用只读方式检查工作表、表头、实际非空记录数与候选 ID/SMILES 列。对 CSV/SMI/SDF，先检查编码、分隔符、表头和记录格式。原始文件不符合预期时，先报告映射方案，不要猜测后直接写出最终库。输入清单必须显式列出文件；不要递归扫描目录并自动混入文件。

遇到表头类似 `smiles compound_id` 的 `.smi` 分片时，把它识别为**空白分隔的两列文本**，而不是 CSV：按配置跳过并核对表头，逐行从右侧切分一次，映射结构列与 ID 列，并由配置或清单指定 `source_library`。保留 `source_file`、`source_shard` 和原始行号作为追溯字段。对于分片库，以输入清单或用户指定顺序逐个处理；不要递归扫描目录后把临时文件或清单外文件混入合并库。

## 标准工作流

### 1. 建立目录、清单与输入映射

推荐目录：

```text
library_root/
├─ raw/        # 原始供应商文件，只读
├─ extracted/  # 每个来源库的统一提取表与合并原始表
├─ processed/  # 派生的清洗、性质和过滤结果
└─ reports/    # JSON 汇总、异常与重复审计表
```

为每个输入文件记录文件名、大小、格式、来源库名称、工作表（如有）、表头行、ID 列、SMILES 列和实际记录数。输出每个来源库一张 CSV，字段固定为：

```text
source_library,ID,SMILES
```

合并后仍保留该三列；合并只是在 `extracted/` 生成新表，不能替代分库提取表。报告每库空 ID、空 SMILES、库内重复 ID，以及跨库重复 ID（只审计，不自动删除）。

`.smi` 输入的最小预检应报告：原始表头、非空数据行数、无法切分为两列的异常行、空 SMILES/ID、库内重复 ID、RDKit 抽样解析结果。大文件必须逐行读取；同时注意参考执行器的全局去重仍在内存中完成，必须遵守配置的记录数上限。

### 2. 保留原始 SMILES 并解析供应商注释

从原始 `SMILES` 派生而非替换下列字段：

```text
smiles_raw,smiles_main,smiles_annotation
```

`smiles_raw` 是未经修改的文本副本；`smiles_main` 是交给 RDKit 的主体；`smiles_annotation` 存放供应商的 `|...|` 等结构注释。保留原始 `SMILES` 列以便核查。不要把注释当成 RDKit 解析失败，也不要覆盖原始字段。

用 RDKit 对 `smiles_main` 解析，并输出 `rdkit_status`、`rdkit_parse_reason`、`fragment_count`、`contains_multifragment` 和 `structure_flags`。同时记录 `rdkit_error_stage`、异常类型、异常文本和 RDKit 日志/化学问题诊断；解析失败不能只写“invalid”。分别导出：全部记录、可解析记录、解析失败记录、空结构记录、多片段记录和结构异常汇总，并生成 `reports/rdkit_error_summary.csv`。

### 3. 建立可计算的工作库

由全部记录生成新的工作库。RDKit 解析成功、结构非空是进入结构身份与性质计算的必要条件；多片段是否保留由显式的 `multifragment_policy` 决定，不能把“单片段”写成所有项目的隐含要求。

多片段记录可能是盐、溶剂化物、共晶，也可能是真正的多组分实体；点号本身不能决定化学身份。通用默认是 `flag_only`：保留原结构并进入性质/去重工作库，但明确标记为多片段，不把它宣称为“已去盐的单一化合物”。若用户要求多片段不进入工作库，应显式选择 `exclude`；若选择 `largest_fragment`，必须把它视为有损结构变换并单独记录，不能称作“无损去盐”。

### 4. 生成结构身份和基础性质

对工作库基于 `smiles_main` 生成以下派生字段：

```text
canonical_smiles,isomeric_smiles,InChIKey,
molecular_weight,logP,HBD,HBA,TPSA,rotatable_bonds,
formal_charge,heavy_atoms,rings
```

`canonical_smiles` 用于不编码输入立体信息的稳定结构文本表示；`isomeric_smiles` 保留输入中已指定的手性和双键构型；完整 `InChIKey` 用于本默认流程的结构身份。它不是供应商 ID，也不是“生物活性键”；InChI 的标准化可能对部分质子化/互变异构情况产生相同或不同身份，因此本流程不宣称它能解决这些化学等价性问题。把 InChIKey 或性质计算失败单独导出，不能以空值继续进入去重或过滤。

执行器中的 `structure_properties.csv` 表示“成功生成结构身份并完成描述符计算的记录”；它不表示已经做过中和、去盐、互变异构体规范化或 pH 标准化。

此步骤不等于化学“中和标准化”：默认保留供应商提供的形式电荷、质子化状态与互变异构体。报告清楚 `chemical_standardization_performed: false`，除非确实执行了更强的标准化策略。

性质定义固定记录为：RDKit `Descriptors.MolWt`（平均分子量）、`Crippen.MolLogP`（RDKit 原子片段 cLogP）、RDKit Lipinski HBD/HBA 和默认可旋转键计数、`CalcTPSA`、分子形式电荷总和、重原子数，以及 `CalcNumRings` 的 SSSR 环计数。它们是计算描述符，不是实验测定值。

### 5. 以完整 InChIKey 进行结构去重

默认使用完整 InChIKey 去重，以区分输入中已指定的立体异构信息。未指定立体化学不会被算法补全；质子化、盐、互变异构体等仍须按项目化学政策另行处理。对每个重复组保留一个代表记录，并聚合：

```text
duplicate_count,source_libraries,source_IDs,dedup_representative_input_row
```

输出唯一结构库、重复成员审计表和 JSON 汇总。审计表至少应包含去重键、重复组大小、代表行与每个成员的来源/ID。不要只以裸 `canonical_smiles` 去重，除非用户明确希望合并立体异构体。

### 6. 质量统计与可选过滤

先对唯一结构库输出分子性质统计：有效数、缺失/异常数、均值、分位数、最小/最大值、形式电荷分布、来源库覆盖和重复组统计。

仅在用户指定并写入配置时逐项执行过滤。每项都必须输出通过集、标记集、命中/违反审计表和 JSON 汇总；不覆盖上游库。这里的 `free`、`usable`、`pass` 只是本次配置下的分流标签，不是活性、安全性、临床可用性或“真正无风险”的结论。

- PAINS：使用 RDKit PAINS A/B/C 时记录规则名称和集合。将命中另存为 `flagged`；可以以 PAINS-free 集合作为下游工作入口，但必须保留完整唯一库与 PAINS 命中集。天然产物的 PAINS 命中尤其应视为“需要实验反干扰验证”的标记，不能自动解释为无效。
- Lipinski：明确四个阈值（MW、logP、HBD、HBA）及允许违反数。若用户未指定，先请求或建议政策；不要把严格零违反或“最多 1 项违反”当作通用默认。
- Veber：明确 TPSA 与可旋转键阈值，输出违反原因。它是口服暴露/渗透性启发式，不应被写成活性或安全性结论。
- REOS、Brenk、金属/反应性基团或自定义规则：只在用户明确要求时增加；规则来源、SMARTS/目录版本和处理政策必须可审计。

### 7. 交付与下游交接

交付时说明：原始输入位置、最终二维库位置、记录数在各阶段的变化、所有排除/标记文件、RDKit 版本、构建信息、Python 解释器、去重键、过滤阈值，以及尚未执行的化学决策（例如中和、去盐、互变异构体与质子化）。遇到失败时优先查看 `all_records_qc.csv` 中的 `rdkit_error_*` 字段和 `reports/rdkit_error_summary.csv`，不要根据 RDKit 控制台的一行警告猜测原因。

标准下游接口使用 `ID`、`isomeric_smiles`、完整 `InChIKey` 和 `rdkit_status`；成功进入唯一结构库的记录保持 `rdkit_status=parsed`。将该值作为 `ligand-protonation-handoff` 的默认有效状态，不要在两个技能之间改名为 `valid`。

**虚拟筛选提醒：** 本技能结束时得到的是经过构建、清洗、性质计算和去重的二维化合物库，仅用于进入后续配体准备阶段。若要真正用于虚拟筛选或分子对接，还必须另行进行配体前处理，包括质子化/去质子化状态、互变异构体和必要的立体异构体处理、3D 构象生成、氢原子处理、结构优化、格式转换及 3D 质量检查。本技能不输出最终 docking-ready 配体库。

清洗完成后的交接只描述“可进入下一阶段的二维库”。不要在本技能中启动下一阶段。

## 用脚本执行

先运行不写文件的预检，再运行小样本，最后运行全库；每次使用新的输出目录：

```text
python scripts/library_pipeline.py --config run_config.json --dry-run
python scripts/library_pipeline.py --config run_config.json --limit 100
python scripts/library_pipeline.py --config run_config.json
```

过滤默认关闭；`multifragment_policy` 默认应保持 `flag_only`，只有项目协议明确要求时才在配置中改为 `exclude`。完整配置和各输入格式示例见 [配置契约](references/config-schema.md)。

同一个配置中的多个 `sources` 共享相同的多片段政策和过滤阈值；如果天然产物、批准药物或其他来源需要不同政策，必须分开运行并在之后合并，不能静默把某一来源的宽松规则套用到全部库。

## 执行纪律

- 先在小样本运行，再进行全库处理；全库完成后复查输出行数与关键字段非空率。
- 对大 CSV 逐行读取，并在汇总 JSON 中记录输入、输出和异常计数；参考执行器的去重与统计是内存内实现，超过 `max_records_in_memory` 时应停止并改用分片加磁盘级全局去重方案。
- 代码注释应解释化学或数据决策，而不是仅重复语法。
- 使用 `apply_patch` 修改项目脚本；不要把用户已有的未关联改动还原。
- 如果输入字段或筛选政策存在会实质改变结果的不确定性，先提出一个简短问题；其余情况下以可逆、保留审计的默认方案推进。

## 参考实现的范围

参考执行器适用于一个或多个显式列入配置的二维结构来源：独立提取后合并，保留来源字段与原始结构文本，按配置分离供应商注释，使用 RDKit 解析，将失败记录留在审计层，并按政策处理多片段，随后生成结构身份、计算性质、以完整 InChIKey 去重，再按需进行 PAINS、Lipinski 与 Veber 分层输出。具体字段映射、阈值和是否启用过滤必须随每次任务确认。
