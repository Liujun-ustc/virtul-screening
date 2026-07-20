# 2D 相似性筛选补充说明

本文档记录 LDHA 虚拟筛选项目中的 2D 分子指纹相似性筛选环节。该环节是可选的配体相似性预筛选步骤，可放在化合物库清洗之后、药效团筛选和分子 docking 之前。

## 1. 目的与边界

2D 相似性筛选回答的是：

> 哪些候选分子在二维结构特征上类似于已知 LDHA 抑制剂？

它不能直接证明候选物一定能够结合 LDHA，也不能替代药效团筛选、三维构象生成或 docking。

## 2. 本项目采用的流程

```text
已知 LDHA active
        ↓
生成 Morgan 分子指纹
        ↓
主库生成相同参数的指纹
        ↓
计算 Tanimoto 相似性
        ↓
每个候选分子保留与 active 集合的最大相似性
        ↓
按相似性从大到小排序
        ↓
按来源库或全库选择 Top 分子
        ↓
骨架聚类、药效团筛选和 docking
```

本项目当前使用 26 个 LDHA 已知 active 作为查询分子。原始资料中曾有 28 个论文相关分子，但当前 active/decoy benchmark 中实际保留的是 26 个，因此正式验证和主库筛选均使用 26 个。

## 3. 分子指纹

分子指纹把化学结构编码成一组数字或 0/1 bit。Morgan 指纹观察每个原子周围一定半径内的局部结构，并将这些局部结构编码到 bit 向量中。

本项目的 Morgan 参数为：

- radius = 2（常称 ECFP4 风格）
- nBits = 2048
- includeChirality = false

active 和候选库必须使用相同的指纹类型和参数，否则相似性分数不能直接比较。

## 4. Tanimoto 相似性

对于二进制指纹，Tanimoto 相似性为：

$$
T(A,B)=\frac{c}{a+b-c}
$$

其中：

- $a$：指纹 A 中为 1 的 bit 数；
- $b$：指纹 B 中为 1 的 bit 数；
- $c$：两个指纹中同时为 1 的 bit 数。

取值范围为 0 到 1：

- 1.0：两个指纹完全相同；
- 0.0：没有共同 bit；
- 数值越高：二维结构特征越相似。

Tanimoto 是指纹层面的相似性指标，不是结合亲和力或活性概率。

## 5. MAX 查询规则

对于一个候选分子 $x$，分别计算它与 26 个 active 的相似性：

$$
S_i(x)=T(x, active_i)
$$

然后取最大值：

$$
S_{MAX}(x)=\max_i S_i(x)
$$

这表示候选物只要与某一个已知 active 的结构特征高度相似，就可以获得较高的筛选分数。该规则对应论文 Method C 中“所有 active 一起作为 query，并使用 MAX 融合”的思想。

论文使用的是 MOLPRINT2D；本项目使用 RDKit Morgan，因此是开源实现下的策略近似，而不是指纹算法的完全复现。

## 6. Active 自相似问题

在 benchmark 验证时，如果一个 active 与自己比较，Tanimoto 必然为 1.0，会造成结果虚高。因此本项目对 active 采用 leave-one-out 规则：

> 计算某个 active 的分数时，去除它本身，只与其余 active 比较。

decoy 则与全部 active 比较。

在正式主库筛选中，如果主库包含与已知 active 完全相同的分子，应单独标记或去除，避免把已知分子误认为新候选物。本项目使用 canonical SMILES 精确匹配，去除了 1 个完全重复分子，主库从 12,466 个减少到 12,465 个。

## 7. 本项目结果记录

### Benchmark 验证

使用 26 个 active 和可审计 decoy 对三种 RDKit 指纹进行了验证。Morgan 指纹的 pooled 结果为：

- Top 1% EF：57.15
- Top 5% EF：19.05
- Top 10% EF：9.59
- ROC-AUC：约 0.982

这些数值用于说明方法在当前 benchmark 上的辨识能力，不能直接当作真实全库的活性预测准确率。

### TargetMol 主库筛选

- 清洗后的 TargetMol 主库：12,466 个分子；
- 去除 active 完全重复结构后：12,465 个分子；
- 对每个分子计算与 26 个 active 的最大 Morgan-Tanimoto 相似性；
- 按 `max_tanimoto_similarity` 降序排列；
- 按来源库拆分后分别取 Top 50%，共保留 6,234 个分子。

当前来源库 Top 50% 数量为：

| 来源库 | 输入数量 | Top 50% |
|---|---:|---:|
| Glycometabolism Compound Library | 1,124 | 562 |
| Natural Product Monomer Library | 10,637 | 5,319 |
| Traditional Chinese Medicine Monomer Library | 35 | 18 |
| NMPA Approved Drug Library | 669 | 335 |

## 8. EF 和 ROC-AUC 的含义

富集因子 EF 衡量前部排名中 active 的富集程度：

$$
EF(x\%)=
\frac{\text{Top }x\%\text{ 中的 active 比例}}
{\text{整个数据库中的 active 比例}}
$$

EF = 1 表示与随机筛选相同，EF 越高表示越能把 active 排到前面。

ROC-AUC 可以理解为：随机抽取一个 active 和一个 decoy 时，active 得分高于 decoy 的概率。0.5 接近随机，1.0 表示完全区分。

## 9. 推荐的可选使用方式

如果项目规模较大，可以选择性加入该环节：

1. 先完成结构解析、标准化、去重和 PAINS/Lipinski/Veber 清洗；
2. 用已知 active 生成查询指纹；
3. 对主库计算最大 Tanimoto 相似性；
4. 取 Top 5%–10% 或按来源库平衡取样；
5. 进行 scaffold 聚类，避免候选物全部来自同一化学系列；
6. 再进入药效团和 docking。

相似性筛选不是强制步骤。如果已知 active 很少、结构空间非常新颖，或者担心相似性筛选造成 scaffold bias，也可以直接使用药效团、docking 或多策略并行筛选。
