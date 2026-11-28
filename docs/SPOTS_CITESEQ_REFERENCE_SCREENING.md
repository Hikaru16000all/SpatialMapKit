# SPOTS 蛋白参考筛查

## 筛查结论

GSE150599 现已通过 SPOTS 小鼠脾脏蛋白迁移评价的参考侧面板和源值审计。GSE 系列提供 111-antibody 与 208-antibody 两个 CITE-seq feature panel；两份 feature 表都包含 SPOTS 脾脏 21-plex 的全部 21 个 TotalSeq-A 条码 ID。将 TotalSeq-A catalog ID 对应的靶标和 clone 与 SPOTS 论文列出的试剂核对后，面板设计层面的匹配为 **21/21**。

GSE150599 把脾和淋巴结细胞混合上机。208-panel 矩阵中的 HTO 分别命名为 `HTO_B6_LN_r4_206_A0301` 和 `HTO_B6_spl_r4_206_A0302`。原始非零计数不能作为组织分类器：19,698 个 GEO 条码中，14,161 个两种 HTO 都非零，100 个两者均为零。作者发布的 208-panel 处理版 H5AD 保留 15,820 个唯一条码，均可回到 GEO 源条码。其 HTO 计数与 GEO 原始矩阵的 31,640 个条码×标签值逐项一致，组织标签也与每个细胞的优势 HTO 完全一致：脾 8,401，淋巴结 7,419。这验证了保留细胞的组织标签，无须用原始非零计数判定。

作者发布的 208-panel 处理版 H5AD 有 15,820 个细胞和 13,553 个基因。所有基因 ID 和条码均能映射回 GEO 源矩阵；23,321,487 个非零 RNA 值全部逐值相同。21 个 SPOTS 蛋白在全部 15,820 个细胞中的 332,220 个值也都与 GEO 源矩阵逐项一致。该对象提供 `tissue`、`cell_types`、`batch`、RNA counts 和 protein counts 字段。

本地 scvi-tools 1.2.1 loader 的默认异常亚群过滤列表为 `16,0`、`17`、`19`、`21`、`23`、`24,0`、`24,2`、`25`、`29`。将此过滤应用于 208 panel 后，得到 7,876 个脾细胞：`SLN208-D1` 为 4,130 个，`SLN208-D2` 为 3,746 个。这里保留为来源批次；在源研究样本表确认其生物学独立性前，不把它们作为独立重复。

scvi-tools 官方 loader 会把 111 和 208 两个 panel 合并，产生重复的条码字符串。映射只用 208 panel，并将 ID 写为 `GSE150599:SLN208:<barcode>`。

GSE198353 的两份空间 H5 均包含 32,285 个 Gene Expression 特征和 21 个 Antibody Capture 特征（读取时须保留全部 feature type），分别有 2,653 和 2,768 个空间点。两个文件中的每个条码都能在对应 `tissue_positions_list.csv` 中找到，且均标记为组织内位置。空间 ADT 面板包含 EpCAM，不包含 CD45；与 GSE150599 对照时应使用 `ADT_A0449`，不能用 `ADT_A0096` 替代。

## 映射输入与 holdout 已准备

两张空间重复均经过项目 `paired_reference_prepare` 与 `paired_spatial_subquery_prepare` 操作。RNA 输入只保留原始 Gene Expression 矩阵；21 项测得 ADT 以 `ADT_A####` 稳定试剂 ID 单独保存为 evaluator 文件。空间 RNA 与 reference 以 Ensembl ID 精确配对，13,295 个基因 ID 重合。每份空间 H5 的 RNA/ADT 条码轴和值都通过源值审计，像素坐标按 barcode 与原始组织位置表逐项匹配。查询单位明确为 `spot_capacity`，不是单细胞。

设置集固定为 Replicate 1（2,653 spots），一次性 holdout 固定为 Replicate 2（2,768 spots）；划分仅用整份生物学重复和坐标/条码轴，不读取表达或蛋白值选 spot。参考仅用 GSE150599 208-panel：按 `tissue == Spleen` 和 scvi-tools 1.2.1 默认异常亚群规则筛选为 7,876 个细胞，RNA 13,553 个基因、蛋白 21 个靶标。筛选后 RNA、蛋白值、类型标签及带命名空间的来源 ID 均与作者发布 H5AD 逐项一致。

两份 query 都已使用 CytoSPACE 1.1.0 RNA-content 规则估计容量，假设 `mean_cell_numbers=5`：Rep1 合计 11,880 个槽位，Rep2 合计 12,469 个槽位；所有组织内 spots 均有正容量。该值是 RNA 推算容量，不是独立计数真值。它超过 7,876 个参考来源细胞，所以若完整填槽，来源实例至少有 4,004（Rep1）和 4,593（Rep2）次重复，分别占总实例数至少 33.7% 与 36.8%。这些只是总量下限；每类具体复用次数需待 CytoSPACE 分数估计类型比例并完成映射后记录。

映射文件、冻结清单、容量表和审计报告暂存于 `E:\_spatialmapkit_review\GSE198353\`，未提交数据或输出。容量并非实测真值；目前尚无 SPOTS 映射或蛋白空间表现分数。下一门槛是项目自有 Seurat 3.2.3/R CytoSPACE 运行时和共享主机资源额度。

## SPOTS 21-plex 与 GSE150599 panel 交叉表

| SPOTS 靶标 | TotalSeq-A ID | SPOTS clone | GSE150599 feature ID |
|---|---|---|---|
| CD4 | A0001 | RM4-5 | `ADT_A0001` |
| CD8a | A0002 | 53-6.7 | `ADT_A0002` |
| Ly6C | A0013 | HK1.4 | `ADT_A0013` |
| CD11b | A0014 | M1/70 | `ADT_A0014` |
| Ly6G | A0015 | 1A8 | `ADT_A0015` |
| CD19 | A0093 | 6D5 | `ADT_A0093` |
| EpCAM/CD326 | A0449 | G8.8 | `ADT_A0449` |
| CD45R/B220 | A0103 | RA3-6B2 | `ADT_A0103` |
| F4/80 | A0114 | BM8 | `ADT_A0114` |
| CD3 | A0182 | 17A2 | `ADT_A0182` |
| CD20 | A0192 | SA275A11 | `ADT_A0192` |
| MAdCAM1 | A0232 | MECA-367 | `ADT_A0232` |
| CD163 | A0417 | S15049I | `ADT_A0417` |
| CD169 | A0440 | 3D6.112 | `ADT_A0440` |
| IgM | A0450 | RMM-1 | `ADT_A0450` |
| CD38 | A0557 | 90 | `ADT_A0557` |
| CD68 | A0560 | FA-11 | `ADT_A0560` |
| CD29 | A0570 | HMβ1-1 | `ADT_A0570` |
| IgD | A0571 | 11-26c.2a | `ADT_A0571` |
| CD105 | A0812 | MJ7/18 | `ADT_A0812` |
| CD31 | A0904 | 390 | `ADT_A0904` |

The TotalSeq-A ID is the feature-level reagent key, not just a gene-symbol match. The same 21 IDs were checked in both downloaded GSE feature tables. GSE150599 metadata files and compressed 208-panel matrix are staged outside the repository at `E:\_spatialmapkit_review\GSE150599\`; no source matrices or other dataset outputs are committed.

## 冻结后的实验准入步骤

1. **已完成输入准备：** mapping-only RNA、evaluator-only ADT、reference、源值审计和坐标连接均已写出。文件位置见上文；空间蛋白尚未进入映射输入。
2. **已冻结划分：** Replicate 1 用于工作流设置，Replicate 2 作一次性 holdout。评估时报告空间点分母和逐靶标覆盖，不把空间点作为生物学重复。
3. **待执行映射：** 安装并核验项目自有 CytoSPACE Seurat 3.2.3/R 环境；通过最新共享主机内存门槛后，只提交已经检查过的映射配置。按类型报告需求、可用来源数、不同来源数和复用次数。
4. **预设主终点：** exact-clone 匹配靶标的逐靶标空间 Spearman 中位数。报告每个靶标、覆盖率、空间结构条件置换区间和同坐标实测/预测/残差图。该结果只支持这项组织、assay 与划分。

## 来源

- SPOTS method, 21-plex design, two biological spleen replicates and TotalSeq-A clone list: [Niu et al., *Nature Biotechnology*](https://pmc.ncbi.nlm.nih.gov/articles/PMC10272089/).
- Paired single-cell RNA/ADT data and source matrices: [GSE150599](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150599).
- Published TotalSeq-A code-to-clone catalog crosswalk: [Supplementary Table 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-54877-9/MediaObjects/41467_2024_54877_MOESM1_ESM.pdf); A0440 verified separately against [BioLegend's TotalSeq-A0440 product record](https://www.biolegend.com/en-us/products/totalseq-a0440-anti-mouse-cd169-siglec-1-antibody-16623).
- EpCAM/CD326 A0449 and clone G8.8 cross-check: [BioLegend TotalSeq-A0449 product information](https://www.biolegend.com/en-us/products/biotin-anti-mouse-cd326-ep-cam-antibody-4725?displayInline=true&filename=Biotin+anti-mouse+CD326+%28Ep-CAM%29+Antibody.pdf&leftRightMargin=15&pdf=true&topBottomMargin=15&v=20241208073714).
- Authors' processed RNA/ADT matrices: [YosefLab/scVI-data](https://github.com/YosefLab/scVI-data), files `sln_111.h5ad` and `sln_208.h5ad`.
- Processed paired RNA/protein, tissue and cell-type annotations and outlier filter: [scvi-tools dataset API](https://docs.scvi-tools.org/en/stable/api/reference/scvi.data.spleen_lymph_cite_seq.html).
