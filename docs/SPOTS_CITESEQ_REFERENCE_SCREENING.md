# SPOTS 蛋白参考筛查

## 筛查结论

GSE150599 现已通过 SPOTS 小鼠脾脏蛋白迁移评价的参考侧面板和源值审计。GSE 系列提供 111-antibody 与 208-antibody 两个 CITE-seq feature panel；两份 feature 表都包含 SPOTS 脾脏 21-plex 的全部 21 个 TotalSeq-A 条码 ID。将 TotalSeq-A catalog ID 对应的靶标和 clone 与 SPOTS 论文列出的试剂核对后，面板设计层面的匹配为 **21/21**。

GSE150599 把脾和淋巴结细胞混合上机。208-panel 矩阵中的 HTO 分别命名为 `HTO_B6_LN_r4_206_A0301` 和 `HTO_B6_spl_r4_206_A0302`。原始非零计数不能作为组织分类器：19,698 个 GEO 条码中，14,161 个两种 HTO 都非零，100 个两者均为零。作者发布的 208-panel 处理版 H5AD 保留 15,820 个唯一条码，均可回到 GEO 源条码。其 HTO 计数与 GEO 原始矩阵的 31,640 个条码×标签值逐项一致，组织标签也与每个细胞的优势 HTO 完全一致：脾 8,401，淋巴结 7,419。这验证了保留细胞的组织标签，无须用原始非零计数判定。

作者发布的 208-panel 处理版 H5AD 有 15,820 个细胞和 13,553 个基因。所有基因 ID 和条码均能映射回 GEO 源矩阵；23,321,487 个非零 RNA 值全部逐值相同。21 个 SPOTS 蛋白在全部 15,820 个细胞中的 332,220 个值也都与 GEO 源矩阵逐项一致。该对象提供 `tissue`、`cell_types`、`batch`、RNA counts 和 protein counts 字段。

本地 scvi-tools 1.2.1 loader 的默认异常亚群过滤列表为 `16,0`、`17`、`19`、`21`、`23`、`24,0`、`24,2`、`25`、`29`。将此过滤应用于 208 panel 后，得到 7,876 个脾细胞：`SLN208-D1` 为 4,130 个，`SLN208-D2` 为 3,746 个。这里保留为来源批次；在源研究样本表确认其生物学独立性前，不把它们作为独立重复。

scvi-tools 官方 loader 会把 111 和 208 两个 panel 合并，产生重复的条码字符串。映射只用 208 panel，并将 ID 写为 `GSE150599:SLN208:<barcode>`。

GSE198353 的两份空间 H5 均包含 32,285 个 Gene Expression 特征和 21 个 Antibody Capture 特征（读取时须保留全部 feature type），分别有 2,653 和 2,768 个空间点。两个文件中的每个条码都能在对应 `tissue_positions_list.csv` 中找到，且均标记为组织内位置。空间 ADT 面板包含 EpCAM，不包含 CD45；与 GSE150599 对照时应使用 `ADT_A0449`，不能用 `ADT_A0096` 替代。空间查询 H5 与位置表已暂存于 `E:\_spatialmapkit_review\GSE198353\`，但尚未完成映射或空间蛋白评价。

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

1. Prepare mapping-only RNA and evaluator-only spatial ADT artifacts from each source H5. Preserve feature types, stable IDs, barcode order, tissue positions, and a frozen replicate split; keep all evaluator values out of mapping inputs.
2. Apply the declared scvi-tools 1.2.1 outlier-cluster filter to the reference, retain the tissue and cell-type annotations needed for CytoSPACE sampling, and namespace IDs as `GSE150599:SLN208:<barcode>`.
3. Freeze replicate 1 for workflow setup and replicate 2 for a single holdout evaluation before inspecting mapping scores. Report the spatial-point denominator and per-target coverage; do not treat spatial points as biological replicates.
4. Predeclare median per-target spatial Spearman as the primary endpoint. Report every target, coverage, a spatially structured conditional permutation interval, and same-coordinate measured/predicted/residual maps. A result on this panel supports only this tissue, assay and split.

## 来源

- SPOTS method, 21-plex design, two biological spleen replicates and TotalSeq-A clone list: [Niu et al., *Nature Biotechnology*](https://pmc.ncbi.nlm.nih.gov/articles/PMC10272089/).
- Paired single-cell RNA/ADT data and source matrices: [GSE150599](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150599).
- Published TotalSeq-A code-to-clone catalog crosswalk: [Supplementary Table 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-54877-9/MediaObjects/41467_2024_54877_MOESM1_ESM.pdf); A0440 verified separately against [BioLegend's TotalSeq-A0440 product record](https://www.biolegend.com/en-us/products/totalseq-a0440-anti-mouse-cd169-siglec-1-antibody-16623).
- EpCAM/CD326 A0449 and clone G8.8 cross-check: [BioLegend TotalSeq-A0449 product information](https://www.biolegend.com/en-us/products/biotin-anti-mouse-cd326-ep-cam-antibody-4725?displayInline=true&filename=Biotin+anti-mouse+CD326+%28Ep-CAM%29+Antibody.pdf&leftRightMargin=15&pdf=true&topBottomMargin=15&v=20241208073714).
- Authors' processed RNA/ADT matrices: [YosefLab/scVI-data](https://github.com/YosefLab/scVI-data), files `sln_111.h5ad` and `sln_208.h5ad`.
- Processed paired RNA/protein, tissue and cell-type annotations and outlier filter: [scvi-tools dataset API](https://docs.scvi-tools.org/en/stable/api/reference/scvi.data.spleen_lymph_cite_seq.html).
