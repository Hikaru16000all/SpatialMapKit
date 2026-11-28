# SPOTS 蛋白参考筛查

## 筛查结论

GSE150599 是 SPOTS 小鼠脾脏蛋白迁移评价的强匹配参考候选。GSE 系列提供 111-antibody 与 208-antibody 两个 CITE-seq feature panel；两份 feature 表都包含 SPOTS 脾脏 21-plex 的全部 21 个 TotalSeq-A 条码 ID。将 TotalSeq-A catalog ID 对应的靶标和 clone 与 SPOTS 论文列出的试剂核对后，面板设计层面的匹配为 **21/21**。

GSE150599 把脾和淋巴结细胞混合上机。208-panel 矩阵中的两项 HTO 分别命名为 `HTO_B6_LN_r4_206_A0301` 和 `HTO_B6_spl_r4_206_A0302`，说明组织身份可由 HTO 识别。对 19,698 个条码流式读取原始矩阵后，14,161 个条码两种 HTO 都有非零计数，100 个两者均为零；因此不能直接按非零或较大 HTO 计数选取脾细胞。该参考**尚未准入正式映射**，直至组织标签经标准 HTO demultiplexing 和公开处理记录双重核实，并完成从保留细胞到 GSE 源条码的可追踪审计。

scvi-tools 文档提供该研究的 `spleen_lymph_cite_seq` 处理版数据，并明确有 `tissue`、`cell_types`、`batch`、RNA 和 protein 字段。它可用于组织标签、细胞类型和双模态预处理的独立交叉核验；需记录其过滤规则与源条码对应关系，不能把处理版字段当作原始计数或独立实验真值。

## SPOTS 21-plex 与 GSE150599 panel 交叉表

| SPOTS 靶标 | TotalSeq-A ID | SPOTS clone | GSE150599 feature ID |
|---|---|---|---|
| CD4 | A0001 | RM4-5 | `ADT_A0001` |
| CD8a | A0002 | 53-6.7 | `ADT_A0002` |
| Ly6C | A0013 | HK1.4 | `ADT_A0013` |
| CD11b | A0014 | M1/70 | `ADT_A0014` |
| Ly6G | A0015 | 1A8 | `ADT_A0015` |
| CD19 | A0093 | 6D5 | `ADT_A0093` |
| CD45 | A0096 | 30-F11 | `ADT_A0096` |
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

1. Obtain the study's tissue-to-HTO assignment and documented thresholds from its preprocessing record. Cross-check against the scvi-tools processed object and original GEO barcodes.
2. Keep confidently spleen-labeled singlets; exclude HTO doublets, negatives and ambiguous barcodes under the published preprocessing rule. Preserve original sample and barcode IDs.
3. Audit the paired RNA/ADT values for the 21 features, matching exact clone IDs and ordered barcodes to their source rows. Report usable cell count by biological replicate and cell type.
4. Use one SPOTS biological replicate for pipeline setup, freeze all code and settings, and evaluate the other replicate once. Do not treat spatial spots or cells as independent biological replicates.
5. Predeclare the primary endpoint as median per-target spatial Spearman over the exact matched panel. Report every target, coverage, a spatially structured conditional permutation interval, and same-coordinate measured/predicted/residual maps. A result on this panel supports only this tissue, assay and split.

## 来源

- SPOTS method, 21-plex design, two biological spleen replicates and TotalSeq-A clone list: [Niu et al., *Nature Biotechnology*](https://pmc.ncbi.nlm.nih.gov/articles/PMC10272089/).
- Paired single-cell RNA/ADT data and source matrices: [GSE150599](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150599).
- Published TotalSeq-A code-to-clone catalog crosswalk: [Supplementary Table 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-54877-9/MediaObjects/41467_2024_54877_MOESM1_ESM.pdf); A0440 verified separately against [BioLegend's TotalSeq-A0440 product record](https://www.biolegend.com/en-us/products/totalseq-a0440-anti-mouse-cd169-siglec-1-antibody-16623).
- Processed paired RNA/protein, tissue and cell-type annotations: [scvi-tools dataset API](https://docs.scvi-tools.org/en/stable/api/reference/scvi.data.spleen_lymph_cite_seq.html).
