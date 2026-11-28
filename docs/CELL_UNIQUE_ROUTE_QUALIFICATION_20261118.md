# `cell_unique` 场景限定路线资格裁决

裁决日期：2026-11-18

## 裁决

`cell_unique` 的 RNA 恢复资格要求已由两条机制不同的适配路线在两个独立来源上分别满足。Tangram 资格仅覆盖 M068 animal-12 冻结案例；scVI 资格仅覆盖 SCP2176/eSpatial Slide-tags 冻结案例及实际使用的重新分发矩阵。两条路线均使用 SpatialMapKit 的精确唯一解码，且解码适配已披露。

该裁决满足的是命名案例上的留出实测 RNA 恢复和任务执行资格。裁决不表示参考细胞 ID 是真实身份，不表示同一方法已跨来源复现，也不构成通用方法推荐。Slide-tags 上 Tangram 的阴性结果继续保留。

## 资格依据

| 路线 | 冻结案例与任务规模 | 预设门槛及结果 | 资格范围 |
|---|---|---|---|
| Tangram 1.0.4 + 项目唯一解码 | M068 animal-12，5,787 个 query，完整 14,284 个 reference，124 个 mapping 基因，31 个 evaluator-only 基因 | 预先规定 common-axis 平均 Pearson ≥0.05、至少 25/31 个基因有定义，且超过两种 99 次随机对照 q95、经验 p≤0.05。实际为 30 个 common-defined 基因，Pearson 0.11717，两个 q95 为 0.00472 和 0.00366，p=0.01；999 次 query bootstrap 95% 区间为 [0.07573, 0.13019]。5,787 个 query 均获得唯一 reference，配对转移精确审计通过。 | M068 animal-12 的留出 RNA 恢复。单来源证据，不证明身份或跨来源泛化。来源导出处理链仍有限定。 |
| scVI 1.2.1 + latent-distance 分数 + 项目唯一解码 | SCP2176/eSpatial strict run3，664 个 query、1,328 个 reference，29,281 个 mapping 基因，7,320 个 evaluator-only 基因 | 预先规定方法分数超过完整池注入与已选 reference 条件置换两种 q95，经验 p≤0.05，且 query bootstrap 95% 下界超过两个 q95。实际 common-defined 轴为 3,638 个基因，平均 Pearson 0.18203；两个 q95 为 0.01153 和 0.00826，p=0.01；bootstrap 区间为 [0.16898, 0.19853]。664 个 query 均获得唯一 reference，配对转移精确审计通过。 | 仅限此冻结 eSpatial 重新分发矩阵上的测量恢复。上游计数处理和 1,992 细胞导出选择清单未能完全追溯；不声称该矩阵等同原始测序计数，不外推到其他来源。ATAC 结果接近随机，不构成 ATAC 路线资格。 |

两个案例的主要指标及实际效应判据均在读取正式评价结果前冻结。Tangram 使用 case-specific Pearson 下限；scVI 使用该数据导出没有已验证绝对 Pearson 下限时预先声明的相对效应门槛。两种设计都要求超过两种分配空分布，并报告覆盖和不确定性。它们回答各自案例的 RNA 恢复问题，不用于跨方法排名。

scVI 映射记录绑定 commit `f73892f`，但记录的工作树为 dirty。该次未提交改动是独立的随机空分布评价器，映射路径未变；scVI 空分布评价则来自干净 commit `7a46109`。本裁决保留这一来源限制，没有把映射记录改写为 clean。

Tangram 的独立 Slide-tags 评价在 common-defined 3,574 个 held-out 基因上的 Pearson 为 −0.01886，低于两种空分布 q95，经验 p=1.00。该结果说明 Tangram 的资格具有场景边界，不得从 M068 外推到 Slide-tags 或 `spot_capacity`。

## 来源与计数输入边界

Broad Single Cell Portal 将 SCP2176 标为人黑色素瘤 Slide-tags RNA/ATAC multiome，列出 2,535 个全研究细胞。[Broad SCP2176 记录](https://singlecell.broadinstitute.org/single_cell/study/SCP2176/slide-tags-multiomic-snrna-seq-snatac-seq-on-human-melanoma)

eSpatial 作者教程说明其 RDS 对象从 SCP2176 下载，并把 `exp.mat` 直接作为 Seurat RNA assay 的 `counts` 矩阵。[eSpatial 作者教程](https://github.com/xmuhuanglab/eSpatial/blob/main/Tutorial.md)。该来源支持当前重新分发矩阵作为作者 count-slot 输入的解释，但没有给出从上游处理文件到当前 1,992 细胞 RDS 的逐项选择清单。因此，scVI 资格绑定实际输入文件和已测案例，不把输入称为经独立核实的 raw counts，也不声称覆盖 Broad 所列全队列。坐标单位没有进入 scVI 这次矩阵映射或 RNA 恢复计算，不影响该项限定结论。

## 对项目状态和用户界面的影响

`METHOD_SELECTION.md` 中较早的“实验路线/不具资格”表述表示缺少最终路线裁决，现由本文的场景限定资格取代。方法全局状态仍标记为适配方法，`recommended_best` 仍为 false；本次裁决只把 `cell_unique` 的资格标为 `qualified_case_specific`。

2026-11-28 更新项目状态：内部 0.1.0 已于 2026-11-23 按用户批准的调整范围完成验收，包含上述两条 cell 路线及 DBiT-Plus 上改编 Celloc 的一条 spot 路线，第二条互补 spot 路线延期。蛋白案例保留未检出显著关联的实测结果。详见[发行验收报告](RELEASE_ACCEPTANCE_0.1.0.md)；此状态更新不改变本文的科学资格、分数或阈值。

证据位置：`M068_ANIMAL12_TANGRAM_FEATURE_HOLDOUT_RESULTS_20261117.md`、`M068_TANGRAM_FEATURE_HOLDOUT_DESIGN_20261117.md`、`SCVI_LATENT_ADAPTATION.md`、`SLIDETAGS_EVALUATION_DESIGN.md` 和 `/data/linzishu/spatialmapkit/outputs/` 中对应的冻结运行、转移审计及空分布报告。
