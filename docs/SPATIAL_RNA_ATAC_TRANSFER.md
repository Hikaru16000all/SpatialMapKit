# Existing-data spatial RNA-to-ATAC transfer candidate

This candidate reuses the staged Zhang et al. GSE205055 P21 primary files under /data/linzishu/spatialmapkit/data/gse205055_p21_primary_spatial_atac_v1; it performs no download. The query is the exact-audited processed spatial RNA H5AD (2,373 units × 19,859 genes). The paired single-cell reference contains 38,301 barcode-matched RNA and ATAC profiles (32,285 RNA features; 882,075 fixed 500 bp ATAC tiles). The evaluator-only fragment-derived spatial ATAC H5AD contains all 2,373 query IDs and the same 882,075 ordered peak IDs.

## Frozen operation and limitations

The truth-free configs are examples/benchmark/gse205055_p21_primary_cosine_v1.json and examples/benchmark/gse205055_p21_primary_pearson_v1.json. Each assignment selects one distinct reference cell per 20 μm spatial unit, then transfers that reference cell's original measured paired ATAC row. A 20 μm unit can contain multiple cells, so a selected reference cell is not an asserted spatial cell identity; one-cell transfer may underrepresent spot-level accessibility. The P21 primary section is compared with a P14 visual-cortex reference; donor/animal identity is unknown. Scores support only this cross-stage/region feature-transfer case, not animal-level generalization or spatial identity accuracy.

The independent evaluator manifest is examples/benchmark/gse205055_p21_primary_atac_evaluator_v1.json and its supervised operation config is examples/benchmark/gse205055_p21_primary_atac_evaluation_operation_v1.json. The evaluator reads measured ATAC from evaluator/atac_truth_v2/observed_atac.h5ad; this path is absent from both mapping configs. Evaluation uses exact spatial and peak ID alignment and reports feature recovery, not identity accuracy or a universal method ranking.

The conservative mapping preflight estimated 84,864,309,840 working bytes (79.04 GiB), dominated by the full paired ATAC reference and transfer staging. Each mapping run used a 96 GiB RAM ceiling, one CPU, 4 GiB disk reserve, 4 GiB output cap and 7,200 second timeout, and ran sequentially. This is a ceiling, not observed usage. Cosine completed 2,373/2,373 assignments with truth_read=false in 1,069.27 seconds; sampled peak process-tree RSS was 18,250,829,824 bytes and output was 1,394,571,057 bytes. Pearson completed the same 2,373 assignments with truth_read=false in 943.33 seconds; sampled peak RSS was 18,249,961,472 bytes and output was 1,392,827,778 bytes. Both enforced one CPU.

Independent exact transfer audits passed for both methods: all 2,373 selected reference ATAC rows matched the source by stable IDs across the complete 882,075-feature axis. An initial 4 GiB audit budget was refused by the tool's conservative estimate; the retained v2 audit used a 65,536 MiB declared ceiling for its 67,067,795,680-byte estimate. This rejection is resource evidence, not a failed mapping.

## Evaluation outcome

The evaluator completed 2/2 cases with zero unscored cases and exact coverage of 2,373/2,373 spatial units for both methods. The shared domain contains 882,075 peaks; 881,259 peaks had defined Pearson correlation for both methods, 881,298 had defined detection AP/AUROC, and 814 correlation plus 777 detection metrics were undefined. Undefined values were not filled. Cosine mean feature Pearson was 0.0000373, mean AP 0.0100821, mean AUROC 0.500003 and mean raw-count MSE 0.164872. Pearson mean feature Pearson was -0.0000616, mean AP 0.0100713, mean AUROC 0.499890 and mean raw-count MSE 0.164607. These near-zero/chance-level summaries show no meaningful separation and support no winner recommendation. They indicate weak ATAC transfer for this setup, not a general ranking of the mapping methods.

The evaluator took 2,106.11 seconds (35.1 minutes), sampled peak process-tree RSS was 2,330,869,760 bytes, one CPU was enforced, and the report is 489,620,594 bytes. The large fixed peak axis and per-feature detection sorting dominate runtime. Full per-peak detail is retained at /data/linzishu/spatialmapkit/outputs/gse205055_p21_primary_atac_evaluation_v1/evaluation.json.

## Existing-data count reconciliation

The frozen legacy contract lists 2,372 common RNA/ATAC units. The currently staged query and independently prepared fragment truth each have 2,373 exact matching IDs; every query barcode is observed after explicit removal of the -1 fragment suffix. The configs therefore use the exact-audited 2,373-unit axes instead of silently applying the older count. The legacy three-section leave-one-section-out contract is not completed by this P21-only result.

## Evidence boundary

Mapping outputs are under /data/linzishu/spatialmapkit/outputs/gse205055_p21_primary_cosine_v1 and /data/linzishu/spatialmapkit/outputs/gse205055_p21_primary_pearson_v1; supervisor records are under /data/linzishu/spatialmapkit/jobs. Mapping configs were run from clean source commit 93c27b31; evaluation config and evaluation ran from clean commit ad1e74eb. The evaluator truth remained separate from the mapping inputs. This qualifies execution, resource behavior and measured feature-transfer evaluation for one section only. Independent donor/animal splits, other sections, biological admission and method recommendation remain pending.
