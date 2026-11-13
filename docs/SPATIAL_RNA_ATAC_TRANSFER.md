# Existing-data spatial RNA-to-ATAC transfer candidate

This candidate reuses the staged Zhang et al. GSE205055 P21 primary files under /data/linzishu/spatialmapkit/data/gse205055_p21_primary_spatial_atac_v1; it performs no download. The query is the exact-audited processed spatial RNA H5AD (2,373 units × 19,859 genes). The paired single-cell reference contains 38,301 barcode-matched RNA and ATAC profiles (32,285 RNA features; 882,075 fixed 500 bp ATAC tiles). The evaluator-only fragment-derived spatial ATAC H5AD contains all 2,373 query IDs and the same 882,075 ordered peak IDs. The existing reference pairing, registry, query import and evaluator preparation are preserved in the dataset root.

## Frozen operation

Run the two truth-free RNA comparators separately with xamples/benchmark/gse205055_p21_primary_{cosine,pearson}_v1.json. Each assignment selects one unique reference cell per 20 μm spatial unit, then transfers that reference cell's original measured paired ATAC row. This is a deliberately limited feature-transfer experiment: a 20 μm unit can contain multiple cells, so a selected reference cell is not an asserted spatial cell identity, and one-cell transfer may underrepresent spot-level accessibility. The P21 primary section is compared with a P14 visual-cortex reference; donor/animal identity is unknown. Any score supports, at most, this cross-stage/region transfer case and cannot establish animal-level generalization or a spatial identity benchmark.

The independent evaluator manifest is xamples/benchmark/gse205055_p21_primary_atac_evaluator_v1.json. It reads measured ATAC from valuator/atac_truth_v2/observed_atac.h5ad; this path is not present in either mapping config. It computes feature-level and aggregate recovery metrics after exact spatial/peak ID alignment. These describe transfer agreement, not identity accuracy or a universal method ranking. Preserve undefined-feature counts and both methods' resource use.

The conservative mapping preflight estimates approximately 79.04 GiB of working memory, dominated by the full sparse paired ATAC reference and transfer staging. Each run is limited to one CPU, 96 GiB RAM, 4 GiB disk reserve, 4 GiB output and 7,200 seconds. Runs must execute sequentially. The budget is an explicit resource ceiling, not a claim that the job consumes 96 GiB; supervisor measurements will record observed peak RSS and wall time.

## Existing-data count reconciliation

The old legacy contract listed 2,372 common RNA/ATAC units. The currently staged query and independently prepared fragment truth each have 2,373 exact matching IDs, with every query barcode observed after the explicit -1 fragment-barcode suffix normalization. The two configs therefore use the current exact audited 2,373-unit axes rather than silently applying the stale 2,372-unit count. Retain this discrepancy in provenance; do not describe the legacy leave-one-section-out three-fold contract as completed by this P21-only case.

## Execution and evidence boundary

Submit each config using the supervised mapping operation, confirm terminal supervisor success, then run the separate enchmark_evaluation operation. Keep output directories under /data/linzishu/spatialmapkit/outputs. No evaluator truth may enter mapping inputs. A successful execution and exact value transfer qualify technical wiring and measured feature recovery only; no biological method recommendation follows without additional independent sections/animals and a qualified split.
