# A02677B5 frozen-subquery protein-pattern comparison

## Design and interpretation

This report evaluates one fixed `cell_unique` subquery of 10,000 cells selected from 208,332 coordinate-paired spatial units (4.80% coverage). The reference pool contains 34,581 sample-namespaced GEO B6 WT CITE-seq cells from seven libraries. Mapping used RNA only; measured spatial protein remained evaluator-only until the assignments and reference protein transfers were fixed. A source-backed comparison of the GSE186078 supplementary antibody table and BioLegend's official TotalSeq-A Mouse Universal Cocktail V1.0 workbook links all 37 frozen targets to unique A-barcode IDs and clones. CD29 has a documented `HMB1-1` versus `HMβ1-1` spelling variant; both records identify A0570 and component catalog 102233. This verifies the evaluated individual reagents, not complete premixed-panel equivalence or assay calibration. Reference cells are algorithmic choices and do not establish true spatial cell identities.

For each cell, counts were transformed by `log1p` and centered over the fixed 37-feature panel. Per-target values were averaged within the frozen 10×10 full-universe coordinate-decile grid; bins with fewer than 20 selected cells were excluded from the correlation calculation according to the predeclared rule. The frozen manifest supports 82/100 bins. Spearman correlations compare predicted and measured bin means. This measures spatial target-protein pattern transfer, not per-cell identity or independent-donor generalization.

## Summary

| Assignment route | Defined targets | Supported bins | Median Spearman | Q1–Q3 | Interpretation |
|---|---:|---:|---:|---:|---|
| Pearson | 37/37 | 82/100 | 0.0427 | −0.0691 to 0.2534 | Weak overall median; some targets are higher, with substantial target-to-target variation. |
| Tangram, 20 epochs | 37/37 | 82/100 | −0.0024 | −0.0485 to 0.1805 | Median is near zero; the observed run is not evidence of convergence or recommendation. |
| Uniform random unique control, seed 20261114 | 37/37 | 82/100 | 0.0232 | −0.0804 to 0.0735 | Establishes a no-expression-information baseline; one seed is not a null distribution. |

The intervals overlap substantially and Pearson's median is close to the single random control. This one-source study therefore has no clear method winner and does not qualify Pearson or Tangram for recommendation. The comparison also does not establish that the 37 displayed target labels represent equivalent antibody clones across assays.

## Per-target Spearman correlations

| Target | Pearson | Tangram | Random control |
|---|---:|---:|---:|
| CD24 | −0.1477 | −0.0134 | −0.1049 |
| CD25 | −0.0145 | −0.1182 | −0.2415 |
| CD62L | −0.1800 | 0.2167 | 0.1317 |
| CD54 | 0.0565 | 0.2833 | 0.0693 |
| CD83 | −0.2934 | 0.2712 | −0.0714 |
| CD68 | 0.1352 | 0.2980 | −0.1439 |
| CX3CR1 | −0.0206 | 0.0853 | 0.0320 |
| CD4 | 0.1257 | −0.0485 | 0.1164 |
| CD5 | 0.1459 | −0.0445 | −0.0710 |
| CD8a | 0.7479 | 0.3977 | 0.1333 |
| CD23 | 0.0905 | 0.0188 | −0.1196 |
| CD29 | 0.5798 | 0.0422 | −0.0790 |
| CD38 | 0.0058 | −0.0035 | 0.1290 |
| CD45 | 0.1239 | −0.2108 | 0.0617 |
| CD49d | 0.5692 | −0.0334 | 0.0735 |
| CD69 | −0.1780 | −0.0011 | −0.0860 |
| CD86 | 0.6391 | 0.3156 | 0.0578 |
| CD106 | −0.0590 | −0.0024 | −0.1433 |
| CD19 | 0.2534 | −0.1325 | 0.0464 |
| CD11c | 0.5517 | 0.2415 | −0.0518 |
| CD73 | 0.4233 | 0.1665 | 0.0949 |
| FceRIa | −0.2464 | −0.0590 | −0.0453 |
| IgD | 0.0966 | −0.0157 | −0.1173 |
| CD36 | 0.0427 | 0.1805 | −0.2476 |
| XCR1 | −0.1164 | −0.0129 | −0.0066 |
| CD48 | −0.1291 | 0.0889 | −0.1750 |
| CD102 | 0.8352 | 0.2328 | 0.0965 |
| CD137 | −0.0691 | 0.0173 | 0.0289 |
| CD43 | −0.4100 | −0.2644 | −0.0401 |
| CD49f | 0.0349 | 0.2425 | 0.0232 |
| CD63 | 0.0067 | −0.0687 | 0.0626 |
| CD11a | −0.5063 | −0.0026 | −0.0804 |
| IgM | 0.1617 | −0.0279 | 0.1158 |
| CD103 | 0.4774 | −0.0833 | 0.0369 |
| CD20 | −0.0065 | −0.0590 | 0.0758 |
| CD71 | 0.5807 | −0.1888 | 0.1096 |
| CD41 | 0.0045 | 0.0500 | −0.0639 |

## Execution and provenance

- Tangram completed 10,000 unique assignments with full native score support (345,810,000 supported query/reference edges), then passed exact RNA transfer audit for all selected cells and 28,692 reference features. The run used 20 epochs, one enforced CPU, 7,856.86 seconds, sampled peak process-tree RSS 20,146,839,552 bytes, and 1,466,836,903 output bytes. Its assignment used the disclosed `scipy_exact_rectangular_assignment` unique decoder; this is an adapter/decoder result, not native Tangram cell identity.
- Pearson completed 10,000 unique assignments with full candidate support. Its selected reference RNA transfer passed exact audit. The original mapping run took 2,116.87 seconds with sampled peak process-tree RSS 10,177,007,616 bytes on one enforced CPU; its mapping output was 2,794,317,738 bytes.
- The random control sampled a uniform injection without replacement from the same 34,581-reference pool using seed 20261114. It produced 10,000 unique references and did not read measured spatial protein during assignment.
- The three evaluator operations each completed with worker exit code 0, one enforced CPU, about 3.1–3.4 seconds and about 180–187 MB sampled peak process-tree RSS. Every target was defined; the same 82 bins were used for all routes.
- Clean-source reproduction: Tangram commit `308e78139b3cce0a40a1482d0935cb4fa40316d4` replayed the 10,000-cell mapping with element-wise identical ordered assignments and native scores versus the original mapping. A separate `paired_assignment_transfer` run from clean commit `ea0c97ca379d705d1dfeea6d54f2bef6dd7d3f60` verified every transferred protein value across 10,000 cells × 37 features and read no evaluator truth (2.74 s, 199,188,480-byte sampled peak RSS). The clean-source evaluator then read only the separate observed protein and reproduced 37/37 defined targets, 82/100 evaluable bins, median Spearman −0.002427 (Q1 −0.048487, Q3 0.180526), in 1.83 s and 185,450,496-byte sampled peak RSS. Machine-readable evidence is under `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v2/`. This clean reproduction resolves source cleanliness and data-flow provenance for this comparison; it does not change the one-sample scientific limitation or support a method recommendation.
- The first Pearson evaluator attempt stopped while serializing a NumPy boolean in mapping provenance; the next attempt exposed that the operation lacked the standard `result.json` expected by the job supervisor. Both failed job records are retained. The JSON scalar conversion and standard result record were added and tested before the successful retry; the frozen metric calculation was unchanged.

Machine-readable reports:

- Pearson: `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/pearson_spatial_protein_evaluation_retry2_v1/evaluation.json`
- Tangram: `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/tangram_spatial_protein_evaluation_v1/evaluation.json`
- Random control: `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/random_spatial_protein_evaluation_v1/evaluation.json`

The frozen 99-replicate selected-reference permutation test found no detectable spatial-pattern association: Pearson median Spearman 0.04265 versus null q95 0.04625 (empirical p=0.08), and Tangram −0.00243 versus null q95 0.04055 (p=0.50). The earlier one-seed random assignment remains a separate baseline and does not replace the null test. This is one dispersed subquery from one spatial sample paired to a pooled reference without verified donor correspondence. The clean Tangram reproduction supports source and transfer auditability; it does not resolve full-chip reference sufficiency, establish independent protein replication, assay calibration, per-cell identity, or a method recommendation.
