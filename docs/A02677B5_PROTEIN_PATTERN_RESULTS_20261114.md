# A02677B5 frozen-subquery protein-pattern comparison

## Design and interpretation

This report evaluates one fixed `cell_unique` subquery of 10,000 cells selected from 208,332 coordinate-paired spatial units (4.80% coverage). The reference pool contains 34,581 sample-namespaced GEO B6 WT CITE-seq cells from seven libraries. Mapping used RNA only; measured spatial protein remained evaluator-only until the assignments and reference protein transfers were fixed. A source-backed comparison of the GSE186078 Supplementary Data 1 antibody table with BioLegend's official TotalSeq-A Mouse Universal Cocktail V1.0 (199901) barcode/clone workbook now links all 37 frozen protein targets by unique A-barcode ID and clone. For CD29, the supplementary table spells the clone `HMB1-1`, while BioLegend writes `HMβ1-1`; both identify A0570 and component catalog 102233. This verifies the individual reagents in the evaluated 37-feature domain, not equivalence of the complete premixed panels or assay calibration. Reference cells are algorithmic choices and do not establish true spatial cell identities.

The sources differ in sex, cohort, and premixed panel. STOmics identifies A02677B5 as male C57BL/6 thymus from a 6–8-week-old mouse, processed with Stereo-CITE T FF V1.0. The SAW mouse panel documentation names TotalSeq-A Mouse Universal Cocktail V1.0, catalog 199901. The GSE186078 study used a 111-antibody TotalSeq-A mouse panel, catalog 900003217, and reports female mice aged 4–8 weeks. The cohorts are independent and do not have donor-level pairing. Although the complete premixed panels are not equivalent, the official 199901 workbook resolves all 128 SAW panel sequences to product targets and clones, and the GSE186078 supplementary table resolves its 111 antibody features to BioLegend component catalogs, clones and A-barcode IDs. The 37 evaluated features match by barcode and clone across these sources. The comparison remains a single-source, cross-cohort spatial-pattern evaluation; it does not establish assay calibration or identity.

For each cell, counts were transformed by `log1p` and centered over the fixed 37-feature panel. Per-target values were averaged within the frozen 10×10 full-universe coordinate-decile grid; bins with fewer than 20 selected cells were excluded from the correlation calculation according to the predeclared rule. The frozen manifest supports 82/100 bins. Spearman correlations compare predicted and measured bin means. This measures spatial target-protein pattern transfer, not per-cell identity or independent-donor generalization.

## Summary

| Assignment route | Defined targets | Supported bins | Median Spearman | Q1–Q3 | Interpretation |
|---|---:|---:|---:|---:|---|
| Pearson | 37/37 | 82/100 | 0.0427 | −0.0691 to 0.2534 | Weak overall median; some targets are higher, with substantial target-to-target variation. |
| Tangram, 20 epochs | 37/37 | 82/100 | −0.0024 | −0.0485 to 0.1805 | Median is near zero; the observed run is not evidence of convergence or recommendation. |
| Uniform random unique control, seed 20261114 | 37/37 | 82/100 | 0.0232 | −0.0804 to 0.0735 | Establishes a no-expression-information baseline; one seed is not a null distribution. |

The original single-seed control and target-wise interquartile ranges remain descriptive. The separate frozen 99-replicate selected-reference permutation test found that neither route exceeded its null q95, so this one-source study shows no detectable spatial-pattern association and supports no method recommendation. The later source-backed crosswalk links the 37 evaluated individual reagents; it does not establish complete premixed-panel equivalence or assay calibration.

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
- The first Pearson evaluator attempt stopped while serializing a NumPy boolean in mapping provenance; the next attempt exposed that the operation lacked the standard `result.json` expected by the job supervisor. Both failed job records are retained. The JSON scalar conversion and standard result record were added and tested before the successful retry; the frozen metric calculation was unchanged.

The paired-reference audit/preparation outputs and Pearson/Tangram mapping configs record package `0.1.0.dev1`, source commit `556c86ccffc53bb49353ae1a56347a5ec04b4d89`, and `worktree_dirty: true`. These runs remain exploratory evidence and do not qualify as clean-checkout or release acceptance. Reconcile and commit the relevant source changes before repeating only the affected checks under a clean worktree; declare the replay budget before submitting any mapping run.

## Selected-reference permutation-null evaluation (2026-11-18)

The saved Pearson and clean-Tangram transferred protein predictions were evaluated without rerunning mapping, using the same frozen 10,000-cell subquery, 37 target-label panel, 82 supported spatial bins and per-cell `log1p` CLR transform. For each null replicate, the selected reference protein rows were uniformly permuted across the fixed query IDs before the evaluator read measured spatial protein. This preserves the selected reference pool and paired measurements while breaking their spatial association. Prediction assignments and all 99 null assignments were frozen before evaluator protein values were loaded. Both runs used NumPy PCG64 seed `20261118`; scores are medians over the common 37-target axis.

| Route | Observed median Spearman | Permutation-null q95 | Empirical upper-tail p | Decision on this subquery |
|---|---:|---:|---:|---|
| Pearson | 0.04265 | 0.04625 | 0.08 | Does not exceed the frozen null threshold. |
| Tangram, 20 epochs | −0.00243 | 0.04055 | 0.50 | Does not exceed the frozen null threshold. |

The 99-replicate test does not support a detectable spatial protein-pattern association for either route on this fixed case. It does not establish per-cell identity, whole-chip performance or independent-source generalization. The original single-seed random control remains a separate result; the permutation analysis supplies a conditional null rather than replacing that control. The observed medians reproduce the earlier evaluator values up to rounding, and the original per-target table remains applicable. All 37 evaluated individual reagents have since been linked by A-barcode ID and clone; complete premixed-panel equivalence and assay calibration remain unverified.

Both registered evaluator jobs completed with worker exit code 0, one CPU affinity enforced, no budget termination and the declared 4 GiB memory/1 GiB disk/1,800-second timeout budgets. Pearson used 7.90 seconds, sampled peak process-tree RSS 191,602,688 bytes and wrote 1,477,769 bytes. Tangram used 11.33 seconds, sampled peak process-tree RSS 191,672,320 bytes and wrote 2,407,923 bytes. The clean evaluation worktree commit was `ae8bc6807cdd3079c8c51df9f2fd8d0d076224e0` (`worktree_dirty: false`; NumPy 2.0.2, SciPy 1.14.1, AnnData 0.11.1, psutil 7.0.0).

Machine-readable evaluation reports are `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/pearson_spatial_protein_permutation99_20261118_v1/evaluation.json` and `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v2/tangram_spatial_protein_permutation99_20261118_v1/evaluation.json`. Supervised job records are under `/data/linzishu/spatialmapkit/jobs/a02677b5_protein_pattern_null99_pearson_20261118/` and `/data/linzishu/spatialmapkit/jobs/a02677b5_protein_pattern_null99_tangram_20261118/`.

Machine-readable reports:

- Pearson: `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/pearson_spatial_protein_evaluation_retry2_v1/evaluation.json`
- Tangram: `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/tangram_spatial_protein_evaluation_v1/evaluation.json`
- Random control: `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/random_spatial_protein_evaluation_v1/evaluation.json`

This is one dispersed subquery from one spatial sample paired to a pooled reference without verified donor correspondence. It meets the minimum measured spatial-protein case requirement within its frozen scope. It does not resolve the full-chip reference shortage, provide independent protein replication or assay calibration, demonstrate per-cell identity, or qualify either method.

Source records: [STOmics A02677B5 sample page](https://en.stomics.tech/col1301/index), [SAW mouse protein panel specification](https://stereotoolss-organization.gitbook.io/saw-user-manual-v8.2/tutorials/preparation-of-reference/set-protein-panels), [GSE186078 GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186078), and [GSE186078 primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10457207/).
