# MIBC GEO held-out RNA transfer design

Status: source intake and full-axis held-out input preparation are complete. The four complete Xenium samples that fit the 35,853-cell reference were screened in frozen accession order using the same seed-20261114 80/20 stable-feature split. **None is method-admissible on the full matching axis:** GSM9625559/A1R2 has 191 zero-input cells, GSM9625560/A1R4 has 15, GSM9625562/A1R6 has 44, and GSM9625563/A2R2 has 128. Across all 4,999 shared stable features, respectively 182, 13, 36 and 95 cells have no measured RNA signal. Pearson/cosine cannot score zero vectors; scVI rejects zero-count query rows, and the current Tangram adapter has no validated support contract for them. No method run is authorized for these cases absent a source-supported correction or a validated full-axis support rule. The registered evaluator example is a contract template only; it is not a completed evaluation.

## Claim and scope

This case evaluates recovery of measured Xenium RNA features that mapping methods do not receive. The query is the complete Xenium matrix GSM9625559 (A1R2). The reference contains the complete scRNA matrices GSM9625551–GSM9625558. The case uses the first feasible Xenium accession in the frozen GEO intake order, before any mapping outcome is observed. The other feasible Xenium samples remain available for a later replication decision; the infeasible GSM9625561 query must not be cropped.

The case represents the exact deposited GEO matrices. The five deposited Xenium matrices contain 131,875 cells, while the paper reports 185,149 cells. The difference remains unexplained. The paper describes the scRNA and Xenium tumors as additional cohorts, but the released sample accessions are not linked one-to-one to donors. The result can support held-out measured-RNA transfer on this GEO release. It cannot support complete-paper-cohort coverage or cell-identity accuracy. Four samples from one study do not count as four independent dataset sources.

## Frozen preparation

`examples/benchmark/prepare_mibc_geo_rna_holdout.py` reads the complete query H5AD and the eight complete 10x MTX reference directories. It checks unique, nonempty sample axes; nonnegative finite values; integer Matrix Market input; declared matrix dimensions and stored-entry counts; and complete sample membership. It namespaces each cell ID with its GEO accession so repeated local barcodes cannot collide.

The script intersects stable feature IDs across all nine matrices, sorts that shared axis, and uses NumPy `default_rng(20261114)` to permute it. The first 20% of the permuted IDs form evaluator-only held-out RNA; the remaining 80% form the method input. The script writes the full query and reference cell axes to the matching domain, plus separate query and reference held-out matrices under `truth/`. It reopens each written H5AD and checks every saved value in 1,024-row blocks against the selected source matrix. It records exact feature lists, source paths and accessions, code/dependency identity, resource preflight and claim limits in the output manifest. Mapping configuration must reference only `inputs/`; evaluator configuration may read `truth/` after mapping completes.

The preparation script does not pick cells, features, methods, or budgets based on mapping or evaluation results. No data, generated matrix or run output belongs in Git.

## First full-axis mapping attempt

The first frozen Pearson attempt used the complete 29,816 × 35,853 domain and the declared one-CPU, 96 GiB, six-hour budget. The worker stopped after 948.6 seconds with `InfeasibleMapping`: at least one query cell had no supported Pearson candidate. The run used 22,159,642,624 sampled peak tree-RSS bytes, so the failure was not caused by the resource cap. A read-only input audit found 191 of 29,816 query cells with all-zero counts on the 4,000 matching genes; all 35,853 reference cells had nonconstant vectors. Pearson cannot define a correlation for those zero query vectors. The full query axis therefore remains infeasible for this comparator, and the case does not yield an RNA-transfer evaluation.

After the bounded-worker input gate was added, the same frozen case was resubmitted without changing its data, method, or budget. The supervisor recorded the same `InfeasibleMapping` after 4.8 seconds with a sampled peak tree RSS of 919,916,544 bytes. The worker wrote no mapping result. This confirms the early gate avoids the former all-pairs scoring cost while preserving the failure.

The bounded worker now checks Pearson and cosine query support after its resource preflight and before allocating the all-pairs score matrix. It also verifies that the score-supported reference pool is large enough for every required cell or spot-capacity assignment. The focused workflow tests pass. The check preserves the full-axis rule and reports the unsupported-cell count; it does not remove cells. The scVI adapter rejects zero-count query cells before model construction. Tangram has no pre-model full-axis support proof in the current adapter; running it would consume a large training budget before the project can establish that its output yields supported unique assignments for every query cell. No Tangram/scVI run should be treated as an admissible retry absent a source-supported correction or validated method-specific full-axis support contract. Do not crop, omit zero cells, or create artificial nonzero values.

`examples/benchmark/mibc_geo_rna_holdout_pearson_v1.json` records the failed A1R2 Pearson path for audit; it points to the existing `pearson_v1` output and is not a retry instruction. `mibc_geo_rna_holdout_evaluator_v1.json` and its operation config freeze only that case's evaluator-only truth boundary and 999-gene held-out measurements for a future eligible run. The Tangram/scVI entries are explicitly named pending eligibility; an evaluator `unscored` status is not a method result. A1R4, A1R6 and A2R2 each have separate, round-trip-checked prepared inputs under `outputs/mibc_gsm9625560_rna_holdout_v1/`, `outputs/mibc_gsm9625562_rna_holdout_v1/` and `outputs/mibc_gsm9625563_rna_holdout_v1/`. Their manifests record the same 4,000/999 disjoint feature axes as A1R2; independent coordinate checks matched every cell ID and x/y value. A1R4 has 13 all-shared-feature zero cells, A1R6 has 36 and A2R2 has 95. These are input eligibility findings, not method results. Do not extend this study to more methods or later samples under the unchanged matching split; no mapping or evaluator-truth access was added for these cases.

## Evaluation and comparisons

Mapping methods receive the same complete 29,816-cell query axis, complete 35,853-cell reference pool, and frozen matching-feature list. Each method must retain its native support and scores, use the declared `cell_unique` decoder, and report the decoder as an adaptation when applicable. No reference cell may be reused.

After mapping, transfer the held-out measured RNA from the selected reference cells using namespaced reference IDs. The evaluator compares the transferred reference values with the query's separate held-out measured RNA artifact. Report per-feature Pearson correlation, detection AUROC and average precision where defined, feature-scale MSE, the number of defined features, and cell/feature coverage. Preserve undefined features and failed methods. Compare each method with the same fixed-seed random unique-assignment control. Do not combine metrics into one score.

The study can qualify only this narrow RNA-transfer case. It does not establish direct identity, spatial location accuracy, or broad method superiority. Pearson and cosine remain transparent comparators. Tangram and scVI remain experimental until source, dependency, resource, native-support and cross-source evidence gates pass.

## Resource gate and stop rule

Preparation uses one thread, an 8 GiB memory ceiling, a 4 GiB output ceiling, and at least 4 GiB free disk reserve. The script performs a conservative memory and disk preflight; it does not assert measured peak usage. Before mapping, inspect the prepared axes and current server resources, estimate dense score/support/decoder storage for the full 29,816 × 35,853 pair domain, then declare method-specific memory, disk, thread, wall-time and output caps. On gs150, all three candidate preflights passed against the full pair domain:

| Route | Isolated environment | Estimated working set | Declared memory | Wall limit | Output limit | Disk reserve |
|---|---|---:|---:|---:|---:|---:|
| Pearson comparator | `runtime/core-py312-isolated-v1` | 53,720,400,256 bytes | 96 GiB | 6 hours | 16 GiB | 64 GiB |
| Tangram 1.0.4, 20 epochs | `runtime/tangram-py312-v1` | 112,713,872,640 bytes | 128 GiB | 12 hours | 32 GiB | 64 GiB |
| scVI 1.2.1, 200 epochs | `runtime/scvi-py312-v1` | 87,985,468,928 bytes | 128 GiB | 12 hours | 16 GiB | 64 GiB |

The preflight observed 527,962,570,752 bytes of available memory and 4,703,341,047,808 bytes of free disk. These are point-in-time host readings, not guaranteed reservations. The three estimates include dense all-pairs assignment storage and the method-specific allowance, but they are not measured peak RSS. All runs use one CPU thread and enforce process-tree memory, wall time, output and disk-reserve caps through the detached supervisor. Use the dependency locks in `environments/` and keep the method-specific native/adapted outputs disclosed.

Do not begin a method whose full input cannot fit the declared budget or whose scoring rule cannot support every required query cell. The failed Pearson attempt closes this comparator case unless the input changes through a documented, scientifically justified source correction. Do not crop the query, omit zero cells, or increase budgets to bypass the failure.

If the first method fails because of an input or implementation defect, fix and document that root cause before a retry. If a method completes but provides no interpretable transfer signal, audit the split, feature mapping, source value semantics and evaluator before extending to the other Xenium samples.
