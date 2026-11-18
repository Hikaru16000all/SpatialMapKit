# M068 animal-12 Tangram held-out RNA results

Status: completed as one case-specific `cell_unique` modality-recovery evaluation. Under the project-level route review dated 2026-11-18, Tangram with the disclosed project decoder is qualified for measured RNA recovery on this named case only. Its global method status remains experimental.

## Frozen split and mapping

This evaluation used the seed-`20261117` feature split on the 5,787-cell animal-12 query and the complete 14,284-cell reference. Of 155 shared genes, 124 were available to mapping and 31 were held out for evaluation. The registered preparation operation passed its value and axis audit and recorded that held-out values were excluded from mapping inputs. The local and remote preparation manifests were compared before mapping; query order and ordered training/held-out feature IDs matched exactly.

Tangram used its pinned 1.0.4 environment, 1,000 epochs, seed 0 and learning rate 0.1, followed by the project's disclosed unique decoder. All 5,787 query cells received distinct references; the mapping record reports `truth_read=false`. The run used clean source commit `7a46109ce88e04191ca3f92cf7e9086e690d02d2`, one enforced CPU, 4,681.79 seconds of worker time, 2,880,397,312 bytes sampled peak process-tree RSS, and 411,696,666 output bytes. The frozen 16 GiB memory and 10,800 second time limits were not exceeded.

The independent paired-RNA transfer audit checked all 5,787 selected rows over the full 27,998-feature reference RNA axis and found exact equality to original measured values by stable reference IDs. This verifies transfer fidelity, not assignment accuracy.

## Held-out feature results

The primary metric is mean Pearson correlation over evaluator-only genes. The null comparison uses the common axis defined across Tangram and both null families: 30 of 31 held-out genes. Both nulls used 99 replicates; the query-row bootstrap used 999 replicates.

| Method | Mean on common 30-gene axis | Full-pool uniform-injection q95 | Selected-reference permutation q95 | Empirical upper-tail p for both | 999-query bootstrap 95% interval |
|---|---:|---:|---:|---:|---:|
| Tangram | 0.11717 | 0.00472 | 0.00366 | 0.01 | [0.07573, 0.13019] |
| Pearson baseline | 0.09477 | 0.00472 | 0.00365 | 0.01 | — |
| Cosine baseline | 0.10655 | 0.00472 | 0.00386 | 0.01 | — |

Tangram defined all 31 held-out features; the common null axis defined 30. Its all-defined mean was 0.11317. The predeclared case-specific screening thresholds (common-axis mean at least 0.05, at least 25/31 common-defined features, and score above both null q95 values with empirical p no greater than 0.05) were met. The 0.01 p value is the minimum resolvable with 99 replicates. The bootstrap interval describes query-row sampling uncertainty conditional on this source and split; it is not independent-source uncertainty.

## Native soft projection and unique-decoder effect

To quantify the decoder's effect without retraining, the saved native Tangram probabilities were projected onto the same 31 held-out RNA features with Tangram's native expression-transfer formula. The saved score matrix is query-by-reference, so the projection is `native_scores @ paired_reference_heldout_RNA`; no row normalization, score reweighting, or unique decoding was applied. Query and feature IDs exactly matched the decoded evaluation. The existing `evaluate-modality` evaluator scored both predictions on the full axis.

| Prediction | Mean Pearson (31 genes) | Mean Pearson (common 30) | MSE (31-gene matrix) | Mean AP | Mean AUROC |
|---|---:|---:|---:|---:|---:|
| Native Tangram soft projection | 0.22239 | 0.22930 | 13.3512 | 0.48376 | 0.58553 |
| Project unique decoder | 0.11317 | 0.11717 | 18.4730 | 0.42448 | 0.51567 |

Tangram's native reference-to-spatial probabilities sum to one across query locations for each reference cell (maximum absolute column-sum error `9.4e-6`). Their total mass per query is not constrained to one: mean 2.468 references, range 0.00494–23.05. The native projection is therefore an aggregate of probability-weighted reference measurements, while the decoded output transfers one distinct reference row per query. On this case, decoding reduced mean held-out Pearson by 0.10922 across all 31 genes (0.11213 on the common 30) and increased matrix MSE by 38.4% relative to native soft projection.

The soft projection does not meet the `cell_unique` assignment contract and has no separately calibrated assignment-null comparison. Its higher descriptive feature-recovery metrics do not replace the decoded result's frozen null test or qualify the soft projection as a mapping route. Treat this as a case-specific measurement of the adaptation's effect. Machine-readable projections and metrics are in `/data/linzishu/spatialmapkit/outputs/m068_animal12_feature_holdout_tangram_native_projection_v1/` (`projection_manifest.json`, `evaluation.json`, `decoded_evaluation.json`, and `comparison.json`).

## Interpretation limits

- This is one held-out animal within one MERFISH source. It is not cross-source replication, identity accuracy, location accuracy, or a general method ranking.
- The positive held-out RNA signal qualifies Tangram with the project decoder for measured RNA recovery in this `cell_unique` case. Its DBiT-Plus `spot_capacity` result remains negative. These results do not qualify one universal Tangram route.
- Tangram's unique decoder is a disclosed project adaptation. Keep this result identified as Tangram with the project decoder, and do not mix it with untouched native Tangram outputs.
- The paired measurements and the feature holdout do not resolve source-export processing differences or establish physical coordinate-unit validity. Coordinate units were not an input to this matrix-based RNA-transfer run, so this uncertainty limits position-based evaluation and spatial interpretation, not the reported expression-transfer calculation.
- Outputs and job records remain outside version control under `/data/linzishu/spatialmapkit/outputs/m068_animal12_feature_holdout_tangram_v1/`, `/data/linzishu/spatialmapkit/outputs/m068_animal12_feature_holdout_tangram_null99_v1/`, and `/data/linzishu/spatialmapkit/jobs/m068_tangram_feature_holdout_map_20261117/`.
