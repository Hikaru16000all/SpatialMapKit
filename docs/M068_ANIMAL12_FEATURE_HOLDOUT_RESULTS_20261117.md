# M068 animal-12 held-out RNA results

Status: completed as one case-specific modality-recovery evaluation. This result does not qualify a mapping route or establish cross-source generalization.

## Frozen split and mapping

The query is the 5,787-cell `spatial_12` test unit from `examples/benchmark/m068_animal_split_v1.json`. The split manifest records `selection_truth_used=false`. The reference contains 14,284 cells. From 155 shared query/reference genes, seed `20261117` fixed 124 mapping features and 31 evaluator-only features. The preparation record reports that held-out values were materialized only for the evaluator, excluded from mapping inputs, and passed value and axis audits.

Pearson and Cosine each assigned all 5,787 query cells to 5,787 distinct observed reference cells without reference-pool subsampling. Both transferred the selected reference cells' original measured RNA values. The mapping records state `truth_read=false`; the separate evaluator records `truth_read=evaluator_only` and `transfer_values_exact=true`.

## Held-out feature results

The metric is mean Pearson correlation over the frozen held-out genes. Each method has defined metrics for 31 of 31 genes. The null comparison uses the same 30 genes defined for both methods and all null replicates.

| Method | Mean over all 31 genes | Mean on common 30-gene axis | Full-pool uniform injection: mean / q95 | Selected-reference permutation: mean / q95 | Empirical upper-tail p for both nulls |
|---|---:|---:|---:|---:|---:|
| Pearson | 0.09244 | 0.09477 | 0.00024 / 0.00472 | -0.00041 / 0.00365 | 0.01 |
| Cosine | 0.10384 | 0.10655 | 0.00024 / 0.00472 | -0.00034 / 0.00386 | 0.01 |

Each null uses 99 replicates with seed `20261117`. The empirical p value of 0.01 is the smallest value resolvable with this replicate count. Both method scores exceed the 95th percentile of both null distributions on the common feature axis. This supports a case-specific held-out RNA signal above these assignment nulls. It does not establish that either comparator is generally better, and the small difference between Pearson and Cosine is not a method recommendation.

## Measured resources and provenance

| Stage | Pearson | Cosine |
|---|---:|---:|
| Mapping peak process-tree RSS | 1.69 GB | 1.79 GB |
| Mapping wall time | 57.8 s | 61.6 s |
| Random-null peak process-tree RSS | 424 MB | 409 MB |
| Random-null wall time | 34.0 s | 32.0 s |

Mapping CPU affinity was enforced to one CPU. The Pearson mapping configuration records source commit `58c4287` and `worktree_dirty=true`, because its configuration files had not yet been committed. Preserve that provenance limitation; do not describe that run as a clean-source release acceptance. The Cosine mapping records clean commit `f3fcdde`. Both null evaluations record clean commit `7737b05`.

Evidence is retained under `outputs/m068_animal12_feature_holdout_seed20261117_v1/`, `outputs/m068_animal12_feature_holdout_pearson_v1/`, `outputs/m068_animal12_feature_holdout_cosine_v1/`, `outputs/m068_animal12_feature_holdout_pearson_null99_v1/` and `outputs/m068_animal12_feature_holdout_cosine_null99_v1/`. These ignored data and result files are not committed.

## Interpretation limits

- This is one animal held out within one M068 source. The 99 null replicates quantify assignment-null variation within this case; they are not independent biological replications.
- The result measures recovery of withheld spatial RNA features after assignment. It does not measure cell identity accuracy, location accuracy, or performance on a new study or donor.
- Pearson and Cosine are reference comparators. Neither is a qualified mechanism-complementary route for release.
- One of the 31 held-out genes is absent from the common-defined null comparison axis. Both all-defined and common-axis scores are reported so the coverage distinction stays visible.
