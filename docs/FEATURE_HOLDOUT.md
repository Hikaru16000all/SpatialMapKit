# Spatial RNA feature holdout

The registered `spatial_feature_holdout_prepare` operation divides exact shared spatial/reference RNA feature IDs into a deterministic matching set and evaluator-only set. The operation sorts stable feature IDs before applying the configured seed, writes fresh H5AD inputs, strips observation annotations, retains source coordinates, and checks saved axes and values against the source files.

Run the operation through the bounded CLI or MCP operation interface:

```bash
spatialmapkit inspect-operation examples/benchmark/dbitplus_rna_feature_holdout_prepare_v1.json --operation spatial_feature_holdout_prepare
spatialmapkit submit examples/benchmark/dbitplus_rna_feature_holdout_prepare_v1.json --operation spatial_feature_holdout_prepare --job-directory /data/linzishu/spatialmapkit/jobs/dbitplus-rna-feature-holdout-v3
```

Use `mapping_inputs/spatial_training.h5ad` and `mapping_inputs/reference_training.h5ad` as method inputs. A mapping config can name the full measured reference under `paired_modalities.rna`. The shared workflow reads that paired assay only after it fixes the assignment. The method adapter receives the training-feature matrices. Keep `evaluator_only/spatial_heldout_features.h5ad` out of the mapping config and method process.

The mapping provenance carries the frozen split into the transferred RNA artifact. For a spot task, the separate modality evaluator accepts `evidence: heldout_features` only when the evaluator feature axis matches the declared held-out set and the method training features remain inside the declared training set. The evaluator sums selected original reference rows by spot, then compares those profiles with measured spatial RNA over the held-out features. The aggregate is a derived prediction; the measured evaluator values remain the source of truth.

This result concerns RNA recovery for the declared dataset and split. It does not establish individual cell identity, independent donor replication, spatial protein/ATAC transfer, or general method superiority. The DBiT-Plus categorical labels remain unsuitable as independent evaluation truth because the reference labels were transferred using the same RNA reference.

## DBiT-Plus spot RNA holdout campaign

The fixed seed-20261115 split uses 7,768 training genes and 1,942 evaluator-only genes across 1,991 spots. The registered CODEX cell counts provide the same capacities used by all three mapping routes. CODEX label proportions remain excluded from the evaluation because the labels were transferred from the same RNA reference.

The committed configs define Pearson and Cosine under the core environment, and Tangram 1.0.4 under its isolated environment with the native 1,000-epoch setting and the disclosed tie policy. The run manifests use the same training matrices, capacity file, full paired RNA source for post-assignment transfer, and the same dataset ID. The evaluator manifest stays separate and scores held-out spatial RNA only after mapping runs complete.

Use the bounded run operation once per environment:

```bash
spatialmapkit inspect-operation examples/benchmark/dbitplus_spot_rna_holdout_baseline_run_v1.json --operation benchmark_run
spatialmapkit submit examples/benchmark/dbitplus_spot_rna_holdout_baseline_run_v1.json --operation benchmark_run --job-directory /data/linzishu/spatialmapkit/jobs/dbitplus-spot-rna-holdout-baseline-v1
```

Run the Tangram operation with `runtime/tangram-py312-v1/bin/python3` and the `tangram-py312-v1` environment. The campaign budgets are explicit and sequential. Submit the evaluation manifest only after both run campaigns have supervisor-verified completion. The scores describe spot-level held-out RNA recovery for this section. They do not establish cell identity, independent donor replication, protein/ATAC transfer, or a general ranking.

## M068 animal-12 cell-level RNA holdout

The existing M068 animal-12 mapping used all 155 exact shared query/reference features. The query has 161 features, but the six outside that shared axis are `Blank_1` through `Blank_5` and `Krt90`; none is present in the reference. Therefore the existing mapping has no eligible held-out RNA feature and its auxiliary label evaluation does not count as RNA-transfer validation.

The frozen replacement split is declared in `examples/benchmark/m068_animal12_feature_holdout_prepare_v1.json`: seed `20261117`, 20% held out, 124 matching features and 31 evaluator-only measured features. The configuration covers all 5,787 animal-12 query cells and 14,284 reference cells; the eventual saved-axis and source-value audit remains pending. The metadata-only preflight passed under an 8 GiB memory budget with a 5,336,084,096-byte working-set estimate; it wrote no output data and ran no mapping or evaluation. The estimate is not a measured peak.

After the registered DBiT-Plus Tangram job is terminal, run this preparation once and require its source-value and axis audit to pass. Use the resulting 124-feature matrices for every method in the M068 comparison; transfer measured RNA from the complete paired reference only after each assignment is fixed, and keep the 31-feature spatial H5AD evaluator-only. Do not reuse the old 155-feature mapping, choose a different split after seeing scores, or claim generalization beyond this animal-held-out sample and its 31 measured features.
