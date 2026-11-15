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
