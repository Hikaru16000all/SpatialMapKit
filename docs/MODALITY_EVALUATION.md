# Separate paired-modality and held-out-feature evaluation

`evaluate-modality` reads predictions and observed evaluator data in a separate command. Mapping configurations, workers and MCP methods never receive the observed truth path. The evaluator uses `obs['spatial_id']` for selected-reference outputs (otherwise observation IDs), and observed `obs_names`; both feature axes use stable `var_names`. By default, cell-task evaluation requires identical complete cell/feature ID sets and explicitly reorders observed rows/columns. Missing, duplicated or extra identities fail without implicit intersections. For measured modalities with a smaller declared observation domain, set `coverage_policy: "observed_subset"` in the evaluator modality specification (or pass `--coverage-policy observed_subset` to the CLI). Then every observed cell ID must exist in the mapping, all feature IDs must still match exactly, and scores use exactly the observed rows in truth order. Reports retain predicted, observed and scored cell counts, unscored prediction count, scored IDs and prediction coverage. This option never intersects IDs silently and is rejected for spot mappings. Spot-capacity outputs retain one transferred reference row per assigned cell; when their transfer metadata declares `spot_capacity`, the evaluator sums those original measured rows by spot and compares against observed spot profiles. A spot with declared zero capacity has no transferred rows and receives an all-zero aggregated prediction, while the declared complete spatial axis still has to match observation IDs exactly. The report keeps this aggregation explicit in `prediction_aggregation` and `prediction_value_semantics`; the aggregate does not establish direct cell identity. Use `generated_auxiliary` for a general measured-profile reconstruction check. A frozen, disjoint feature split may instead declare `heldout_features`; the report still identifies the prediction as a sum of selected original reference measurements by spot.

For an existing 10x multiome HDF5 with `Gene Expression` and `Peaks` feature types, `prepare-10x-multiome-reference SOURCE.h5 --output NEW_DIRECTORY --memory-gib 16 --disk-gib 1 --max-output-gib 8` writes `reference_rna.h5ad` and `reference_atac.h5ad` with the same complete barcode order. It retains source feature IDs and original nonnegative integer counts and audits every written value in bounded row blocks. Preflight estimates RAM and output size and requires free disk for the projected outputs plus the declared `--disk-gib` reserve. This prepares an RNA-anchored paired reference for supported mapping methods; it does not stage spatial coordinates, create query truth, validate biological pairing, or admit a dataset to formal ranking. Keep source provenance and assay-specific admission evidence with the generated reference. MCP/Skill users can inspect and submit the same bounded operation as `multiome_reference_prepare` with a `source`, new `output`, and standard resource `budget`.

The existing-data GSE233153 development reference configuration is `examples/benchmark/gse233153_mge_multiome_reference_prepare_v1.json`. Its sample-specific condition/region conflict is retained in the dataset catalog; this reference is not admitted to formal accuracy ranking.

This configuration was executed on the existing source file at `/data/linzishu/spatialmapkit/data/gse233153_mge_multiome_reference_v1/source/GSM7404731_e15_WT.h5`; no download was performed. The source size was 180,062,783 bytes. The import returned exact RNA and ATAC count round-trips and identical ordered barcode axes for 14,407 cells, 32,286 RNA features and 156,499 peaks. Preflight estimated 8,003,878,400 working bytes, with a 16 GiB memory budget, 1 GiB disk reserve and 8 GiB output cap. The supervisor record reports one enforced CPU, 534.47 seconds wall time, 2,826,125,312 bytes sampled peak tree RSS and 983,745,258 output bytes (RNA H5AD 305,521,034 bytes; ATAC H5AD 678,222,659 bytes). The registered-path audit found the source, config and both references present, while explicitly not reading their contents. These results verify import and resource behavior only; the sample-specific region/condition inconsistency remains unresolved, and there is no spatial query or accuracy evaluation.

```text
spatialmapkit evaluate-modality --predicted RUN/transferred_atac.h5ad --observed EVALUATOR/observed_atac.h5ad --evidence paired_measured_modality --memory-mib 512 --block-features 64 --output NEW_REPORT.json
```

For an existing 10x Chromium RNA + Antibody Capture HDF5, or Xenium Onboard Analysis v4 gene-and-protein HDF5, `prepare-paired-assay-holdout SOURCE.h5 OUTPUT_DIR --dataset-id DATASET_ID --test-fraction 0.1 --seed 20261113` creates disjoint train/query cells. Every source requires an explicit stable `--dataset-id`; Xenium also accepts `--cells-csv cells.csv.gz` to require an exact ordered barcode match and retain query centroids. Xenium's `Protein Expression` feature type is kept as scaled mean protein intensity, not relabeled as antibody counts; both assays retain the source barcode axis. Only train RNA/protein and query RNA are method inputs; held-out protein is evaluator-only. The command also writes cosine/Pearson mapping configs plus separate campaign-run and campaign-evaluate manifests. `--mapping-memory-gib`, `--mapping-disk-gib`, `--mapping-timeout-seconds`, and `--mapping-max-output-gib` set each method's limits; the campaign supervisor budget is derived to cover both sequential methods. Identity accuracy is not evaluated: a query's source barcode has deliberately been removed from the reference candidate pool and cannot be a valid reference-identity target. With `--cells-csv`, the holdout represents cells from one spatially measured specimen but does not test region-held-out or donor-level generalization. Without spatial metadata, it is a nonspatial assay-transfer control.

The same preparation is available as the registered `paired_assay_holdout_prepare` operation through CLI `inspect-operation` / `run-operation`, Python `inspect_operation` / `run_operation`, and MCP `inspect_operation` / `submit_operation`. Its config separates the preparation budget from the method budgets:

```json
{
  "schema_version": 1,
  "source": "source.h5",
  "output": "holdout",
  "dataset_id": "xenium_rcc_protein_spatial_cell_holdout_v1",
  "cells_csv": "cells.csv.gz",
  "test_fraction": 0.01,
  "seed": 20261113,
  "memory_gib": 4,
  "mapping_budget": {
    "memory_gib": 128,
    "disk_gib": 20,
    "threads": 1,
    "timeout_seconds": 9000,
    "max_output_gib": 16
  },
  "budget": {
    "memory_gib": 8,
    "disk_gib": 2,
    "threads": 1,
    "timeout_seconds": 1800,
    "max_output_gib": 4
  }
}
```

The inspector checks source dimensions, paired feature types, optional complete ordered cell IDs and centroids, preparation RAM/disk estimates, and output limits before the worker starts. The generated method campaign remains a separate operation; it must pass its own fresh resource preflight before execution.

`prepare-paired-reference SOURCE.h5 OUTPUT_DIR` writes complete paired RNA and protein H5ADs, and `audit-paired-reference SOURCE.h5 REFERENCE_DIR NEW_REPORT.json` independently reopens the source HDF5 to check every value and both ordered axes. For Xenium `Protein Expression`, the source audit reports the marker IDs, `scaled_mean_protein_intensity` value semantics and source-declared protein scaling factor without applying a rescaling. A paired reference remains a data-preparation result; verify sample provenance and freeze the evaluator-only split before any mapping or recommendation.

Applied to the already available 10x PBMC TotalSeq-B matrix on gs150, the seeded split contained 7,078 train and 787 anonymous query cells, 33,538 RNA features and 17 antibody features. Both truth-free methods completed on one CPU (cosine 18.64 s, Pearson 18.46 s; sampled peak tree RSS about 0.67 GiB). Evaluator-only protein recovery was scored over the full 787 × 17 matrix: mean feature Pearson 0.50916/0.50897 and raw-count MSE 1,200,435.72/1,200,577.50 for cosine/Pearson. AP was defined on only 4/17 features (mean 0.98970/0.98969); mean AUROC was 0.53940/0.53939. These near-tied descriptive metrics are not a recommendation, donor/spatial generalization, or identity accuracy. Exact transferred protein values separately passed `audit-mapping-transfer`. The retained report is `/data/linzishu/spatialmapkit/outputs/pbmc_protein_holdout_evaluation_v4/evaluation.json` on gs150. An earlier exploratory report scored query barcodes against the absent source rows and is invalid as an identity target; it is excluded from method-performance claims.

Evidence is explicitly `paired_measured_modality`, `heldout_features` or `generated_auxiliary`. Paired-measured mode requires the prediction's original-value transfer disclosure and rejects declared generated values. This is a provenance check, not independent verification against reference measurements. A held-out declaration alone does not prove training-feature exclusion. Cell-level `heldout_features` always requires matching frozen mapping-input and evaluator-only split metadata, even if the prediction and truth feature axes happen to be identical; same-axis inputs without split provenance are not accepted as held out. For spot-capacity `heldout_features`, the mapper and evaluator additionally require matching split IDs, feature lists and H5AD roles propagated by the frozen splitter; this checks internal consistency of the recorded split but is not an independent attestation that source preparation was honest. These source/split guarantees still require a qualified dataset/task protocol. Predicted spot rows are summed from selected references before scoring. Generated recovery never becomes direct cell identity accuracy.

Reports retain feature IDs, spatial IDs, per-feature Pearson/Spearman/MSE, overall MSE and valid/undefined counts. They also report per-feature detection average precision and AUROC, defining an observed positive as `value > 0` and using the predicted nonnegative measured value as the ranking score. AP is accumulated at tied-score thresholds; AUROC uses average ranks for ties. Features whose observed values contain only positives or only negatives have undefined detection metrics and remain JSON null. These are per-feature detection auxiliaries (useful for sparse ATAC), not identity accuracy. Constant correlations remain JSON null and are excluded only from the explicitly reported valid-feature mean. Counts are not normalized, binarized, clipped or rescaled; depth affects raw MSE. Identity-truth benchmark campaigns report a separate common-query comparison for successfully scored cases sharing a dataset ID, excluding missing or conflicting annotations.

## Assignment null distributions

Use the registered `random_null_evaluation` operation after a completed mapping and exact paired-modality transfer exist. Its frozen query manifest, mapping result, transferred prediction, paired-reference modality and evaluator-only truth must all describe the same task and ordered assignment slots. The operation verifies the saved transferred values against the selected rows in the paired reference before reporting null scores.

The operation reports two distinct controls. `uniform_injection` samples without replacement from the complete eligible reference pool, independently of expression features. For `cell_unique`, it draws one reference per query cell; for `spot_capacity`, it draws distinct references across all source-backed capacity slots and restores the declared spot aggregation. `conditional_permutation` shuffles the method-selected reference IDs across every query or capacity slot, retaining the selected set. A within-spot shuffle is not used because it leaves spot sums unchanged. Both assignment ensembles are fixed before the evaluator reads truth values.

The config declares `modality` and `evidence`, a fixed `seed`, `replicates` (99 for a formal run), `block_features`, `memory_mib`, a new output directory and the standard resource budget. RNA uses mean per-feature Pearson, protein uses mean per-feature Spearman, and ATAC uses mean per-feature detection AUROC as the primary score. The operation reports the score distribution, empirical upper-tail probability, 95th percentile, central 95 percentile interval, common-defined feature axis and per-feature undefined counts. It writes only the score table and feature summary; it does not write one prediction H5AD per replicate. The 95th percentile is descriptive evidence, not a universal pass threshold. Freeze one primary metric before examining the results and interpret it with effect size, coverage, uncertainty, source qualification and resource use.

Example registered-operation config:

```json
{
  "schema_version": 1,
  "mapping": "mapping.json",
  "prediction": "transferred_rna.h5ad",
  "query_manifest": "frozen_query_or_spot_holdout_manifest.json",
  "reference_modality": "paired_reference_rna.h5ad",
  "observed": "evaluator_only_spatial_rna.h5ad",
  "modality": "rna",
  "evidence": "heldout_features",
  "seed": 20261117,
  "replicates": 99,
  "block_features": 32,
  "memory_mib": 512,
  "output": "random_null_report",
  "budget": {
    "memory_gib": 4,
    "disk_gib": 1,
    "threads": 1,
    "timeout_seconds": 3600,
    "max_output_gib": 1
  }
}
```

Run `spatialmapkit inspect-operation CONFIG.json --operation random_null_evaluation` before `run-operation`. Python exposes the same registered operation through `inspect_operation` and `run_operation`; MCP exposes it through `inspect_operation` and `submit_operation`. The operation evaluates the completed method output and does not establish identity accuracy, a second biological source, or generalization beyond the named case.

Campaign evaluations also report common-domain modality summaries when at least two successfully scored cases share the same `dataset_id`, modality, evidence declaration and resolved observed-truth path. Individual modality evaluation requires exact feature-axis agreement; spatial axes must match exactly by default, or may use an explicitly declared observed subset. Common-domain summaries use only scored spatial IDs. The report retains common spatial and feature IDs. Pearson, AP and AUROC summaries use only features where that metric is defined for every case; MSE uses the common complete feature axis. Different truth files or evidence types are never merged. These summaries compare cases only within that declared domain and do not produce a cross-dataset ranking. Stability and location/region metrics remain pending. No metric is a universal composite score.

H5ADs use backed access for ID/shape inspection, then materialize the selected sparse rows once and evaluate dense feature blocks. The memory preflight estimates selected-row sparse storage from H5AD metadata (or the full sparse payload when CSC row slicing may require it), plus block work arrays. This estimate is not a kernel memory quota and does not make the evaluator universally scalable. Both files are closed on failure. Nonfinite input, negative measurements and error overflow fail rather than being replaced.

## Campaign evaluation

`benchmark-evaluate` cases retain `case_id`, `dataset_id`, `run_directory` and can specify `identity_truth`, `modality_truth`, or both. Each modality specification accepts `observed`, `evidence`, optional `memory_mib`, `block_features` and `coverage_policy` (`exact` by default; `observed_subset` must be declared explicitly). All relative evaluator paths resolve against that evaluator manifest. Example:

```json
{
  "schema_version": 1,
  "cases": [{
    "case_id": "rna_to_atac",
    "dataset_id": "YOUR_QUALIFIED_DATASET",
    "run_directory": "campaign/rna_to_atac",
    "modality_truth": {
      "atac": {"observed": "evaluator/observed_atac.h5ad", "evidence": "paired_measured_modality", "memory_mib": 512}
    }
  }]
}
```

RNA uses `selected_reference_rna.h5ad`; ATAC/protein use `transferred_atac.h5ad`/`transferred_protein.h5ad`. The evaluator first requires supervisor-verified run completion. Identity and modality failures are independent: a missing ATAC truth file is recorded in `evaluation_errors` while a valid identity/protein score remains. Failed scores are absent, never filled with zero. The campaign's `scored` count denotes cases with at least one evaluated result, not cases successful in every requested modality; inspect per-modality errors and valid coverage.

## Current evidence

Associated modality/campaign tests exercise independently reordered cells/features, rectangular matrices, undefined constant features/classes, AP/AUROC tie handling, strict axis coverage, rejection of generated-as-measured disclosures and insufficient memory, common-domain summaries across cases, and preservation of valid results alongside a failed modality. The existing GSE126074 copied-cell assay control retained the full 244,544-peak axis and produced expected perfect metrics because query nuclei and observed ATAC were copied from the same source cells; it verifies wiring, not prediction. A separate deterministic 5% cell-held-out run on the same existing source kept test ATAC evaluator-only and scored both cosine and Pearson on all 244,544 peaks. It completed 515 query-to-reference assignments per method; mean ATAC Pearson was 0.002834/0.002877, mean AP 0.016798/0.016790 and AUROC 0.501536/0.501554 for cosine/Pearson. This is weak within-source cell-held-out evidence only: there are no donor/animal labels, spatial units or train-only peak discovery, so it is not independent biological replication, spatial mapping accuracy or a method recommendation. See `docs/SNARE_ASSAY_CONTROL.md` for resource evidence and retained 20% preflight refusal.

## Large sparse and dense inputs

For CSR truth with more than one feature block, the evaluator caches selected rows once as CSC when a conservative cache-plus-block estimate fits the declared `memory_mib`; otherwise it retains bounded feature-block reads. The cache does not change feature or cell selection, metrics or undefined-value handling. Dense H5AD blocks use one HDF5 fancy-indexed axis at a time and restore requested feature order. Focused tests compare cached and uncached scores with reordered axes and verify CSR, CSC and dense reads. A later supervised P22 evaluator v3 used a 16 GiB memory cap, one CPU and a 14,400-second timeout, but still produced no report: the supervisor recorded 731,365,376-byte sampled peak tree RSS and zero output bytes. This measures a failed evaluator run on a 9,215 × 882,075 truth matrix; it supplies no metric result. The P22 inputs were also declared `cell_unique` despite representing mixed 20 μm spatial units and having no defensible capacities. Do not repeat this run for biological acceptance. Any future performance work must have a concrete, admissible evaluation target and a predicted runtime/resource benefit.
