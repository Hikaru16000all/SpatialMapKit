# Separate paired-modality and held-out-feature evaluation

`evaluate-modality` reads predictions and observed evaluator data in a separate command. Mapping configurations, workers and MCP methods never receive the observed truth path. The evaluator uses `obs['spatial_id']` for selected-reference outputs (otherwise observation IDs), and observed `obs_names`; both feature axes use stable `var_names`. Cell-task evaluation requires identical complete cell/feature ID sets and explicitly reorders observed rows/columns. Missing, duplicated or extra identities fail without implicit intersections. Spot-capacity outputs retain one transferred reference row per assigned cell; when their transfer metadata declares `spot_capacity`, the evaluator sums those original measured rows by spot and compares against observed spot profiles. A spot with declared zero capacity has no transferred rows and receives an all-zero aggregated prediction, while the declared complete spatial axis still has to match observation IDs exactly. This is a generated aggregate, so it requires `generated_auxiliary` evidence and is never interpreted as direct cell identity truth.

```text
spatialmapkit evaluate-modality --predicted RUN/transferred_atac.h5ad --observed EVALUATOR/observed_atac.h5ad --evidence paired_measured_modality --memory-mib 512 --block-features 64 --output NEW_REPORT.json
```

For an existing 10x Chromium RNA + Antibody Capture HDF5, `prepare-paired-assay-holdout SOURCE.h5 OUTPUT_DIR --test-fraction 0.1 --seed 20261113` creates disjoint train/query cells. Only train RNA/protein and query RNA are method inputs; held-out protein is evaluator-only. It also writes cosine/Pearson mapping configs plus separate campaign-run and campaign-evaluate manifests. Identity accuracy is not evaluated: a query's source barcode has deliberately been removed from the reference candidate pool and cannot be a valid reference-identity target. This is a reproducible within-assay transfer holdout, not spatial or donor-level generalization.

Applied to the already available 10x PBMC TotalSeq-B matrix on gs150, the seeded split contained 7,078 train and 787 anonymous query cells, 33,538 RNA features and 17 antibody features. Both truth-free methods completed on one CPU (cosine 18.64 s, Pearson 18.46 s; sampled peak tree RSS about 0.67 GiB). Evaluator-only protein recovery was scored over the full 787 × 17 matrix: mean feature Pearson 0.50916/0.50897 and raw-count MSE 1,200,435.72/1,200,577.50 for cosine/Pearson. AP was defined on only 4/17 features (mean 0.98970/0.98969); mean AUROC was 0.53940/0.53939. These near-tied descriptive metrics are not a recommendation, donor/spatial generalization, or identity accuracy. Exact transferred protein values separately passed `audit-mapping-transfer`. The retained report is `/data/linzishu/spatialmapkit/outputs/pbmc_protein_holdout_evaluation_v4/evaluation.json` on gs150. An earlier exploratory report scored query barcodes against the absent source rows and is invalid as an identity target; it is excluded from method-performance claims.

Evidence is explicitly `paired_measured_modality`, `heldout_features` or `generated_auxiliary`. Paired-measured mode requires the prediction's original-value transfer disclosure and rejects declared generated values. This is a provenance check, not independent verification against reference measurements. A held-out declaration does not itself prove training-feature exclusion. These source/split guarantees still require a qualified dataset/task protocol. Generated recovery never becomes measured transfer or reference-identity accuracy.

Reports retain feature IDs, spatial IDs, per-feature Pearson/Spearman/MSE, overall MSE and valid/undefined counts. They also report per-feature detection average precision and AUROC, defining an observed positive as `value > 0` and using the predicted nonnegative measured value as the ranking score. AP is accumulated at tied-score thresholds; AUROC uses average ranks for ties. Features whose observed values contain only positives or only negatives have undefined detection metrics and remain JSON null. These are per-feature detection auxiliaries (useful for sparse ATAC), not identity accuracy. Constant correlations remain JSON null and are excluded only from the explicitly reported valid-feature mean. Counts are not normalized, binarized, clipped or rescaled; depth affects raw MSE. Identity-truth benchmark campaigns report a separate common-query comparison for successfully scored cases sharing a dataset ID, excluding missing or conflicting annotations.

Campaign evaluations also report common-domain modality summaries when at least two successfully scored cases share the same `dataset_id`, modality, evidence declaration and resolved observed-truth path. Individual modality evaluation requires exact complete spatial/feature ID-set agreement between prediction and observation, so successfully scored cases in one group share the same spatial domain. The report retains common spatial and feature IDs. Pearson, AP and AUROC summaries use only features where that metric is defined for every case; MSE uses the common complete feature axis. Different truth files or evidence types are never merged. These summaries compare cases only within that declared domain and do not produce a cross-dataset ranking. Stability and location/region metrics remain pending. No metric is a universal composite score.

H5ADs use backed access and dense feature blocks. The conservative memory estimate additionally accounts for a complete row span in backed sparse slicing, so a very wide ATAC matrix can require an explicitly larger budget even with small blocks. This estimate is not a kernel memory quota and does not make the evaluator universally scalable. Both files are closed on failure. Nonfinite input, negative measurements and error overflow fail rather than being replaced.

## Campaign evaluation

`benchmark-evaluate` cases retain `case_id`, `dataset_id`, `run_directory` and can specify `identity_truth`, `modality_truth`, or both. Each modality specification accepts `observed`, `evidence`, optional `memory_mib` and `block_features`. All relative evaluator paths resolve against that evaluator manifest. Example:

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
