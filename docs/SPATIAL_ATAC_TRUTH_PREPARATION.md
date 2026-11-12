# Evaluator-only spatial ATAC truth preparation

`spatial_atac_truth_prepare` builds a measured sparse H5AD from a Cell Ranger fragments table, a spatial query's stable observation IDs and a fixed reference-derived tile registry. `barcode_suffix` must explicitly declare any suffix to remove from fragment barcodes; an empty string requires exact ID matching. The configured transformation and counts of exact versus normalized query-fragment rows are recorded in the output. Every tile keeps registry order and uses the declared tile width; each valid fragment contributes its fifth-column count to every registered tile overlapped by its half-open `[start, end)` interval. Noncanonical contigs and fragments outside the frozen registry are counted in the report. Malformed fragment rows fail the operation.

The output is marked `role=evaluator_only_truth`, records its adapter/code version and count semantics, and must never be used as a mapping input. Only query IDs observed in the fragment file are written; spatial RNA units without ATAC evidence are omitted, never filled with zero. Evaluator manifests must explicitly choose `coverage_policy: "observed_subset"` when scoring that matrix against a larger mapping. Feature axes remain exact and complete.

The bounded operation requires an existing output parent, estimates memory from fragment size and registry width, enforces RAM/disk/time/output budgets, and runs as a detached supervised job through CLI or MCP. The path is declared as evaluator truth and stays inside the configured data root. It does not run mapping or compute metrics.

For the existing GSE205055 P21 primary candidate, use `examples/evaluation/gse205055_p21_spatial_atac_truth_prepare_v2.json`. The `-1` suffix was verified against the existing fragment and query IDs; this is an explicit 10x barcode normalization rule. The first v1 attempt used exact matching and is retained as a failed, unscored attempt. Inspect and submit v2 with:

```text
spatialmapkit inspect-spatial-atac-truth CONFIG.json
spatialmapkit submit CONFIG.json --operation spatial_atac_truth_prepare --job-directory JOB_DIRECTORY
spatialmapkit job-status JOB_DIRECTORY
```

The fixed 500 bp MouseDevVIS registry is reference-derived. This input supports a section-only, inferred stage/region transfer analysis; it does not establish animal-level generalization, identity accuracy or a method recommendation.
