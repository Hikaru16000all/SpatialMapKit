# Auxiliary categorical label evaluation

The benchmark evaluator can compare evaluator-only anatomical-region or cell-type labels after a `cell_unique` mapping. It joins the mapped spatial ID to its observed reference ID, treats that reference label as the prediction, and reports adjusted Rand index (ARI). This evaluates categorical label agreement, not cell identity correctness. A wrong reference cell can share the correct region/type label, and a correct identity match can still inherit missing or coarse labels.

Keep all labels out of method configs and run manifests. Put them in a separate JSON file referenced only by an evaluator manifest:

```json
{
  "label_kind": "anatomical_region",
  "spatial_labels": {
    "spatial-cell-001": "region-A",
    "spatial-cell-002": "region-B"
  },
  "reference_labels": {
    "reference-cell-017": "region-A",
    "reference-cell-028": "region-B"
  }
}
```

Add `"label_truth": "labels.json"` to the evaluator case. `label_truth_memory_mib` optionally sets its declared memory estimate and defaults to 512 MiB. The truth file may annotate a subset of query IDs; unknown spatial IDs fail, selected references without labels are excluded and coverage is reported. ARI is undefined when fewer than two mapped labeled cells or fewer than two categories are available on either side.

When multiple methods share a `dataset_id` and `label_kind`, the campaign report also computes common-domain ARI only for query IDs with consistent spatial labels and reference labels across all evaluator files. Failed or unscored cases are excluded. No universal method ranking is generated. This operation does not currently evaluate spot-capacity label proportions.
