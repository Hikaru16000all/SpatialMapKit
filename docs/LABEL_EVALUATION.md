# Auxiliary categorical label evaluation

The benchmark evaluator can compare evaluator-only anatomical-region or cell-type labels after either a `cell_unique` or `spot_capacity` mapping. Cell mappings report adjusted Rand index (ARI) between query labels and mapped reference labels. Spot mappings report per-spot Jensen-Shannon divergence (JSD) between observed label proportions and the composition of assigned reference cells; lower JSD means closer composition. These evaluate categorical label agreement, not cell identity correctness. A wrong reference cell can share the correct region/type label, and estimated or incomplete spatial labels can distort composition.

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

To preserve the source and independence of labels in each metric, add the optional field `"label_provenance": {"independence": "reference_dependent", "description": "labels transferred using the mapping reference"}`. `independence` accepts `independent`, `reference_dependent` or `unknown`; the description must be nonempty. The evaluator reports the declaration for both individual and common-domain results but does not verify it. Existing files without the field remain valid and report independence as `unknown`. Evaluator-only access alone does not establish independence from a mapping reference.

For spot-capacity mappings, use `spatial_label_proportions` instead of `spatial_labels`. Each annotated spot maps to categorical proportions summing to one. Independent biological accuracy claims require independent, evaluator-only labels; reference-dependent labels may only support explicitly qualified agreement. Do not substitute the mapping capacity source itself (including an estimated cell count) as label-composition truth. The evaluator reports mean JSD over annotated mapped spots, the number of scored spots and reference-label coverage.

```json
{
  "label_kind": "cell_type",
  "spatial_label_proportions": {
    "spot-001": {"B-cell": 0.25, "T-cell": 0.75},
    "spot-002": {"B-cell": 1.0}
  },
  "reference_labels": {
    "reference-cell-017": "B-cell",
    "reference-cell-028": "T-cell"
  }
}
```

An evaluator case may point to a completed `run_directory` (with supervisor evidence) or directly to an existing `mapping_file`. The latter supports reusing previously generated mappings; it does not establish the run's resource-supervisor completion state. Direct mapping-file cases support identity and label evaluation; measured modality evaluation still requires `run_directory` outputs. Mapping JSON has a declared memory estimate controlled by optional `mapping_memory_mib` (default 512 MiB).

When multiple methods share a `dataset_id`, mapping task and `label_kind`, the campaign report computes common-domain comparisons only over query units whose spatial truth agrees across evaluator files and whose assigned references have consistent labels. For cell mappings it reports ARI on the shared cells; for spot mappings it reports JSD on the shared annotated spots. Failed or unscored cases are excluded. No universal method ranking is generated.
