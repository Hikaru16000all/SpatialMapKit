# External method developer guide

SpatialMapKit accepts predictions from an external method through a native score graph. The developer runs the method in its own fixed environment and supplies one score for each supported spatial-cell/reference-cell pair. SpatialMapKit validates the declared axes and support, performs the project's unique assignment, transfers original paired measurements, records resource use, and evaluates predictions in a separate truth-aware step.

## Scope of the contract

This interface supports `cell_unique` and `spot_capacity`. For `cell_unique`, every spatial cell receives one distinct observed reference cell. For `spot_capacity`, each spot receives its declared nonnegative integer capacity and selected reference IDs remain globally unique; zero-capacity spots remain on the spatial axis without receiving a cell. A score graph records candidate support and native scores; it does not claim that a selected cross-sample reference ID is the biological identity of a spatial cell. Methods that predict only spot composition, cell abundance, or soft expression alignment do not satisfy this interface unless the method supplies a defensible score graph. The project decoder is a separately reported adaptation.

The interface never executes arbitrary plugin code. Developers install and run their method in a separate, pinned environment, then pass its output to SpatialMapKit. The toolkit records producer-declared provenance and validates the score graph; producer declarations are not an independent attestation of upstream source or training behavior.

## Build and use a score graph

Start with the bundled H5AD producer to understand the input axes, score graph format, resource bound, and provenance fields:

```bash
python examples/method_plugin/native_score_graph.py \
  --h5ad SPATIAL.h5ad REFERENCE.h5ad SCORE_GRAPH_DIRECTORY
```

The example computes complete-support cosine scores over exactly shared feature IDs. It is a mechanics example, not a method recommendation. A real producer replaces only the scoring step with the external method's native output. It must preserve the complete frozen spatial and reference ID axes, retain the method's native scores and candidate support, and disclose any feature filter, candidate restriction, normalization, decoding, or other adaptation. For spot-capacity mappings, pass the reviewed capacity file or explicit capacities in the mapping configuration; the exact sparse decoder expands each declared slot over the method's supported edges and reports the expanded edge count and capacity source.

The producer should write the score graph with `spatialmapkit.score_io.write_score_graph` and record:

- upstream method identifier and immutable source release or commit;
- Python and dependency versions, method parameters, and model asset identifiers;
- native score meaning and the exact support represented by emitted edges;
- every project-side transformation between native output and the score graph.

Do not emit zero-probability pairs as supported edges. Do not silently truncate the candidate pool or replace the native method's score with a postprocessed value. If the native method produces only hard assignments, validate those assignments against the unique contract and report them as hard outputs; do not invent a score graph.

## Run and evaluate separately

Reference `examples/method_plugin/native_score_graph.py` and the test `test_external_method_example_runs_in_campaign_and_is_evaluated_separately` for the minimal complete example. The example creates a truth-free mapping campaign first. Only after the mapping completes does the separate evaluator read identity truth and write a report. A failed or infeasible mapping remains an explicit failed case.

For an external real method, preserve the producer command, frozen inputs, method environment lock, generated score-graph configuration, mapping report, evaluator manifest, separate evaluation report, and resource record together. Use a fixed split at the dataset/sample level and keep evaluator truth outside the producer's accessible paths. Compare methods only on the same task, feature and unit definition, frozen split, and common scored IDs. Report undefined metrics and resource costs. Region/cell-type agreement is auxiliary evidence and is not direct identity accuracy.

## Existing real-data engineering example

The experimental Tangram adapter on the Xenium Sample 2 / Chromium Flex 1 mm region demonstrates that an external native method can be run in a pinned optional environment and decoded into distinct reference assignments. Its recorded 20-epoch run used the full 7,860-cell spatial region and 30,365-cell reference, retained 238,668,900 supported native-score edges, and used one CPU with a sampled peak process-tree RSS of about 8.08 GB. The 20-epoch configuration does not establish convergence. The cross-sample pair has no independent identity truth, so this case proves bounded integration and resource measurement only. It is not an accuracy result, recommendation, or evidence of donor equivalence. See `docs/TANGRAM_ADAPTATION.md` for the adapter and run provenance.

## Admission checklist

Before listing an external method as a recommendation, verify that its task direction and output match `cell_unique`, its source and full runtime are fixed, its license permits the intended internal use, its native scores/support and project adaptations are disclosed, and its resource needs are measured on qualified data. Then evaluate it on a fixed task with appropriate independent evidence. Until all of these conditions pass, list the method as experimental or ineligible and state the reason.
