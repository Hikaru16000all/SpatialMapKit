# External method developer guide

SpatialMapKit accepts predictions from an external method through a native score graph. The developer runs the method in its own fixed environment and supplies one score for each supported spatial-cell/reference-cell pair. SpatialMapKit validates the declared axes and support, performs the project's unique assignment, transfers original paired measurements, records resource use, and evaluates predictions in a separate truth-aware step.

## Scope of the contract

This interface supports `cell_unique` and `spot_capacity`. For `cell_unique`, every spatial cell receives one distinct observed reference cell. For `spot_capacity`, each spot receives its declared nonnegative integer capacity and selected reference IDs remain globally unique; zero-capacity spots remain on the spatial axis without receiving a cell. A score graph records candidate support and native scores; it does not claim that a selected cross-sample reference ID is the biological identity of a spatial cell. Methods that predict only spot composition, cell abundance, or soft expression alignment do not satisfy this interface unless the method supplies a defensible score graph. The project decoder is a separately reported adaptation.

The interface never executes arbitrary plugin code. Developers install and run their method in a separate, pinned environment, then pass its output to SpatialMapKit. The toolkit records producer-declared provenance and validates the score graph; producer declarations are not an independent attestation of upstream source or training behavior.

Built-in expression-based routes fail before scoring when a spatial unit that needs assignment or any reference candidate has no observed value on the shared matching-feature axis. The zero-capacity spatial rows in `spot_capacity` are exempt. External score-graph producers must apply their method's own input-coverage rules, preserve the full declared axes, and represent unsupported pairs with absent edges rather than synthetic scores.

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

`examples/method_plugin/tangram_external.py` is a complete external-producer example using the official `tangram-sc==1.0.4` package directly rather than the built-in adapter. In the pinned Tangram environment, create the synthetic paired example with `spatialmapkit example DEMO`, then run:

```bash
python examples/method_plugin/tangram_external.py DEMO/spatial.h5ad DEMO/reference_rna.h5ad DEMO/score_graph
spatialmapkit submit DEMO/mapping_native_score_graph.json --operation mapping --job-directory NEW_JOB_DIRECTORY
spatialmapkit job-status NEW_JOB_DIRECTORY
spatialmapkit evaluate DEMO/run_native_score_graph/mapping.json --identity-truth DEMO/identity_truth.json --output DEMO/external_identity_evaluation.json
```

Evaluate only after the job reports completion. The producer strips annotations, records the exact native training features, uses 20 CPU epochs and seed 17, transposes the native matrix, and exports every positive native probability without top-k truncation. Positive tied rows are retained; the project decoder is separate. It refuses more than 100,000 candidate pairs and inputs with a working-set estimate over 512 MiB. These are input guards, not a hard cap on the whole external process; use the developer's own resource supervisor for production runs. The environment lock is `environments/tangram-linux-py312.lock`.

The complete example was run on gs150: the native producer wrote 72 supported edges for six query and twelve reference cells, with no truth input; the project then produced six unique assignments and evaluated identity in a separate step. The toy evaluation was 0/6, which is retained as a real result of this short synthetic run, not a biological accuracy claim or method ranking. The producer used one CPU, 7.40 s wall and 483,220 KiB maximum RSS reported by `/usr/bin/time` for that process; the separately supervised mapping used one CPU, 1.39 s wall and 127,332,352-byte sampled peak tree RSS. Artifacts are under `/data/linzishu/spatialmapkit/data/tangram_ties_v2_example/`; the mapping job is `source-tangram-ties-v2/jobs/external_tangram_score_graph_example`. The code checkout was at `c51ce33` with this new producer untracked during the run; its committed version is the source of the example, while the preceding local/remote training artifacts retain their original identities.

The same documented producer, detached mapping, status check and separate evaluator flow completed in a fresh isolated WSL2 environment on 2026-11-14 using the current project source. The producer created a 6-query by 12-reference score graph. The truth-free mapping returned six distinct reference IDs; its supervisor recorded 18.18 seconds wall time and 285,515,776 bytes sampled peak process-tree RSS. A same-input Pearson comparator run used 19.37 seconds and 285,085,696 bytes. The separate supervised comparison evaluator scored both on the same six-cell domain: external Tangram plus the project score-graph route and unique decoder scored 0/6; Pearson scored 6/6. The comparison report identifies `external_tangram` and `tangram-sc==1.0.4` as the upstream method, and lists `native_score_graph`, the declared transpose/support adaptation and the exact unique decoder separately. The environment was installed from `environments/tangram-linux-py312.lock`, passed `uv pip check` for 54 packages, and used CPU-only PyTorch 2.5.1. Inputs, score graph, jobs, mapping and the current evaluation report are retained under `outputs/user_developer_acceptance_tangram_wsl_20261114/`. This accepts the clean-environment developer workflow and comparison-report mechanics while preserving the negative toy result; neither toy score qualifies Tangram biologically or supports a recommendation.

The experimental Tangram adapter on the Xenium Sample 2 / Chromium Flex 1 mm region demonstrates that an external native method can be run in a pinned optional environment and decoded into distinct reference assignments. Its recorded 20-epoch run used the full 7,860-cell spatial region and 30,365-cell reference, retained 238,668,900 supported native-score edges, and used one CPU with a sampled peak process-tree RSS of about 8.08 GB. The 20-epoch configuration does not establish convergence. The cross-sample pair has no independent identity truth, so this case proves bounded integration and resource measurement only. It is not an accuracy result, recommendation, or evidence of donor equivalence. See `docs/TANGRAM_ADAPTATION.md` for the adapter and run provenance.

### Re-exporting a completed native Tangram result

For a real saved Tangram run, `examples/method_plugin/tangram_saved_run_to_score_graph.py` converts its `native_scores.npz` into the developer score-graph contract without retraining. It requires the completed-run record, exact saved spatial/reference ID axes, unique IDs, assignment-to-axis consistency, native probability support, Tangram version and training-feature list; it retains all positive probabilities, including ties, and writes a truth-free `native_score_graph` mapping config. Recent runs store `native_support` explicitly; earlier runs are accepted only when their decoder support is a subset of the positive native probability domain, from which native support is derived exactly as `scores > 0`. The generated graph deliberately uses the common project decoder, so tied-row handling may differ from a built-in Tangram run configured to reject flat rows. Compare and report the two routes separately; this bridge proves score interchange and mapping mechanics, not biological method accuracy or a recommendation.

```bash
python examples/method_plugin/tangram_saved_run_to_score_graph.py \\
  TANGRAM_RUN_DIRECTORY NEW_SCORE_GRAPH NEW_MAPPING_CONFIG NEW_MAPPING_OUTPUT
spatialmapkit inspect NEW_MAPPING_CONFIG
spatialmapkit submit NEW_MAPPING_CONFIG --operation mapping --job-directory NEW_JOB_DIRECTORY
spatialmapkit job-status NEW_JOB_DIRECTORY
```

Run the separate evaluator only after the mapping supervisor reports completion. Preserve the source run, score graph, generated config, mapping, evaluator manifest/report and both resource records together. The M068 animal-12 saved native score artifact completed the bridge: all 5,787 assignments and scores match the retained Tangram output. The historical v2 label report is auxiliary only because its source `ade769ba` predates the standalone split validator. A strict reevaluation using clean source `f73892f` and the H5AD-recorded frozen split path completed 1/1 cases, covering all 5,787 query cells with ARI 0.137574 and 100% reference-label coverage. Annotation independence remains unknown, so this is auxiliary categorical agreement, not identity accuracy, cross-method evidence or a recommendation. The committed reproducible configurations are `examples/benchmark/m068_animal12_tangram_scoregraph_split_bound_label_evaluator_v4.json` and `examples/benchmark/m068_animal12_tangram_scoregraph_split_bound_label_evaluation_operation_v4.json`. See `IMPLEMENTATION_STATUS.md` for current evidence and boundaries.

### Optional CytoSPACE spot-capacity producer

`examples/method_plugin/run_cytospace_score_graph.py` provides an experimental adapter for the official CytoSPACE 1.1.0 source at commit `6dfc9bd37d8c52697d86d4affd144a427619c81a`. CytoSPACE is licensed for non-commercial use ([upstream license](https://github.com/digitalcytometry/cytospace/blob/v1.1.0/LICENSE)); use a separate environment only where that license permits, and do not bundle the upstream package in the SpatialMapKit core. `environments/cytospace-v1.1.0.yml` records the upstream Python/R dependencies and release source. The required Seurat 3.2.3 runtime is checked before large input export. The first real-slice integration attempt stopped because the earlier Python-only environment had no Rscript; this corrected runtime still needs installation and a successful full run before the adapter can be called a qualified or supported recommendation route.

The adapter accepts spatial and reference H5ADs and a registered capacity CSV with dataset/slice/split selectors. Select the embedded estimator with `--estimate-cell-type-fractions`; it first writes training-only spatial RNA, reference RNA and exact-ID-joined reference labels, then invokes the R script bundled in the verified CytoSPACE distribution and retains its `Seurat_weights.txt` output. Evaluation-only features and truth are not opened. When the reference has more than 10,000 cells, the estimator defaults to a balanced per-type sample of approximately 10,000 cells; per-type counts are rounded by the upstream script, so the total can differ slightly from 10,000. This downsampling affects fraction estimation only. The main producer receives the complete prepared reference input, then CytoSPACE's native capacity-proportional sampler reduces its candidate axis to the sum of spot capacities before calculating costs. Therefore, this adapter does not satisfy the project's complete-reference support requirement. The estimator timeout defaults to 14,400 seconds and can be changed with `--fraction-estimator-timeout-seconds`. This timeout bounds only the R subprocess. The producer's `producer_result.json` reports elapsed time and static estimates, not sampled process-tree RSS; use a process-tree supervisor for the complete producer and retain its log/resource record. An alternative `--cell-type-fractions` path accepts a previously generated official two-row file and requires `--fraction-estimator-downsampling` to declare whether balanced-10,000 downsampling was enabled. The adapter validates the official `Index`/`Fraction` rows and complete annotation axis, reproduces the official integer apportionment, and allows repeated draws only for types whose requested count exceeds the number of available source cells; a type with no source cells still fails. CytoSPACE `sampling_method="duplicates"` gives every draw a unique assignment-instance ID while preserving its original reference ID. The graph manifest records per-type requested/available counts, distinct sampled sources, and reuse counts. The adapter requires the exact official source ZIP installation recorded in the Python distribution's `direct_url.json`, uses the unchunked bulk path, limits numerical thread pools to one, and captures the native capacity-expanded costs. It verifies the repeated rows and retains the full cost matrix in `cytospace_native_costs.npz`. Its score graph negates those costs because SpatialMapKit maximizes scores, retains the sampled instance axis on the complete input reference axis, and applies the existing project capacity decoder separately.

```bash
python examples/method_plugin/run_cytospace_score_graph.py \
  --spatial TRAIN_SPATIAL.h5ad \
  --reference TRAIN_REFERENCE.h5ad \
  --capacities SOURCE_BACKED_CAPACITY.csv \
  --capacity-dataset-id DATASET_ID \
  --capacity-slice-id SLICE_ID \
  --capacity-split-id SPLIT_ID \
  --estimate-cell-type-fractions \
  --fraction-estimator-timeout-seconds 14400 \
  --output-root NEW_CYTOSPACE_DIRECTORY \
  --memory-gib DECLARED_MEMORY_GIB --disk-gib DECLARED_DISK_GIB
spatialmapkit inspect NEW_CYTOSPACE_DIRECTORY/mapping_config.json
spatialmapkit submit NEW_CYTOSPACE_DIRECTORY/mapping_config.json \
  --operation mapping --job-directory NEW_MAPPING_JOB
spatialmapkit job-status NEW_MAPPING_JOB
```

The producer validates CytoSPACE's hard assignment against the exact unique sampled reference pool and all registered spot capacities before it writes the graph. The generated `mapping_config.json` carries the original capacity selectors into the separate SpatialMapKit decoding run. Run evaluator-only analysis only after the mapping job has a successful supervisor outcome. The focused unit tests cover adapter and score-graph contracts; they do not replace installation from the pinned source, a focused integration comparison against the upstream solver input, a measured resource run, or biological qualification.

### Experimental CelLink spot-capacity producer

`examples/method_plugin/celink_external.py` adapts CelLink 0.1.5 for the frozen DBiT-Plus RNA `spot_capacity` candidate in `examples/benchmark/dbitplus_spot_rna_holdout_celink_v1.json`. Candidate review order comes from the incomplete external `main15_cap4` benchmark: CelLink ranked first of four on CAROTID P1 (ARI 0.264447) and second on P3 (0.301643). That evidence prioritizes a task-fit trial; it does not qualify CelLink or establish expected DBiT-Plus performance. The method uses a separately locked GPL-3.0 environment because the bundled upstream license conflicts with its MIT package classifier. Do not bundle the upstream package.

Run the producer only after confirming that its frozen split paths are present, the new output path does not exist, no shared heavy job is running, and a fresh remote resource check supports the declared cap. The producer preflight enforces its static working-set estimate, disk reserve and a minimum 50% free-memory reserve; its outer process samples the complete process tree and stops on memory, disk, output-size or wall-time limits. The current adapter exports every positive native UOT transport edge and refuses to truncate support. It strips annotations, normalizes only the frozen mapping features with CP10K/log1p, and uses the upstream `corr` route. The RNA-to-RNA application and the project's exact capacity decoder both change the scope or semantics of the upstream method, so label the result **CelLink 0.1.5, 经改编**. This candidate config reserves 48 GiB and one CPU for each producer and mapping operation; the current complete-support preflight is a static bound, not a measured peak-memory result.

```bash
CELINK_PY=/data/linzishu/spatialmapkit/runtime/celink-miniforge-24.3.0-0/envs/celink-py312/bin/python
CELINK_LIB=/data/linzishu/spatialmapkit/runtime/celink-miniforge-24.3.0-0/envs/celink-py312/lib
export LD_LIBRARY_PATH="$CELINK_LIB"
export LD_PRELOAD="$CELINK_LIB/libstdc++.so.6"
export PYTHONNOUSERSITE=1
uv pip check --python "$CELINK_PY"
cd /data/linzishu/spatialmapkit/worktrees/spatialmapkit-11630f7
mkdir -p /data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celink_v1
# Submit only after the current no-shared-heavy-job and live resource gates pass.
tmux new-session -d -s celink_dbitplus_v1 "export LD_LIBRARY_PATH='$CELINK_LIB'; export LD_PRELOAD='$CELINK_LIB/libstdc++.so.6'; export PYTHONNOUSERSITE=1; '$CELINK_PY' examples/method_plugin/celink_external.py \
  --spatial /data/linzishu/spatialmapkit/outputs/dbitplus_rna_feature_holdout_v3/mapping_inputs/spatial_training.h5ad \
  --reference /data/linzishu/spatialmapkit/outputs/dbitplus_rna_feature_holdout_v3/mapping_inputs/reference_training.h5ad \
  --output /data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celink_v1/producer \
  --memory-gib 48 --disk-gib 20 --timeout-seconds 86400 --max-output-gib 15 > /data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celink_v1/producer-supervisor.log 2>&1"
tmux has-session -t celink_dbitplus_v1
# After the tmux session ends:
cat /data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celink_v1/producer.supervisor.json
MAPPING_CONFIG=/data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celink_v1/runtime_configs/mapping_gs150_worktree_63aac28.json
spatialmapkit inspect "$MAPPING_CONFIG"
spatialmapkit submit "$MAPPING_CONFIG" --operation mapping \
  --job-directory /data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celink_v1/mapping_job
spatialmapkit job-status /data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celink_v1/mapping_job
```

The producer and mapping must run sequentially under the remote supervisor with logs and resource records retained. After a successful mapping, run the already frozen held-out evaluator and nulls separately. The split withholds 1,942 spatial RNA features from producer inputs and uses 9,814 registered CellScape capacity slots. Do not qualify the route unless the selected original RNA values pass transfer audit and held-out performance beats both frozen assignment nulls and same-axis Pearson/Cosine baselines. A completed mapping alone is engineering evidence; a negative evaluation remains a valid outcome.

## Admission checklist

Before listing an external method as a recommendation, verify that its task direction and output match the declared `cell_unique` or `spot_capacity` contract, its source and full runtime are fixed, its license permits the intended internal use, its native scores/support and project adaptations are disclosed, and its resource needs are measured on qualified data. Then evaluate it on a fixed task with appropriate independent evidence. Until all of these conditions pass, list the method as experimental or ineligible and state the reason.
