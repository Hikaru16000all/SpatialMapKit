# Celloc `spot_capacity` adapter record

## Status

This is a candidate integration record, not evidence that Celloc passed scientific qualification. The first supervised DBiT-Plus producer attempt ended after 4,943.49 seconds with worker exit code 1 and no output graph. The failure is a repairable adapter-input omission: the pinned source requires `reference.obsm["X_pca"]` to construct the reference-cell graph, while the adapter intentionally rebuilt the reference AnnData without that representation. The source's preexisting PCA in the broader paired-RNA object cannot be reused because its `use_highly_variable=True` provenance does not retain a feature mask proving that held-out genes were excluded. One targeted retry calculates 100 PCs from the normalized 7,768 frozen matching features on the 73,260 training references, then reruns the same frozen method, cells, capacities and evaluation split. The first failure record remains preserved. Label any resulting output **adapted Celloc**.

**Live retry state (2026-11-20 07:11 UTC):** The retry's supervised full-path preflight passed and its sole producer was launched under `nohup` at about 05:54 UTC. Launcher PID 40216, supervisor PID 40217 and worker PID 40491 were alive at 07:11:54 UTC; the worker had run 1:17:52, accumulated about 3:06 CPU time, used 62,439,460 KiB RSS, reported zero process swap and had 94 threads. CPU use remained about 239%. RSS had fallen from 171,757,768 KiB at 07:07:02 UTC; this is a live observation, not evidence of producer completion. The host had 418 GiB available memory and 3.7 TiB free on `/data`; the retry log and output directory still contained no result. Do not rerun preflight or launch another producer while these processes remain active. This snapshot is operational only; producer completion and scientific qualification are still unproven.

**Live retry resource correction (2026-11-20 08:51 UTC):** The earlier `pidstat -p` samples reported only the Python leader thread; interpreting those samples as total process CPU use was incorrect. A `pidstat -t` sample of all 94 threads found 24 CPU-active threads whose reported CPU percentages summed to about 1,776%, or 17.8 logical CPUs. The worker had affinity to CPUs 0–23 on a 72-CPU host, RSS about 55.4 GiB and zero swap. This shows substantial parallel work within the frozen 24-CPU allocation, though the sample does not prove full saturation. The launcher, supervisor and worker remained alive; retry log, score graph and producer report were still absent. Do not change the active worker affinity or restart it because doing so would alter the supervised resource condition. If the producer terminates successfully, use its generated mapping config and continue with the post-run chain below. No scientific qualification is established by this snapshot.

**Producer training progress (2026-11-20 09:08 UTC):** The launcher PID 40216, supervisor PID 40217 and worker PID 40491 remained alive. The worker log `/data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celloc_pca_retry1.worker.log` records a graph with 791,686 edges for 73,260 cells, then shows epoch 362/500 at 1:57:07 elapsed training time with a tqdm estimate of about 40 minutes remaining. The log was 21,990 bytes at the check. The separate supervisor log remained 0 bytes, and the output directory still had no score graph or producer report. Earlier checks of the supervisor log alone were insufficient to infer that the worker had made no progress. The process remains under the original 24-CPU/384-GiB/48-hour supervision; keep it unchanged and wait for the terminal report before starting mapping. Epoch progress is execution evidence only, not scientific qualification.

**Producer training progress (2026-11-20 09:12 UTC):** The same launcher, supervisor and worker remained alive. The worker log advanced to epoch 377/500; the latest epoch took about 17.6 seconds, with a tqdm estimate of about 36 minutes remaining. The log was 23,010 bytes, the supervisor log remained empty, and the output directory still had no score graph or producer report. This retry is actively using its 24-CPU allocation: the 08:51 UTC thread-level snapshot found 24 CPU-active threads totaling about 17.8 logical CPUs. An earlier approximately one-core observation came from a previous Celloc run phase and does not describe this retry. Keep the current 24-CPU/384-GiB/48-hour limits and do not start competing compute; epoch progress remains execution evidence only, not scientific qualification.

**Post-embedding producer state (2026-11-20 10:03 UTC):** The worker log reached 500/500 on both Celloc graph-embedding progress bars, but launcher PID 40216, supervisor PID 40217 and worker PID 40491 remained alive. At 10:03:51 UTC the worker RSS was 78,776,976 KiB and its cumulative process CPU time was still increasing; its `/proc` I/O counters were nearly unchanged from the prior minute. No score graph, `mapping_config.json`, producer report or terminal supervisor record existed. The pinned `paired_align` source performs distance calculations and the constrained transport optimizer after the two `embedding_feature` training loops; the log does not expose which exact operation is active now. Do not treat the completed progress bars as producer completion. Preserve the active attempt and wait for output files and supervised terminal status.

**Constrained optimizer state (2026-11-20 10:16 UTC):** The worker remained alive at 10:16:39 UTC under the same supervisor. Its log now includes optimizer loss components (`expression_term` 6.548, `space_term` approximately 0, `density_term` 3.187); cumulative process CPU time continued to increase, and RSS was 110,370,972 KiB. The log and output directory still had no score graph, mapping config or producer report. The source-level transition from graph embeddings to `paired_align`'s constrained optimizer is now supported by its loss output. Preserve the original resource limits and wait for producer export and a terminal supervisor record.

**Constrained optimizer progress (2026-11-20 10:25 UTC):** At 10:25:12 UTC the same worker remained alive with RSS 110,371,860 KiB and zero process swap. Its log contained a second identical loss-component checkpoint (`expression_term` 6.548, `space_term` approximately 0, `density_term` 3.187). The pinned optimizer prints these checkpoints every ten iterations, so this confirms progress beyond its initial optimizer iteration; it does not establish optimizer completion. No score graph, mapping config, producer report or supervisor terminal record existed. Keep the attempt unchanged.

**Constrained optimizer progress (2026-11-20 10:33 UTC):** The worker remained alive at 10:33:22 UTC, with RSS 110,371,876 KiB and zero process swap. A third loss-component checkpoint appeared with the same values. This confirms another ten-iteration interval completed in the pinned optimizer; the score graph and producer report are still absent. Preserve the current attempt and limits.

**Constrained optimizer progress (2026-11-20 10:42 UTC):** At 10:42:55 UTC the worker remained alive with RSS 110,371,260 KiB and zero process swap. A fourth loss checkpoint appeared (`expression_term` 6.548, `space_term` approximately 0, `density_term` 3.187), confirming another ten optimizer iterations. The interval from the prior checkpoint was about nine minutes; if that pace holds, the remaining optimizer epochs may require roughly seven hours. This is a provisional runtime estimate, not a completion guarantee. No score graph, mapping config or producer report existed.

**Constrained optimizer progress (2026-11-20 10:50 UTC):** At 10:50:08 UTC worker PID 40491 remained alive with RSS 110,374,520 KiB and zero process swap. A fifth loss checkpoint appeared, confirming another ten optimizer iterations. This interval was about seven minutes. At the recent rate, roughly 5.5–6 hours of optimizer work may remain, subject to substantial runtime uncertainty. No score graph, mapping config or producer report existed.

**Constrained optimizer progress (2026-11-20 10:59 UTC):** At 10:59:23 UTC the worker remained alive with RSS 110,374,520 KiB and zero process swap. A sixth matching loss checkpoint confirmed another ten iterations, about nine minutes after the prior checkpoint. No score graph, mapping config or producer report existed; continue the same supervised run.

**Constrained optimizer progress (2026-11-20 11:08 UTC):** At 11:08:21 UTC worker PID 40491 remained alive with RSS 110,371,364 KiB and zero process swap. A seventh matching loss checkpoint confirmed another ten iterations, about nine minutes after the prior one. No producer graph, mapping config or report existed; retain the active attempt.

**Constrained optimizer progress (2026-11-20 11:16 UTC):** At 11:16:24 UTC worker PID 40491 remained alive with RSS 108,654,324 KiB and zero process swap. An eighth matching loss checkpoint confirmed another ten iterations, about eight minutes after the prior one. No score graph, mapping config or producer report existed.

**Constrained optimizer progress (2026-11-20 11:26 UTC):** At 11:26:40 UTC worker PID 40491 remained alive with RSS 110,365,572 KiB and zero process swap. A ninth matching loss checkpoint confirmed another ten iterations, roughly ten minutes after the previous one. No producer graph, mapping config or report existed.

**Constrained optimizer progress (2026-11-20 11:46 UTC):** At 11:46:46 UTC launcher PID 40216, supervisor PID 40217 and worker PID 40491 were still alive; the worker had run 5:52:44 and used 110,366,680 KiB RSS across 94 threads, with `VmSwap=0`. Its cumulative average CPU use was about 14.0 logical CPUs against the 24-CPU allocation. Host `MemAvailable` was 388,779,920 KiB and host swap remained fully allocated. The eleventh periodic loss checkpoint repeated (`expression_term` 6.548, `space_term` approximately 0, `density_term` 3.187). The supervisor log was empty and the output directory contained no files. The worker remains inside its 24-CPU/384-GiB/48-hour envelope; no producer output or scientific qualification is established.

**Loss-log precision audit and live state (2026-11-20 12:11 UTC):** A source-level review of the pinned runtime explains why successive loss lines look identical. `Celloc.CELLOC.map_cell_to_space` enables verbose output and sets `print_each=10`; `MapperConstrained.train` runs the configured 500 iterations; `_loss_fn` rounds each printed component to three decimal places. Therefore identical displayed values do not prove identical parameters or an optimizer stall. At 12:11:45 UTC, the supervised worker and its supervisor were alive after 6:17:44 wall time, with about 14.6 logical CPUs average and 110,366,532 KiB RSS. The worker log had 14 loss checkpoints; the fourteenth is at optimizer index 130, after 130 completed updates out of 500. The output directory still had no files. Keep the frozen run unchanged; treat the rounded losses as progress markers only, and decide qualification from the completed producer output and downstream frozen evaluation.

**Constrained optimizer progress (2026-11-20 12:57 UTC):** At 12:57:11 UTC launcher PID 40216, supervisor PID 40217 and worker PID 40491 remained alive under the frozen 24-CPU/384-GiB/48-hour budget. The worker had run 7:03:10 wall time, used 110,363,412 KiB RSS across 94 threads, and reported zero process swap; cumulative average CPU use was about 14.6 logical CPUs. The log contained 20 loss checkpoints; the twentieth is at optimizer index 190, after 190 completed updates of 500. The output directory remained empty and no terminal supervisor record existed. Continue this single run unchanged; no producer output or method qualification is established.

**Constrained optimizer progress (2026-11-20 13:26 UTC):** At 13:26:46 UTC supervisor PID 40217 and worker PID 40491 remained alive; the worker log had 24 loss checkpoints, corresponding to optimizer index 230 after 230 completed updates of 500. The worker had run 7:33:15 wall time, used 110,365,956 KiB RSS across 94 threads, reported zero process swap, and remained allowed on CPUs 0–23. Its cumulative CPU time was 5 days 1:24:25, equivalent to about 16.2 logical CPUs on average. No score graph, producer report or terminal supervisor record existed. Keep the current run and resource limits unchanged; producer completion, downstream evaluation and route qualification remain pending.

**Constrained optimizer progress (2026-11-20 13:43 UTC):** At 13:43:37 UTC supervisor PID 40217 and worker PID 40491 remained alive; the worker log had 26 loss checkpoints, corresponding to optimizer index 250 after 250 completed updates of 500. The worker had run 7:50:11 wall time, used 110,364,996 KiB RSS across 94 threads, reported zero process swap, and remained allowed on CPUs 0–23. Its cumulative CPU time was 5 days 7:51:56, equivalent to about 16.4 logical CPUs on average. No score graph, producer report or terminal supervisor record existed. Keep the current run and resource limits unchanged; producer completion, downstream evaluation and route qualification remain pending.

**Constrained optimizer progress (2026-11-20 14:00 UTC):** At 14:00:36 UTC supervisor PID 40217 and worker PID 40491 remained alive; the worker log had 28 loss checkpoints, corresponding to optimizer index 270 after 270 completed updates of 500. The worker had run 8:06:44 wall time, used 110,366,716 KiB RSS across 94 threads, reported zero process swap, and remained allowed on CPUs 0–23. Its cumulative CPU time was 5 days 14:14:48, equivalent to about 16.6 logical CPUs on average. No score graph, producer report or terminal supervisor record existed. Keep the current run and resource limits unchanged; producer completion, downstream evaluation and route qualification remain pending.

## Source and license

- Vendored code snapshot: `D:\Benchmarking` commit `933a678ac08bf9ac6b630a0b29152a8e3c882689`, which last updated the tracked Celloc `CELLOC.py`, `mapping_optimizer.py`, `utils.py`, and `loss.py` files.
- Package/license snapshot: `D:\Benchmarking` commit `ade7290fa7ebb4b83a1bdf5134e3f829305fd658`, which adds the MIT license without changing the Celloc code files.
- The source was compared against official upstream commit [`d0f2e06ffc9783f785c769a1be8ae9fe1fa346ef`](https://github.com/wwYinYin/Celloc/commit/d0f2e06ffc9783f785c769a1be8ae9fe1fa346ef). The vendored `Celloc/CELLOC.py` already carries two disclosed project adaptations: CPU device selection and a scikit-learn kNN graph fallback when `torch-cluster` is unavailable. The exact source audit is documented in `D:\Benchmarking\single_cell_st_benchmark\docs\CELLOC_ADAPTATION.md`; this work does not modify that source tree.
- The applicable MIT text is present in the package/license snapshot. The pinned source archive is copied into the SpatialMapKit-owned runtime; it is not edited there.
- The CPU runtime is frozen by `environments/celloc-linux-py39.in` and `environments/celloc-linux-py39.lock` and was installed with `uv` under the SpatialMapKit project runtime on gs150.
- The initial frozen candidate used `examples/benchmark/dbitplus_spot_rna_holdout_celloc_v1.json`; its full-path preflight passed, but its producer failed at the missing `X_pca` field. The single root-cause repair is frozen in `examples/benchmark/dbitplus_spot_rna_holdout_celloc_pca_retry1.json`, with an isolated output path. Its supervised full-path preflight and live shared-host gate passed before the producer launch recorded above. Use the project-owned uv environment. Do not rerun this retry, overwrite the first attempt, or change method epochs, reference pool, feature split, capacities or evaluation thresholds.

## Native task behavior and project transformation

The candidate calls the native `Celloc.CELLOC.paired_align` with `task="mapping"`, all frozen spatial spots, the complete reference-cell axis, and the source-backed integer capacities as `b_init`. In the pinned source, this creates the native capacity target `b * n_reference` and a reference-by-spot row-softmax transport. The adapter transposes that transport into SpatialMapKit's spot-by-reference score graph, retains each positive native probability edge, and records the full input axes and capacity provenance. SpatialMapKit's separate exact decoder then enforces each integer spot capacity and selects each reference at most once.

The adapter computes the reference-cell `X_pca` required by `Cal_Spatial_Net` using Scanpy PCA on the normalized frozen matching-feature matrix: 100 components, zero-centering, Arpack solver and seed 2024. Only the 7,768 mapping features enter the PCA; evaluator-only spatial RNA, held-out genes, and `obs` annotations do not. In native `paired_align`, the PCA is used to construct the reference-cell kNN graph; `use_rep=False` remains unchanged for the native reference expression-distance calculation. The hard assignment and graph orientation are additional SpatialMapKit-side adaptations. The result must not be described as a native Celloc hard assignment or compared as an unchanged upstream output. It also inherits the vendored source's existing CPU-device and scikit-learn kNN fallback adaptations; report and preserve the actual fallback used. The producer reads only the frozen matching-expression H5ADs, spatial coordinates and source-backed capacity CSV. The preflight requires paired RNA cell IDs in exact reference order and verifies that the paired RNA feature axis contains every mapping feature; additional measured features, including held-out genes, remain available only for the later transfer audit. Evaluator-only spatial RNA is not a producer input.

## Resource and numerical gates

The complete DBiT-Plus dimensions are 1,991 spots, 73,260 reference cells and 7,768 mapping genes. The single float64 reference-distance matrix is about 39.98 GiB. The producer's shape-based memory estimate includes multiple simultaneous copies of that matrix, score and optimizer arrays, dense expression inputs and overhead; it is a preflight bound, not measured memory. The first producer's supervisor measured a 177,539,084,288-byte peak process-tree RSS over 4,943.49 seconds, with an enforced 24-CPU affinity, no termination reason and zero output bytes. The worker failed before training because of the missing PCA input; this is not a measured successful-method resource result. The retry configuration retains 24 CPUs, a 384 GiB configured cap, 48 hours, a 48 GiB disk reserve and 32 GiB of producer output. Before launch, the supervised gate set the runtime RSS ceiling to the lower of the configured limit and 75% of available host memory, preserving at least 25% for the host. That gate has already passed; do not alter limits for the active process. Mapping remains separately limited to 4 CPUs, 64 GiB memory, 48 hours, a 24 GiB disk reserve and 24 GiB output. A fresh host snapshot is required before any later mapping or evaluation stage.

The pinned source computes `space_loss2` in each epoch even though the default `alpha` is zero. This adapter does not skip or rewrite that branch. The first producer failure is preserved at `/data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celloc_adapted_v1.failure.json`; it produced no score graph and therefore has no mapping, transfer audit, null comparison or scientific evaluation. The PCA repair does not relax the frozen task contract. If the retry preflight fails, or the one corrected attempt fails, retain the evidence and close this candidate; do not truncate the reference pool, remove features or alter Celloc's optimizer.

## Required post-run evidence

For a completed producer, verify its supervisor outcome, `producer_report.json`, exact score graph axes/support, exact capacity decoding, unique-reference invariant, `truth_read=false`, exact paired RNA value transfer, and the frozen 99-replicate full-pool and selected-reference null comparisons. The producer generates its retry-specific `mapping_config.json` beside `score_graph/`; use that generated config for mapping, then run the retry-specific evaluator and null manifests below. Do not use the original Celloc mapping/evaluation configs, which point at the failed first attempt. Record whether the scikit-learn or torch-cluster graph backend ran. A completed mapping or a positive transfer result is still candidate evidence only; it does not alone provide the project's two mechanism-complementary qualified spot routes.

The retry-specific downstream manifests are `examples/benchmark/dbitplus_spot_rna_holdout_celloc_pca_retry1_evaluator_v1.json`, `..._evaluation_v1.json`, and `..._null_v1.json`. They use the isolated retry mapping directory and preserve the existing evaluator, null seeds, 99 assignment replicates, 999 bootstrap replicates, common-feature coverage and qualification rule. The original Celloc manifests remain bound to the first failed attempt and must not be used for the retry output.

### Post-producer execution commands

Run these only after the supervised producer reports success and the generated score graph, `producer_report.json`, and `mapping_config.json` are present. The staged source tree is not a Git checkout, so explicitly bind every downstream run to its verified clean source commit and staged source path:

```bash
export PYTHONPATH=/data/linzishu/spatialmapkit/runtime/celloc-adapter-a4cb344/src
export SPATIALMAPKIT_GIT_COMMIT=a4cb3446c564aad230d170bdbec38c8eebef036b
export SPATIALMAPKIT_WORKTREE_DIRTY=false
CLI=/data/linzishu/spatialmapkit/runtime/core-py312/bin/spatialmapkit
cd /data/linzishu/spatialmapkit/runtime/celloc-adapter-a4cb344
OUT=/data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celloc_pca_retry1

"$CLI" inspect "$OUT/mapping_config.json"
"$CLI" submit "$OUT/mapping_config.json" --operation mapping \
  --job-directory /data/linzishu/spatialmapkit/jobs/celloc_spot_pca_retry1_mapping_v1
"$CLI" job-status /data/linzishu/spatialmapkit/jobs/celloc_spot_pca_retry1_mapping_v1
```

Check `job-status` until mapping is terminal and successful, then audit all selected paired RNA rows before either evaluator reads spatial held-out truth:

```bash
"$CLI" audit-mapping-transfer \
  --reference /data/linzishu/spatialmapkit/data/gse308167_dbitplus_gsm9239734_v1/reference/sc.h5ad \
  --selected "$OUT/mapping/transferred_rna.h5ad" \
  --output "$OUT/mapping/transfer_audit.json" \
  --memory-mib 8192 --block-features 128
```

Submit the candidate/comparator evaluation and the two-null/bootstrap evaluation as separate, sequential supervised jobs. Inspect and verify each terminal result before submitting the next:

```bash
"$CLI" inspect-operation examples/benchmark/dbitplus_spot_rna_holdout_celloc_pca_retry1_evaluation_v1.json \
  --operation benchmark_evaluation
"$CLI" submit examples/benchmark/dbitplus_spot_rna_holdout_celloc_pca_retry1_evaluation_v1.json \
  --operation benchmark_evaluation \
  --job-directory /data/linzishu/spatialmapkit/jobs/celloc_spot_pca_retry1_evaluation_v1
"$CLI" job-status /data/linzishu/spatialmapkit/jobs/celloc_spot_pca_retry1_evaluation_v1

"$CLI" inspect-operation examples/benchmark/dbitplus_spot_rna_holdout_celloc_pca_retry1_null_v1.json \
  --operation random_null_evaluation
"$CLI" submit examples/benchmark/dbitplus_spot_rna_holdout_celloc_pca_retry1_null_v1.json \
  --operation random_null_evaluation \
  --job-directory /data/linzishu/spatialmapkit/jobs/celloc_spot_pca_retry1_null_v1
"$CLI" job-status /data/linzishu/spatialmapkit/jobs/celloc_spot_pca_retry1_null_v1
```

The three job directories above were absent when these commands were prepared. Use the exact frozen criteria in `METHOD_SELECTION.md`; a successful producer, mapping, transfer audit, or evaluator alone does not qualify Celloc or close the two-route release gate.
