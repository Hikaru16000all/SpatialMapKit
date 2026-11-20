# Polyomino source-snapshot adaptation record

## Decision and provenance

This is an external-method adapter for the complete DBiT-Plus spot-capacity
case. It is a candidate experiment, not an accepted method result. The pinned
upstream tree is `JiekaiLab/Polyomino` commit
`9c46888a720fd1a52e75c0612023cfc64320d4e5`, whose source declares Polyomino
1.0.0 and includes an MIT license. The separately published PyPI
`Polyomino-sc` 1.0.1 distribution is not treated as this source tree's exact
artifact and is not installed.

The pinned source has a packaging inconsistency: `setup.py` identifies a
different project and reads a missing README. The adapter imports directly
from the pinned `src/Polyomino` tree, without changing upstream files or
claiming that the broken setup metadata is a valid installation. The runtime
uses the existing project-owned uv Python 3.9 environment prepared for
Celloc; at the recorded check, torch, Scanpy, AnnData, NumPy, SciPy imports
worked and `uv pip check` passed.

## Method path and adaptations

The producer calls upstream `Polyomino.spot_mapping` with the complete 73,260
reference cells, 1,991 spots, and frozen 7,768 training features; it retains
the upstream default of 500 epochs, CPU execution, and learning rate 0.1.
Inputs are used without additional normalization or log transform. The native
implementation filters genes with no reference-cell expression and then
uses its native shared-gene selection. The report records the requested
feature axis and this native preprocessing behavior.

The source expects `array_col` and `array_row`, while this H5AD stores integer
coordinates in `obsm['spatial']`. The coordinates were inspected as a unique
integer lattice, so the adapter maps x to `array_col` and y to `array_row`
without interpolation or reordering. The upstream function returns the
reference-by-spot probability matrix; the adapter transposes it, exports all
positive native edges, and leaves capacity enforcement to SpatialMapKit's
exact unique-reference decoder. The producer supervisor enforces CPU affinity,
timeout, process-tree RSS and output limits, and records measured CPU seconds,
peak RSS, wall time and output bytes. The producer configuration allows up to
16 threads, 48 hours, 384 GiB of process-tree memory, a 48 GiB disk reserve,
and 32 GiB of output. Its runtime RSS ceiling is the lower of the configured
memory budget and 75% of available host memory at launch, preserving at least
25% for the host. The generic input estimate preflight remains more
conservative and requires an estimate within half of available memory. The
supervisor refuses to start when the frozen-input estimate exceeds its
effective ceiling.
This changes the assignment endpoint and is
therefore reported as **adapted Polyomino**. The native model and its scores
are not altered. The input gate requires the paired RNA cell axis to match the
complete frozen reference order and requires every mapping feature ID to occur
in the paired RNA feature axis. The paired RNA feature axis may also contain
held-out genes and other measured features needed for the later transfer audit.
The gate also checks capacity-table provenance against the declared
registered-cell source. No evaluator truth is read by the producer.

The frozen source archive is kept outside Git at
`E:/SpatialMapKit/external_review/Polyomino-9c46888a720fd1a52e75c0612023cfc64320d4e5.zip`.
The archive and standalone producer have been transferred to
`/data/linzishu/spatialmapkit/runtime/polyomino-source-9c46888` on gs150; the
upstream source imports successfully from the existing uv Python 3.9 runtime.
The corresponding runtime path and frozen inputs are recorded in
`examples/benchmark/dbitplus_spot_rna_holdout_polyomino_source_v1.json`.

## Resource and evaluation gates

The adapter estimates the dense cell-by-spot optimizer state, expression
arrays, strip matrices, source storage, and fixed overhead before mapping.
This estimate is not measured peak RSS. The producer CLI and upstream
`spot_mapping` import were verified in the uv environment. The producer budget is 384 GiB, 16 threads, 48 hours,
48 GiB disk reserve, and 32 GiB maximum output; runtime RSS is capped at the
lower of the configured memory limit and 75% of launch-time available memory.
The input estimate gate still requires at least half of available memory to
remain free. The frozen-input `--preflight-only` check passed on 2026-11-20
after correcting paired-RNA feature-subset validation. It confirmed 1,991
spots, 73,260 references, 7,768 mapping features, 9,814 total capacities, and
complete mapping-feature coverage in the 10,237-feature paired RNA axis. The
estimate was 12,860,980,472 bytes, below the 384-GiB configured limit and the
then-current half-available-memory gate. This is a resource estimate, not
measured peak RSS. At 00:53 UTC the 72-CPU host had load 13.90/11.36/6.25 and
479 GiB available memory; active BWA used about 12 CPUs and Seurat clustering
about one CPU. Under the user's raised resource threshold, the producer
started at 00:55 UTC in detached tmux session
`spatialmapkit_polyomino_dbitplus_20261120`, with a 16-CPU affinity, 48-hour
timeout and 25% runtime memory reserve. Its supervisor and worker were live at
00:56 UTC. The process log is
`/data/linzishu/spatialmapkit/logs/polyomino-dbitplus-producer-20261120.log`.
Output, if successful, will be a native score graph, not a biological pass.
Qualification still requires exact capacity totals, unique reference use,
paired RNA transfer, frozen holdout evaluation, and the predeclared random
controls and effect criteria. Do not interpret successful execution or RNA
reconstruction as cell-identity accuracy.

## Validation

Eight focused adapter tests cover capacity axis alignment, complete support
export, resource-estimate scaling, quarter-memory-reserve capping, and supervisor resource sampling. A real
input preflight has passed after the paired-axis fix. Producer execution is
active and has not yet generated a terminal result; mapping and end-to-end
evaluation remain pending.
