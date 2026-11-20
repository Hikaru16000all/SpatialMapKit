# Celloc `spot_capacity` adapter record

## Status

This is a candidate integration record, not evidence that Celloc passed the resource gate or a biological qualification. No SpatialMapKit Celloc mapping has been run on DBiT-Plus. Keep any eventual output labeled **adapted Celloc**.

## Source and license

- Vendored code snapshot: `D:\Benchmarking` commit `933a678ac08bf9ac6b630a0b29152a8e3c882689`, which last updated the tracked Celloc `CELLOC.py`, `mapping_optimizer.py`, `utils.py`, and `loss.py` files.
- Package/license snapshot: `D:\Benchmarking` commit `ade7290fa7ebb4b83a1bdf5134e3f829305fd658`, which adds the MIT license without changing the Celloc code files.
- The source was compared against official upstream commit [`d0f2e06ffc9783f785c769a1be8ae9fe1fa346ef`](https://github.com/wwYinYin/Celloc/commit/d0f2e06ffc9783f785c769a1be8ae9fe1fa346ef). The vendored `Celloc/CELLOC.py` already carries two disclosed project adaptations: CPU device selection and a scikit-learn kNN graph fallback when `torch-cluster` is unavailable. The exact source audit is documented in `D:\Benchmarking\single_cell_st_benchmark\docs\CELLOC_ADAPTATION.md`; this work does not modify that source tree.
- The applicable MIT text is present in the package/license snapshot. The pinned source archive is copied into the SpatialMapKit-owned runtime; it is not edited there.
- The CPU runtime is frozen by `environments/celloc-linux-py39.in` and `environments/celloc-linux-py39.lock` and was installed with `uv` under the SpatialMapKit project runtime on gs150.
- The frozen candidate selectors and supervised resource envelope are in `examples/benchmark/dbitplus_spot_rna_holdout_celloc_v1.json`. Do not begin Celloc review until the Polyomino producer/evaluation chain has reached a terminal outcome. Then refresh the shared-host state and run `python -m examples.method_plugin.celloc_external --config examples/benchmark/dbitplus_spot_rna_holdout_celloc_v1.json --preflight-only` under the Celloc candidate's own resource gate. Launch the exact same command without `--preflight-only` only if the complete path fits. Run both from the project root and project-owned uv environment. Neither command has run; verify the frozen input paths and that the output path is still absent during preflight.

## Native task behavior and project transformation

The candidate calls the native `Celloc.CELLOC.paired_align` with `task="mapping"`, all frozen spatial spots, the complete reference-cell axis, and the source-backed integer capacities as `b_init`. In the pinned source, this creates the native capacity target `b * n_reference` and a reference-by-spot row-softmax transport. The adapter transposes that transport into SpatialMapKit's spot-by-reference score graph, retains each positive native probability edge, and records the full input axes and capacity provenance. SpatialMapKit's separate exact decoder then enforces each integer spot capacity and selects each reference at most once.

The hard assignment and graph orientation are SpatialMapKit-side adaptations. The result must not be described as a native Celloc hard assignment or compared as an unchanged upstream output. It also inherits the vendored source's existing CPU-device and scikit-learn kNN fallback adaptations; report and preserve the actual fallback used. The mapping producer reads only the frozen matching-expression H5ADs, coordinates, and source-backed capacity CSV. It strips other `obs` annotations before calling Celloc. The preflight requires paired RNA cell IDs in exact reference order and verifies that the paired RNA feature axis contains every mapping feature; additional measured features, including held-out genes, are allowed for the later transfer audit. Evaluator-only spatial RNA is not a producer input.

## Resource and numerical gates

The complete DBiT-Plus dimensions are 1,991 spots, 73,260 reference cells, and 7,768 mapping genes. The single float64 reference-distance matrix is about 39.98 GiB. The producer's shape-based memory estimate includes multiple simultaneous copies of that matrix, score and optimizer arrays, dense expression inputs, and overhead; it is a preflight bound, not measured memory. The producer configuration allows up to 16 CPUs, 384 GiB process-tree memory, 48 hours, a 48 GiB disk reserve, and 32 GiB of producer output. The runtime RSS ceiling is the lower of the configured limit and 75% of available host memory at launch, preserving at least 25% for the host. The generic input estimate preflight remains conservative and requires at least half of available memory to remain free. Mapping is separately limited to 4 CPUs, 64 GiB memory, 48 hours, a 24 GiB disk reserve, and 24 GiB output. A fresh no-competing-heavy-job snapshot is required before preflight or execution.

The pinned source computes `space_loss2` in each epoch even though the default `alpha` is zero. This adapter does not skip or rewrite that branch. No frozen-input finiteness or normalization-maximum check, full-path resource preflight, producer run, score-graph decode, transfer audit, null comparison, or evaluation has yet been completed. If the declared preflight fails, retain the failure and close this candidate; do not truncate the reference pool, remove features, or alter Celloc's optimizer.

## Required post-run evidence

For a completed producer, verify its supervisor outcome, exact score graph axes/support, exact capacity decoding, unique-reference invariant, `truth_read=false`, exact paired RNA value transfer, and the frozen 99-replicate full-pool and selected-reference null comparisons. Record whether the scikit-learn or torch-cluster graph backend ran. A completed mapping or a positive transfer result is still candidate evidence only; it does not alone provide the project's two mechanism-complementary qualified spot routes.
