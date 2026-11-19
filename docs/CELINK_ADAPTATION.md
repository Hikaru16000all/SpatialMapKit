# CelLink spot-capacity adaptation

## Selection evidence and scope

The separate `main15_cap4` benchmark provides a limited reason to review CelLink: ARI was 0.264447 on CAROTID P1 (rank 1/4) and 0.301643 on CAROTID P3 (rank 2/4), while a completed Lung5 case scored 0.004157 across all 3,717 targets. On XENIUM, native mapping and reconstruction completed, but the fixed GraphST stage was resource-blocked before evaluation. These are distinct biological units and do not establish a general ranking; the low Lung5 result and unevaluated XENIUM case remain part of the evidence. The benchmark ARI measures downstream region-label agreement after expression reconstruction, not identity accuracy or paired-modality recovery. This evidence supports a bounded SpatialMapKit trial, not qualification or a prediction of DBiT-Plus held-out RNA performance. The separate task-level results are recorded in `D:\Benchmarking\single_cell_st_benchmark\docs\MAIN15_CAP4_EXECUTION_UPDATE_20261119.md`; see `METHOD_SELECTION.md` for same-unit comparisons and separate capacity-module evidence.

The frozen CelLink 0.1.5 source is distributed under GPL-3.0 according to its bundled `LICENSE`, while its package metadata incorrectly carries an MIT classifier. The optional environment treats the source as GPL-3.0 and is kept separate from the SpatialMapKit core. The producer does not bundle or redistribute CelLink. A fixed `corr` invocation uses a fail-fast compatibility shim only for the source archive's missing, unused `cosine_distance` import.

## Frozen DBiT-Plus route

The candidate uses the frozen v3 split inputs: 1,991 spots, 73,260 reference cells, 7,768 mapping features, 1,942 disjoint held-out features and 9,814 registered CellScape capacity slots. The capacity CSV joins all spots by ID and remains the production capacity input. The evaluator-only measured held-out spatial RNA path is not supplied to the producer.

The producer strips annotations and invokes the native no-cell-type reciprocal UOT branch over one complete target-reference partition. It applies CP10K normalization and `log1p` to the mapping inputs, then restores CelLink's randomized partition order to the frozen axes. It retains every strictly positive native transport edge, including ties, and rejects malformed axes, nonfinite or negative values, or unsupported target rows. There is no top-k cutoff, score perturbation, pool truncation or synthetic edge.

The SpatialMapKit decoder expands each declared spot capacity into exact assignment slots and chooses distinct reference IDs from the full supported native transport graph. This changes CelLink's native partial/unbalanced soft semantics. The route is therefore reported as **CelLink 0.1.5, 经改编**. The native transport values remain unchanged in the score graph; evaluator truth remains in the separate evaluation stage.

The official examples mainly align weakly linked modalities. Applying CelLink to RNA on both sides is also a disclosed application-scope adaptation. The normalization denominator uses only the frozen matching panel because the 1,942 held-out features are absent from producer inputs.

## Resource gate

For the exact frozen axes, the CelLink producer estimate is 12,977,180,832 bytes (12.09 GiB) before score-graph export. At complete support, the raw transport has 145,860,660 edges; the raw matrix is 1,166,885,280 bytes and the three score-graph arrays require 3,500,655,840 bytes before compression. The producer envelope, including a 2 GiB allowance, is 18,625,320,320 bytes (17.35 GiB), a planning bound rather than measured RSS. A separate completed CelLink Lung5 run had 23,287,005 of 23,287,005 native transport entries positive. This makes complete support a realistic capacity-planning case, but does not prove the DBiT-Plus graph will have the same density.

For DBiT-Plus complete support, expanding 9,814 registered capacity slots across 73,260 references creates 718,973,640 assignment edges. The previous COO expansion allocated several full-sized intermediate arrays. The current decoder builds the repeated graph directly as CSR, preserving every supported edge and exact scores; inspection streams the row-index member to count actual capacity-expanded edges, then estimates loaded graph arrays, ordering/validation scratch, CSR and solver workspace, input storage, and a 2 GiB allowance. General run preflight now requires at least half of currently available memory to remain free. The frozen config reserves 48 GiB and one CPU for each producer/mapping step. Its mapping budget must pass this current-source estimate after the producer creates the actual graph; no DBiT-Plus CelLink mapping has run or measured RSS yet. If the estimate or live reserve fails, do not truncate support or reduce the reference pool.

A read-only gs150 metadata calculation on 2026-11-18 confirmed the exact frozen H5AD axes and capacity alignment: 1,991 spots, 73,260 reference cells, 9,814 total slots, maximum capacity 12, and no zero-capacity spots. Applying the current estimate formula to the complete-support case gives 38.38 GiB before negligible NPY-header differences, within the configured 48 GiB budget; the same point-in-time host reading showed 466.8 GiB available. This establishes planning feasibility only: the actual graph has not been produced, `inspect_run` has not been run on it, and peak RSS remains unmeasured. Recheck both the actual edge count and live memory immediately before mapping.

## Current acceptance state

The plugin producer, immutable dependency lock, candidate mapping config and focused interchange/decoder tests are prepared. No CelLink producer or mapping has run on the DBiT-Plus split. Do not call it qualified until the supervised producer and exact-capacity mapping finish, the selected original RNA values pass transfer audit, and the separate held-out evaluator beats both frozen assignment nulls and same-axis Pearson/Cosine baselines. Preserve a negative result as a valid candidate outcome.

The checked-in mapping example resolves its paths relative to the repository-root checkout. When executing from the isolated gs150 worktree under `worktrees/`, do not submit that example unchanged: generate a job-local config under the shared project output root with absolute paths to the already-frozen shared `data/` and `outputs/` inputs, plus a fresh CelLink output directory. This keeps the code worktree isolated while preserving the same input files, capacity selectors, budget and method parameters.

### Historical gs150 runtime installation (2026-11-18, superseded for isolation)

On gs150 (glibc 2.27), the locked `h5py==3.16.0` distribution falls back to a source build because no compatible wheel is selected. A plain sync also stalled against the default PyPI simple index. The following command block is retained as historical evidence only: it used the account's existing Conda cache and is explicitly rejected for the isolated CelLink producer. Use the independent project-owned Miniforge procedure below instead.

```bash
HDF5_PREFIX=/home/ug1128u9/miniconda3/pkgs/hdf5-1.14.6-nompi_h6e4c0c1_102
export HDF5_DIR="$HDF5_PREFIX"
export LD_LIBRARY_PATH="$HDF5_PREFIX/lib"
export CFLAGS=-std=gnu99
export LDSHARED="/usr/bin/gcc -shared"
export UV_CACHE_DIR=/data/linzishu/spatialmapkit/runtime/uv-cache
export UV_CONCURRENT_DOWNLOADS=1
export UV_CONCURRENT_BUILDS=1
export UV_HTTP_TIMEOUT=30
export UV_HTTP_RETRIES=2

uv pip sync --index-url https://mirrors.huaweicloud.com/repository/pypi/simple \
  --python /data/linzishu/spatialmapkit/runtime/celink-linux-py312/bin/python \
  environments/celink-linux-py312.lock
uv pip check --python /data/linzishu/spatialmapkit/runtime/celink-linux-py312/bin/python
```

The environment reported 43 compatible packages and imported `cellink-luo==0.1.5`, `h5py==3.16.0`, `anndata==0.10.5.post1`, `scanpy==1.9.8`, and the project's `load_celink()` adapter. A later dynamic-link audit found that h5py loaded HDF5 from `/home/ug1128u9/miniconda3/pkgs/`, so this environment is not accepted under the user's isolation requirement and must not be used for a candidate run.

### Independent CelLink runtime (2026-11-19)

The replacement environment is owned by the SpatialMapKit project and does not use the account's existing Conda installation:

- Miniforge 24.3.0-0 installer: `/data/linzishu/spatialmapkit/runtime/Miniforge3-24.3.0-0-Linux-x86_64.sh`, downloaded from the official conda-forge GitHub release.
- Prefix: `/data/linzishu/spatialmapkit/runtime/celink-miniforge-24.3.0-0`; environment: `envs/celink-py312` with Python 3.12.16 and HDF5 1.14.6. Conda classic solver was selected with `--no-plugins` because the host GLIBC 2.27 system `libstdc++` cannot load either the existing account's or Miniforge 24.3's libmamba plugin.
- The unchanged 43-package hash lock at source commit `11630f7` was installed using `uv pip sync`. h5py 3.16.0 used the environment's HDF5 and `libstdc++`, C99 mode, and `/usr/bin/gcc -shared` for the host-compatible source build. `setuptools` was restored after sync because uv correctly removed it as an unpinned package, while Miniforge's `distutils-precedence.pth` still expects `_distutils_hack`.
- `uv pip check` passed all 45 packages after that restoration. `cellink-luo==0.1.5`, h5py 3.16.0, anndata 0.10.5.post1 and scanpy 1.9.8 imported; `h5py.version.hdf5_version` reports 1.14.6; the frozen `load_celink()` adapter imported `cellink.model` and enabled its documented compatibility shim. `ldd` on h5py extensions resolves both `libhdf5.so.310` and `libstdc++.so.6` inside this project prefix.
- The producer roots TMPDIR, Matplotlib and Numba caches at the active interpreter's environment directory, so this Miniforge run does not write caches into the rejected prior CelLink runtime. The developer guide uses the frozen absolute-path mapping config for the deeper worktree layout.
- Logs: `/data/linzishu/spatialmapkit/logs/celink-miniforge-install243.log`, `/data/linzishu/spatialmapkit/logs/celink-conda-env-create243b.log`, and `/data/linzishu/spatialmapkit/logs/celink-uv-sync243d.log`.

- On gs150, SSH-provided `LD_PRELOAD=/usr/lib/x86_64-linux-gnu/libstdc++.so.6.0.25` makes a plain environment import fail because HDF5/ICU needs newer C++ symbols. With `LD_LIBRARY_PATH` set to this environment's `lib` and `LD_PRELOAD` set to its `libstdc++.so.6`, the frozen-worktree preflight imports and completes. The launch command must pass these variables into tmux; this corrects dynamic library selection and does not change method code or semantics.

This closes installation and adapter-import checks only. No frozen biological producer or mapping has run. The no-shared-heavy-job, full-support, live memory/disk, half-memory reserve, 48 GiB/one-CPU/24 h supervisor and fresh-output gates still apply.
