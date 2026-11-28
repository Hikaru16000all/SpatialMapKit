# Setup and operations

This guide contains the full installation, interface and workflow reference. Run shell commands from the repository root. For the project overview and results, see the [README](../README.md) and [research results](RESEARCH_RESULTS.md). Historical environment checks retain their original dates and commits; current package acceptance is recorded in the [0.1.0 release report](RELEASE_ACCEPTANCE_0.1.0.md).

## Run from source

The Linux Python 3.12 core set is pinned with package hashes in `environments/core-linux-py312.lock` and targets x86_64 manylinux_2_28, including h5py 3.15.1. Platform readers and segmentation have separate environments with their own hash-locked dependency sets; the Bin2cell/segmentation runtime remains separate from the core.

Install the locked core on Linux:

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r environments/core-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
python -m spatialmapkit methods
python -m spatialmapkit tasks
python -m spatialmapkit datasets
```

Install the optional Linux platform-reader environment separately. This lock covers the tested SpatialData reader stack, not all native layers in the support matrix and not the separate Bin2cell runtime:

```bash
uv venv --python 3.12 runtime/platform-py312
uv pip sync --python runtime/platform-py312/bin/python --require-hashes \
  environments/platform-linux-py312.lock
uv pip install --python runtime/platform-py312/bin/python \
  --no-deps --no-build-isolation -e .
uv pip check --python runtime/platform-py312/bin/python
```

Check only the files explicitly registered for one existing dataset. This does not recurse through directories, read file contents, or download anything; `examples/` and `skills/` paths resolve under the detected `source/` checkout (or `--project-root`), while dataset/output paths resolve under `--data-root`. Absolute external paths remain unchecked unless `--allow-external` is supplied, and are still limited to the catalog's fixed read-only external roots. The result reports path presence only, not content validity or benchmark eligibility:

```bash
spatialmapkit audit-dataset-paths m068_animal12_heldout_merfish --data-root /data/linzishu/spatialmapkit
spatialmapkit audit-dataset-paths her2st_A1_spot_capacity --data-root /data/linzishu/spatialmapkit --allow-external
```

The h5py 3.15.1 pin has a CPython 3.12 Linux wheel on [PyPI](https://pypi.org/project/h5py/3.15.1/). `--only-binary=:all:` makes installation fail clearly if a compatible wheel is unavailable instead of compiling native dependencies implicitly. The editable install uses the setuptools version pinned in the lock.

The hash-locked Linux core set was installed from scratch into isolated WSL2 CPython 3.12.16 on 2026-11-15; `uv pip check` passed. The paired cell example, independent identity evaluator and spot-capacity example also completed against source commit `9381c83` with clean run manifests. These examples verify the packaged workflow and are not biological evidence. Repeat this installation after changing the lock. If the distribution does not provide Python 3.12, `uv` can install it without changing the system Python:

```bash
uv python install 3.12
uv venv --python 3.12 runtime/core-wsl-py312
uv pip sync --python runtime/core-wsl-py312/bin/python --require-hashes \
  environments/core-linux-py312.lock
uv pip install --python runtime/core-wsl-py312/bin/python \
  --no-deps --no-build-isolation -e .
uv pip check --python runtime/core-wsl-py312/bin/python
runtime/core-wsl-py312/bin/spatialmapkit methods
```

The clean core workflow does not qualify optional method or MCP-host environments, establish biological accuracy, or exercise a user's real data. The platform-reader and segmentation environments have separate hash-locked Linux/Python 3.12 dependencies; their current scope and verification are recorded in the platform and segmentation guides. The bundled paired cell demo and its separate identity evaluator use:

```bash
runtime/core-wsl-py312/bin/spatialmapkit example NEW_DIRECTORY
runtime/core-wsl-py312/bin/spatialmapkit run NEW_DIRECTORY/mapping.json
runtime/core-wsl-py312/bin/spatialmapkit evaluate \
  NEW_DIRECTORY/run_pearson/mapping.json \
  --identity-truth NEW_DIRECTORY/identity_truth.json \
  --output NEW_DIRECTORY/identity-evaluation.json
```

### Windows native core environment

The project also provides a hash-locked Windows/Python 3.13 core dependency set. From PowerShell, create a clean environment, install its dependencies and install the checked-out package:

```powershell
uv python install 3.13.3
uv venv --python 3.13.3 runtime\core-win-py313
uv pip sync --python runtime\core-win-py313\Scripts\python.exe `
  --require-hashes environments\core-win-py313.lock
uv pip install --python runtime\core-win-py313\Scripts\python.exe `
  --no-deps --no-build-isolation -e .
uv pip check --python runtime\core-win-py313\Scripts\python.exe
runtime\core-win-py313\Scripts\spatialmapkit.exe methods
```

This lock covers the Windows core CLI and Python API only. Linux optional-method and image runtimes use their own platform-specific locks; this Windows core acceptance does not qualify those optional runtimes or biological methods.

Tangram is an optional, isolated experimental runtime. It has a separate Linux Python 3.12 lock with CPU-only PyTorch 2.5.1 and native `tangram-sc` 1.0.4; install it separately so the core environment does not inherit Scanpy/PyTorch dependencies:

```bash
python3.12 -m venv runtime/tangram-py312-v1
. runtime/tangram-py312-v1/bin/activate
python -m pip install --only-binary=:all: --extra-index-url https://download.pytorch.org/whl/cpu -r environments/tangram-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
```

The tested Linux lock targets x86_64 manylinux_2_28. Tangram accepts `method_parameters.accelerator` as `cpu`, `auto` or `gpu` and defaults to `cpu` to preserve existing runs. `auto` uses CUDA when the installed PyTorch runtime exposes a GPU, and `gpu` fails clearly otherwise. The checked-in lock is CPU-only, so GPU runs require a separate CUDA-enabled PyTorch runtime. GPU execution has not been qualified on the current Windows or gs150 hosts. Use `scripts/run_runtime.sh tangram-py312-v1 ...` to keep model caches and temporary writes inside the project root. Tangram remains experimental: see its adaptation note and the recorded synthetic identity counterexample below.

For the Codex MCP service, use the combined hash-locked Tangram/MCP runtime so optional Tangram configs can be inspected and submitted through stdio. Build the current wheel first, then create the environment from `environments/tangram-mcp-linux-py312.lock`:

```bash
uv build --wheel --out-dir dist
uv venv --python 3.12 runtime/tangram-mcp-py312
uv pip install --python runtime/tangram-mcp-py312/bin/python \
  --require-hashes --index-strategy unsafe-best-match \
  -r environments/tangram-mcp-linux-py312.lock
uv pip install --python runtime/tangram-mcp-py312/bin/python \
  --no-deps dist/spatialmapkit-*.whl
uv pip check --python runtime/tangram-mcp-py312/bin/python
```

The lock is fixed for Linux/Python 3.12 and includes PyPI plus the official PyTorch CPU wheel index. Keep `unsafe-best-match` in the install command because both indexes are consulted; exact package pins and the generated hashes constrain the selected artifacts. This runtime includes MCP SDK 2.3.0 and Tangram 1.0.4, but not scVI; the method catalog reports dependency readiness for the active interpreter.
scVI is another optional, isolated experimental runtime. Its scvi-tools 1.2.1 dependency requires NumPy below 2, so it has a separate pinned CPU lock and environment:

```bash
python3.12 -m venv runtime/scvi-py312-v1
. runtime/scvi-py312-v1/bin/activate
python -m pip install --only-binary=:all: --extra-index-url https://download.pytorch.org/whl/cpu -r environments/scvi-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
```

The isolated Linux CPU installation and two-test synthetic training/transfer workflow passed on gs150. scVI accepts `method_parameters.accelerator` as `cpu`, `auto` or `gpu` and defaults to `cpu` to preserve existing runs. Explicit GPU selection requires a CUDA-enabled PyTorch runtime and visible GPU. The checked-in lock is CPU-only, and GPU execution has not been qualified on the current Windows or gs150 hosts. Use `scripts/run_runtime.sh scvi-py312-v1 ...` to keep caches and temporary writes inside the project root. This does not establish biological performance or production-scale resource needs; see [scVI adaptation and qualification](SCVI_LATENT_ADAPTATION.md).

For a separate scVI-capable Codex MCP server, build the current wheel and install the combined hash lock in its own environment:

```bash
uv build --wheel --out-dir dist
uv venv --python 3.12 runtime/scvi-mcp-py312
uv pip install --python runtime/scvi-mcp-py312/bin/python \
  --require-hashes --index-strategy unsafe-best-match \
  -r environments/scvi-mcp-linux-py312.lock
uv pip install --python runtime/scvi-mcp-py312/bin/python \
  --no-deps dist/spatialmapkit-*.whl
uv pip check --python runtime/scvi-mcp-py312/bin/python
```

The separate MCP server uses `runtime/scvi-mcp-py312/bin/python -m spatialmapkit serve-mcp --root DATA_ROOT` and should be named `spatialmapkit_scvi` in Codex configuration. It includes scvi-tools 1.2.1, NumPy 1.26.4 and MCP SDK 2.3.0; Tangram is unavailable in this environment. Select the MCP server whose `list_methods` reports the chosen method's pinned dependency as ready. The Tangram and scVI servers expose the same fixed operations and must share the same confined data root; submit resource-intensive jobs sequentially.

```powershell
$env:PYTHONPATH = 'D:\SpatialMapKit\src'
python -m spatialmapkit methods
python -m spatialmapkit tasks
python -m spatialmapkit inspect path\to\config.json
python -m spatialmapkit run path\to\config.json
```

Configuration paths resolve relative to the config file. Output must be a new child of an existing directory; existing runs are never overwritten.

```json
{
  "schema_version": 1,
  "task": "cell_unique",
  "method": "pearson",
  "spatial": "spatial.h5ad",
  "reference": "reference_rna.h5ad",
  "paired_modalities": {"atac": "reference_atac.h5ad", "protein": "reference_protein.h5ad"},
  "output": "outputs/run_001",
  "budget": {"memory_gib": 8, "disk_gib": 1, "threads": 1, "timeout_seconds": 1800}
}
```

Inputs contain finite nonnegative measured values, unique `obs_names` and `var_names`; paired modalities use the same stable reference identity in `obs_names`, in any order. Mapping uses the explicit shared feature intersection (at least two), without implicit normalization. Raw reference values are preserved for reconstruction. Optional `obsm['spatial']` is copied to selected rows.

The cosine comparator retains sparse expression and computes the complete reference score matrix exactly. Pearson has an algebraically equivalent sparse path when both inputs are sparse; both retain the full reference pool and exact complete score matrix. Their preflight estimates account for sparse input storage plus dense score/solver workspace. See [sparse comparator limits](SPARSE_COMPARATORS.md). A bounded `snare_control` operation prepares a full-reference real RNA/ATAC assay self-control from original GSE126074 files; it is explicitly nonspatial and not generalization evidence. See [control preparation and evidence limits](SNARE_ASSAY_CONTROL.md).

For `spot_capacity`, provide either an integer `capacities` list in spatial row order or an ID-keyed CSV. CSV input requires `capacity_file`, `capacity_dataset_id`, `capacity_slice_id` and `capacity_split_id`; the required columns are `dataset_id,slice_id,split_id,spot_id,cell_count,capacity_source,mean_cell_numbers,pipeline_version`. It must contain exactly one row per spatial `obs_name` for the selected partition. The loader aligns by `spot_id`, rejects missing/extra/duplicate spots and mixed provenance, and records the source path and estimator version in mapping provenance. Existing CytoSPACE v1.1.0 training-panel capacity files are supported and are recorded as estimates, not ground truth. Benchmark-truth capacities are forbidden in production configs. Mapping output retains one row per assigned reference cell with its `spatial_id`; the separate modality evaluator can sum these measured rows by spot as a `generated_auxiliary` profile-reconstruction check.

Evaluation is separate:

```text
python -m spatialmapkit evaluate outputs/run_001/mapping.json --identity-truth truth.json --output evaluation.json
```

`truth.json` maps spatial IDs to reference IDs. Partial truth reports its denominator; this file never enters mapping configuration.

For workflows that transfer selected measured rows from a larger reference, `audit-mapping-transfer` compares every selected value to the original reference by stable cell and feature IDs, using backed H5AD reads and an explicit memory budget. It verifies transfer fidelity, **not mapping accuracy**:

```bash
python -m spatialmapkit audit-mapping-transfer --reference reference_rna.h5ad --selected selected_reference_rna.h5ad --output transfer_audit.json --memory-mib 8192 --block-features 128
```

For paired observed ATAC/protein or held-out features, use the separate `evaluate-modality` command or evaluator-only campaign `modality_truth` specifications. Feature axes are always aligned by complete IDs. Cell axes require exact equality by default; a measured modality with an explicitly smaller truth domain may set `coverage_policy: "observed_subset"`, which scores only declared observed IDs and reports prediction coverage (not an implicit intersection). Undefined correlations/detection metrics retain coverage, and modality failures remain separate. Per-feature average precision/AUROC treats observed values above zero as positives and predicted measured values as ranking scores; these are auxiliary detection metrics, not identity accuracy. See [modality evaluation](MODALITY_EVALUATION.md) for exact schema, memory controls, and evidence limits.

When spatial ATAC is stored as a Cell Ranger fragments table, the separate `spatial_atac_truth_prepare` operation can build an evaluator-only H5AD on a fixed reference peak registry. Any barcode suffix removal must be declared in its config. It writes only units observed in fragments and never zero-fills uncovered query rows. The resulting path must not appear in mapping configs; evaluation requires exact unit coverage or an explicitly supported `observed_subset` policy. See [spatial ATAC truth preparation](SPATIAL_ATAC_TRUTH_PREPARATION.md) and the GSE205055 example under `examples/evaluation/`.

For an existing 10x RNA + Antibody Capture HDF5, `prepare-paired-assay-holdout SOURCE.h5 NEW_DIRECTORY --test-fraction 0.1 --seed 20261113` creates disjoint train/query cells and protein-truth-separated cosine/Pearson campaigns. Query protein stays under the evaluator directory; identity accuracy is not applicable because the held-out source cell is absent from the reference candidates. No new source data are needed. This is a nonspatial within-assay technical holdout, not donor-level or spatial generalization.

For a 10x multiome reference HDF5 with `Gene Expression` and `Peaks`, `prepare-10x-multiome-reference SOURCE.h5 --output NEW_DIRECTORY --memory-gib 16 --disk-gib 1 --max-output-gib 8` writes paired RNA and ATAC H5ADs with exact barcode/feature/count round-trip checks. It preflights RAM and disk, and prepares reference inputs only; spatial coordinates, evaluator truth and dataset admission remain separate. MCP/Skill users can invoke the equivalent bounded `multiome_reference_prepare` operation.

The experimental `scvi_latent` cell route requires `scvi-tools==1.2.1` and original integer RNA counts in both domains. Set `method_parameters` to `{"max_epochs": 200, "seed": 0, "batch_size": 128, "n_latent": 10}` or explicitly revise those controls. It uses a joint native RNA representation followed by disclosed project distance scores and exact unique matching. Paired observed ATAC/protein rows are transferred after matching; ATAC-only/protein-only query integration is not implemented by this route. See [adaptation and qualification limits](SCVI_LATENT_ADAPTATION.md). No validated recommendation is claimed.

## AI interface

The fixed registered operation set is available from Python (`spatialmapkit.inspect_operation`, `run_operation`, `submit_operation`, `operation_status`, and `cancel_operation`) and the CLI (`inspect-operation CONFIG --operation KIND`, `run-operation CONFIG --operation KIND`, and the existing `submit`/status commands). MCP exposes every registered kind through `inspect_operation` and detached `submit_operation`; its synchronous `run_mapping` tool is limited to mapping. Each route uses the operation-specific inspector/worker and bounded runner, and MCP additionally confines declared paths to its configured data root.

`python -m spatialmapkit serve-mcp --root DATA_ROOT` serves newline-delimited JSON-RPC MCP on stdio. Configure an MCP client to launch this command in the same environment as the toolkit. The declared protocol is `2025-06-18`. Tools list actual method status, inspect configurations, execute mapping synchronously, submit registered operations as detached jobs, and read run/job status. Each tool advertises an object output schema, and successful calls return both readable JSON text and the same native JSON value in `structuredContent` for clients that consume structured results. All paths must stay inside `DATA_ROOT`; truth evaluation remains separate. Workers log to a sibling `.worker.log` so native output cannot corrupt the protocol stream. Prefer detached submission for long training calls, then query `get_job_status`.

The distributable Skill is `skills/spatialmapkit/SKILL.md`; the synchronized project-level install is `.agents/skills/spatialmapkit/SKILL.md`. Codex project/user installation and stdio MCP setup are documented in [Codex host setup](CODEX_HOST_SETUP.md).

The stdio server is protocol-tested and also has an integration test against the official MCP Python client. On Linux x86_64/Python 3.12, the separate `environments/mcp-client-linux-py312.lock` pins the complete client/test environment without adding MCP dependencies to the mapping runtime:

Codex installation and MCP host checks are documented in [Codex host setup](CODEX_HOST_SETUP.md). Two consecutive Skill-guided CLI calls completed `list_methods`, and the Codex desktop MCP host has completed synthetic cell and spot workflows. Automatic discovery of the project Skill in a fresh Codex session remains pending.

```bash
python3.12 -m venv runtime/mcp-client-py312
. runtime/mcp-client-py312/bin/activate
python -m pip install --only-binary=:all: -r environments/mcp-client-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
pytest tests/test_mcp.py tests/test_mcp_interop.py
```

This verifies the official SDK path, not every AI host or desktop client's configuration UX.

Windows Python 3.13 uses a separate hash-locked client environment. The client lock includes the Windows core dependencies and MCP SDK 2.3.0, while keeping MCP dependencies out of the core runtime:

```powershell
uv python install 3.13.3
uv venv --python 3.13.3 runtime\mcp-client-win-py313
uv pip sync --python runtime\mcp-client-win-py313\Scripts\python.exe `
  --require-hashes environments\mcp-client-win-py313.lock
uv pip install --python runtime\mcp-client-win-py313\Scripts\python.exe `
  --no-deps --no-build-isolation dist\spatialmapkit-*.whl
uv pip check --python runtime\mcp-client-win-py313\Scripts\python.exe
```

The Windows stdio service configures its real standard streams as UTF-8. The official SDK acceptance exercised tool discovery, platform/method catalogs, configuration inspection, a synthetic spot mapping and terminal run status. This verifies Windows MCP transport and one synthetic workflow; it does not qualify biological performance or every host application's configuration.

## Platform, reconstruction and image stages

```text
spatialmapkit inspect-platform IMPORT_CONFIG
spatialmapkit import-platform IMPORT_CONFIG
spatialmapkit inspect-reconstruction RECONSTRUCTION_CONFIG
spatialmapkit reconstruct RECONSTRUCTION_CONFIG
spatialmapkit inspect-segmentation SEGMENTATION_CONFIG
spatialmapkit segment-image SEGMENTATION_CONFIG
spatialmapkit inspect-operation SEGMENTATION_CONFIG --operation cellpose_sam_segmentation
spatialmapkit submit SEGMENTATION_CONFIG --operation cellpose_sam_segmentation --job-directory NEW_JOB_DIRECTORY
spatialmapkit job-status NEW_JOB_DIRECTORY
spatialmapkit evaluate-visium-labels --labels LABELS.npz --positions tissue_positions.csv --scalefactors scalefactors_json.json --memory-mib 512 --output spot-label-overlap.json
spatialmapkit estimate-visium-capacity --labels LABELS.npz --positions tissue_positions.csv --scalefactors scalefactors_json.json --dataset-id DATASET --slice-id SECTION --split-id all --memory-mib 512 --output capacities.csv
spatialmapkit submit CONFIG --operation platform_import --job-directory NEW_JOB_DIRECTORY
```

`estimate-visium-capacity` assigns each positive label centroid to at most one in-tissue spot and writes the mapping-ready capacity CSV, including zero-count spots. The label image and Space Ranger full-resolution coordinates must share a registered pixel space. This estimates nuclei per spot; it does not run segmentation or verify that each nucleus corresponds to one cell. See the [user guide](USER_GUIDE.md#estimate-spot-capacity-from-segmented-nuclei) for input details and interpretation.

The same `estimate-capacity` command accepts `--rna SPATIAL.h5ad` to reproduce CytoSPACE's RNA-content capacity fit from raw integer counts. `--mean-cell-numbers` defaults to the Visium setting of 5; the assumption and method source are written to the sidecar. RNA and image estimates share the capacity CSV schema and can be compared by spot ID. The RNA estimate is not independent truth. See the [user guide](USER_GUIDE.md#estimate-spot-capacity-from-segmented-nuclei) for the formula and interpretation.

`cellpose_sam_segmentation` is an optional, separately installed operation using Cellpose 4.2.1 and pinned `cpsam_v2` weights. Its registered example is `examples/segmentation/visium_dapi_mouse_brain_section_1_cellpose_sam_v1.json`; its model download and output remain inside the new job directory. See the [Cellpose-SAM user workflow](USER_GUIDE.md#segment-a-visium-dapi-image-with-cellpose-sam) for installation and licensing notes.

The existing DAPI Visium example uses an explicit OME channel name/index and
full-resolution pixel coordinates: `examples/segmentation/visium_dapi_mouse_brain_section_1.json`.
Review its 32 GiB RAM and 4 GiB disk reserve before submitting on another host.

Operation kinds include `mapping`, `platform_import`, `reconstruction`, `segmentation`, `cellpose_sam_segmentation`, `feature_link_prepare`, `multiome_reference_prepare`, `spatial_atac_truth_prepare`, `dbitplus_prepare`, `spot_rna_holdout_prepare`, `benchmark_run`, `benchmark_evaluation`, `scaled_he_prepare`, `gex_grid_prepare`, `segmentation_spot_evaluation`, `segmentation_instance_evaluation` and `labelme_rasterization`. MCP adds `inspect_operation` and `submit_operation` with the same fixed registry and declared-path confinement. `spatial_atac_truth_prepare` is explicitly evaluator-only and its H5AD output must never be used as a mapping input. `dbitplus_prepare` builds RNA plus measured same-section CellScape mxIF spot capacities for mapping and writes broad cell-type composition truth to a separate evaluator-only file; see `docs/DBITPLUS_SPOT_CAPACITY.md`. `spot_rna_holdout_prepare` freezes disjoint matching and evaluator features and writes separate mapping, post-assignment transfer and evaluator-only artifacts. The GEX image preparation CLI is `inspect-gex-grid` / `prepare-gex-grid`; examples chain that existing-data route through the pinned fluorescence StarDist model and secondary-label reconstruction in `examples/reconstruction/`. Choose the appropriate pinned runtime before serving MCP or submitting a task. The spot-overlap evaluation config example is `examples/segmentation/visium_dapi_spot_overlap_v1.json`; it uses the same separate MCP operation/job lifecycle. Use `scripts/run_runtime.sh RUNTIME_NAME ...` on gs150 so cache/model/config writes remain under the authorized project root.

For cross-platform mapping where stable feature IDs differ, use `inspect-feature-link CONFIG` and submit with `--operation feature_link_prepare`. The operation links only exact strings from a declared source `var` column to reference `var_names`, preserves original IDs and values, rejects duplicate links, and records unmatched features and zero-support cells. It never guesses aliases or aggregates genes. `examples/feature_link/visium_hd_to_m068_train.json` demonstrates the existing Bin2cell Visium HD reconstruction to M068 training-reference path; its unsupported-cell exclusion is explicit and the dataset remains an engineering fixture, not accuracy evidence.

CosMx directories that contain only `exprMat_file.csv[.gz]` and `metadata_file.csv[.gz]` can use the explicit `platform: "cosmx"` / `reader_options.cell_table_only: true` route. It preserves the complete matched cell-by-gene table and the configured global centroid columns; set `save_spatialdata: false`. Non-feature identifier columns can be listed in `exclude_feature_columns`. Unmatched expression/metadata IDs and duplicate cell IDs fail by default. `unmatched_policy: "exclude"` and `duplicate_policy: "exclude"` must each be explicit; the importer records all excluded IDs and row counts. Duplicate IDs cause all rows for those cells to be excluded, avoiding arbitrary selection or aggregation. Run `spatialmapkit audit-cosmx-csv CONFIG --imported OUTPUT/spatial.h5ad --output NEW_AUDIT.json` to compare counts, ordered IDs, metadata and coordinates back to the raw CSVs. This route does not load transcript points, images, masks or polygon boundaries and must not be described as a complete SpatialData/native geometry import.

Read `docs/PLATFORM_INGESTION.md`, `docs/BIN2CELL_ADAPTATION.md` and `docs/IMAGE_SEGMENTATION.md` for exact formats, adaptation boundaries and actual evidence. Native entrypoints cover the six requested platform families; only explicitly recorded real-export cases are qualified. Bin2cell membership/aggregation and native image segmentation are separate stages; do not confuse a working mask-input test with a validated complete HD workflow.

For an existing 10x-formatted Xenium `cell_feature_matrix.h5` plus `cells.csv[.gz]`, `import-10x-reference MATRIX.h5 --cells-csv cells.csv.gz --output NEW_DIR` preserves all Gene Expression IDs/counts and the source ordered cell metadata/centroids. Controls are excluded from the RNA reference explicitly. `audit-xenium-import --source SOURCE_DIR --imported NEW_DIR/reference_rna.h5ad --genes-only --output NEW_REPORT.json` independently verifies the complete RNA axis, exact values, IDs, centroids and coordinate order. This does not import images, transcripts, masks or boundaries.

For the supplied MERFISH/Cellpose layout (`cell_by_gene.csv`, `cell_metadata.csv`, `cellpose_micron_space.parquet`, `segmentation_specification.json`), `import-segmented-merfish --source SOURCE_DIR --dataset-id ID --output NEW_DIR` writes an RNA/centroid H5AD and retains every multi-z cell polygon in `cell_boundaries.parquet`. `audit-segmented-merfish` checks source counts, axes, metadata, centroids and polygon IDs/EntityID/ZIndex/WKB. This preserves the source segmentation and does not score its biological accuracy.

## Developer score interchange

`spatialmapkit.score_io.write_score_graph` exports explicit sparse candidate edges, complete frozen spatial/reference axes, native score semantics, source version and adaptation disclosure. Developers should also pass `environment` (Python and dependency versions), `method_parameters`, and `model_assets` (stable asset/version identifiers); these fields are validated and retained inside the mapping provenance. Older score graphs without those optional fields remain readable and are recorded as undeclared. This is producer-supplied provenance, not an independent attestation. The `native_score_graph` workflow supports both `cell_unique` and `spot_capacity`: it validates the axes, uses exact sparse full bipartite matching, expands each declared spot slot over the supplied support for capacity tasks, and transfers selected original reference data. No top-k reduction is performed by the decoder. Producers must disclose any candidate restriction used by their own method. Probability/transport zero entries are not support. Duplicated edges, infeasible support and floating-point encodings that lose distinctions fail explicitly.

Third-party method developers can run `examples/method_plugin/native_score_graph.py`. The bundled `spatialmapkit example NEW_DIRECTORY` also creates a ready-to-use `mapping_native_score_graph.json`:

The end-to-end producer contract, provenance fields, evaluation boundary, and admission criteria are documented in [the method developer guide](METHOD_DEVELOPER_GUIDE.md). The included cosine producer validates interface mechanics only. `examples/method_plugin/tangram_external.py` additionally demonstrates a real official method as an external producer on synthetic data; its short run is not biological qualification or a recommendation.

```bash
spatialmapkit example demo
python examples/method_plugin/native_score_graph.py --h5ad demo/spatial.h5ad demo/reference_rna.h5ad demo/score_graph
spatialmapkit run demo/mapping_native_score_graph.json
spatialmapkit evaluate demo/run_native_score_graph/mapping.json \
  --identity-truth demo/identity_truth.json --output demo/evaluation_native_score_graph.json
```

The H5AD producer preserves the complete input ID axes, uses the exact shared feature IDs, and refuses more than 100,000 complete-graph edges or a conservative 512 MiB working estimate. Its cosine implementation is a mechanics example, not a recommended method. The score graph records runtime and dependency versions, parameters, model asset identifiers and adaptation. Real plugins replace the scoring block with their native method and provide corresponding provenance; they run in the developer's own pinned environment outside the toolkit process. The toolkit validates and imports their graph but never installs or executes arbitrary plugin code.

`python -m spatialmapkit benchmark-decoder OUTPUT_DIRECTORY` performs the constructed 10k spatial × 100k reference graph/IO acceptance case (32 edges per row). This measures sparse decoder and data transfer behavior, **not native-method scalability or biological accuracy**.

`python -m spatialmapkit prepare-native-scale-benchmark DATA_DIRECTORY --output-directory OUTPUT_DIRECTORY` prepares a deterministic 10k × 100k, 50-feature Poisson positive-control dataset for the native Pearson/Cosine comparators. It writes truth-free method configs and a separate evaluator manifest. Inspect and submit `run_operation.json` through the `benchmark_run` operation; only after that detached job is supervisor-verified complete, inspect and submit `evaluation_operation.json` through `benchmark_evaluation`. The default per-method budgets are 64 GiB RAM, 20 GiB disk reserve, one CPU, 3,600 seconds and 12 GiB maximum output; the outer campaign supervisor receives 65 GiB RAM, enough to enclose each method supervisor. Override them explicitly when needed. This is method-scale/resource and synthetic planted-identity evidence only; it does not qualify biological accuracy or recommend a method.

## Resource limitations

Estimates are conservative planning bounds, not measured guarantees. RSS is sampled every 0.2 seconds and may miss transients; native memory allocations can outrun sampling. Threads are configured through numerical runtime environment variables, not a scheduler-level CPU quota. Disk reserve (`disk_gib`) and output limit (`max_output_gib`, default 10) are sampled every second and checked again on completion, not kernel-enforced quotas. Dense assignment is exact but does not imply all methods scale to 10k × 100k. Interrupted worker artifacts are partial; success requires `result.json` plus a successful supervisor record.

## Durable jobs and developer benchmark

Benchmark evaluator manifests may include evaluator-only categorical `label_truth`: cell mappings report region/type ARI and spot-capacity mappings report label-composition divergence. They can point to existing `mapping_file` outputs to avoid rerunning methods. See [label evaluation](LABEL_EVALUATION.md); these are auxiliary label agreement metrics, not identity accuracy.

```text
spatialmapkit submit CONFIG --job-directory NEW_JOB_DIRECTORY
spatialmapkit job-status JOB_DIRECTORY
spatialmapkit job-cancel JOB_DIRECTORY
spatialmapkit benchmark-run RUN_MANIFEST --output NEW_CAMPAIGN_DIRECTORY
spatialmapkit benchmark-evaluate EVALUATOR_MANIFEST --output NEW_REPORT_JSON
spatialmapkit split-groups UNITS_JSON --group-kind donor --seed 0 --output NEW_SPLITS_JSON
spatialmapkit prepare-split-data INPUT.h5ad --split-manifest SPLITS.json --unit-column sample_id --partition train --output NEW_TRAIN.h5ad
```

Detached jobs log submission, exact process identity and final outcome. Status verifies a live PID against its creation time and command; stale metadata never proves continued execution. Cancellation verifies the same identity. The CLI supports Linux/Windows process detachment; gs150 jobs are submitted from an SSH session inside the project runtime. Resuming arbitrary native model training checkpoints is not implied.

Run manifests contain `schema_version: 1`, optional `total_timeout_seconds`, and `cases` with unique `case_id`, `dataset_id`, `config` paths. Evaluator manifests are separate and keep identity/modality truth outside method configs. Cases run sequentially with their own budgets and new immutable output directories; failures remain visible and other cases continue. Identity and modality comparisons use explicit common domains; undefined metrics remain unfilled and no universal ranking is generated. `UNITS_JSON` maps sample IDs to known group IDs; three-way splits need at least three independent groups. `prepare-split-data` materializes only H5AD observations assigned to the selected frozen train/validation/test partition, preserves stable cell/feature IDs, measured X values and `obsm['spatial']`, records split provenance, and preflights memory. By default it retains only the split unit column and removes other obs/uns/layers; explicitly allowlist safe covariates with repeated `--include-obs-column`. Add `--unit-id` to materialize one held-out unit for a campaign case. Split-bound campaigns require the query artifact to contain only its bound unit at the requested partition and require reference/paired-modality artifacts to come from the train partition; evaluator bindings must match the method campaign. This prevents accidental partition-file swapping, while arbitrary third-party code/model-asset fitting is still not sandboxed. Section grouping supports section-level generalization claims only.

`examples/benchmark/m068_animal_split_v1.json` and the adjacent campaign files give a real-data, animal-held-out mechanics example using only existing M068 inputs. Stage the reference and spatial H5ADs with `prepare_m068_male_reference.py` and `prepare_m068_spatial_split_units.py`; these add explicit `split_unit` identifiers while recording the source IDs. The frozen split includes all 30 animals in the existing spatial source plus male reference replicates 4/5/6. It assigns reference replicates 4/5 to training and replicate 6 to held out; the campaign maps spatial animal 12 from the test partition with cosine and Pearson. `prepare-split-data --unit-column split_unit` then retains only `split_unit` and explicitly allowlisted `replicate` or `animal_id` fields. The mapping remains truth-free: this demonstrates split enforcement, full-axis mapping, and resource reporting, not identity accuracy or a method winner.

Each `benchmark-run` summary includes a `resource_summary.cases` row with the declared budget, conservative preflight working-set estimate, available-memory/free-disk snapshot, sampled process-tree RSS peak, wall seconds, output bytes, CPU-affinity status and termination reason. Estimates and sampled measurements remain separate; RSS is sampled every 0.2 seconds and may miss transients. Preflight- or campaign-budget-blocked cases have no measured run values. Compare resource rows only for compatible input sizes, feature axes, hardware and method settings; this is resource evidence, not accuracy ranking.

### MCP and detached benchmark campaigns

The registered `benchmark_run` and `benchmark_evaluation` operations let MCP clients inspect and submit campaign work through the same supervised job API. Each operation config contains `schema_version: 1`, a separate run/evaluator manifest path, a new output directory, and an outer `budget`. The run supervisor budget must exceed the largest per-case memory budget by at least 0.5 GiB, cover the manifest and case timeouts, cover each case thread and disk reserve, and cover the sum of per-case output limits. Evaluation memory must exceed the largest declared evaluator modality block by 256 MiB. All referenced configs, split manifests, truth, runs and outputs must resolve inside the MCP root.

For MCP, call `inspect_operation` with `operation: "benchmark_run"` or `"benchmark_evaluation"` and the operation config path; then submit the same config with `submit_operation` and `execute: true`, using a new job directory. Query `get_job_status` until it reports a terminal state. The matching CLI route is `spatialmapkit submit CONFIG --operation benchmark_run|benchmark_evaluation --job-directory NEW_JOB_DIRECTORY`. Mapping and benchmark_run never read truth. `spatial_atac_truth_prepare` may read fragments only to materialize a truth-marked evaluator file; `benchmark_evaluation` is the only operation that scores truth. `examples/benchmark/snare_cell_heldout_mcp_run_operation_v1.json` and `snare_cell_heldout_mcp_evaluation_operation_v1.json` form a paired existing-data end-to-end example; evaluator runs only after the run job is verified complete. The output paths are examples and must be changed to fresh locations before reuse. `m068_animal12_campaign_operation_v1.json` is a larger real-data campaign preflight example. These wrappers supervise the complete campaign/evaluator process tree while the campaign also retains its per-case resource records.
