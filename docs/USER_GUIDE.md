# SpatialMapKit user guide

This guide takes a new user from the small synthetic examples to a configuration for their own AnnData inputs. It then explains the mapping files and separate evaluation. Start with the [project overview](../README.md), where the biological use case and expected inputs and outputs are introduced. Synthetic examples teach the mechanics; they are not biological evidence. For current research outcomes and case-specific method qualification, read the [research results](RESEARCH_RESULTS.md).

## 1. Install and inspect

The bundled examples use one environment. Run the Linux/WSL2 commands from the repository root with the [core Python 3.12 lock](../environments/core-linux-py312.lock). Select an additional environment only when you need its method, platform reader or segmentation backend. Windows has its own core installation instructions. [Setup and operations](SETUP_AND_OPERATIONS.md#run-from-source)

Before selecting a method, inspect the capabilities and current local data catalogue:

```bash
spatialmapkit methods
spatialmapkit tasks
spatialmapkit datasets
spatialmapkit platforms
spatialmapkit audit-dataset-paths DATASET_ID --data-root DATA_ROOT
```

The method catalog separates core-executable methods from `external_method_candidates`. An external producer is not a core `method` value; its entry states whether it is still experimental or has passed a named case-specific qualification. Check its task scope, evidence, producer config, environment lock and limitations before using it. A case-specific qualification is not a general method recommendation.

The platform catalogue reports the exact export versions and input layers covered by current audits, along with evidence scope and remaining qualification gaps. A version entered in an import configuration is provenance supplied by the user; it does not certify reader compatibility. The path audit checks only registered paths. It does not read data, check matrix contents or admit a dataset scientifically. Follow the dataset's source audit and task limitations before using it.

### Import a supported platform export

For native Visium, Visium HD, Xenium, CosMx, MERSCOPE/MERFISH or Stereo-seq inputs, start from a committed example in [`examples/platforms/`](../examples/platforms/) whose input layers match the export. The [`PLATFORM_SUPPORT_MATRIX.md`](PLATFORM_SUPPORT_MATRIX.md) defines the audited version/layer scope; the [ingestion guide](PLATFORM_INGESTION.md) documents reader-specific fields and limits. Do not treat a generic H5AD import or a table-only adapter as validation of images, transcripts, boundaries or segmentation.

Copy the closest configuration beside the source data, then update `source`, `output`, `dataset_id`, `export_version`, spatial unit, coordinate declarations, reader options and resource budget. Paths resolve relative to the config file. Keep the output directory new. Use the platform environment described in the ingestion guide, then inspect before importing:

```bash
spatialmapkit inspect-platform CONFIG.json
spatialmapkit import-platform CONFIG.json
```

Inspection checks the declared input and resource feasibility; it does not validate source values or biological eligibility. After import, compare the result with the platform-specific source audit when one is available. Record any unsupported layers and coordinate calibration limits. An import that completes is format/reader evidence only.

The resulting H5AD can enter a mapping configuration only when its measured spatial unit matches the task: cell-level exports may be considered for `cell_unique`; spot or bin exports require `spot_capacity` and a separately justified integer capacity for every spot/bin. Do not reinterpret bins as cells or infer capacity from RNA totals. For Visium HD, complete the documented Bin2cell reconstruction path before treating reconstructed regions as cells, and preserve assigned and unassigned bin membership. Platform import alone does not qualify a mapping method or dataset for biological evaluation.

The committed [`GSE346380 CosMx cell-table config`](../examples/platforms/gse346380_cosmx_cell_table.json) demonstrates a reproducible, table-only import using the project-relative data/output layout. Its named export has a passing value and axis audit, but the source has no matched reference or mapping eligibility; it is not a general CosMx recipe.

## 2. Choose the task

- Use `cell_unique` when each measured or reconstructed spatial cell should select one distinct observed reference cell. Unused reference cells are allowed.
- Use `spot_capacity` when each spot has a reviewed nonnegative integer capacity. Most routes fill these slots with distinct reference cells. The CytoSPACE route creates one unique sampled instance per slot and permits a source cell to recur when a rare type is sampled with replacement. Capacity values need an explicit source; evaluation truth cannot be used as production input.

Each assignment instance can be used only once. For CytoSPACE spot mapping, separate instances may point to the same source reference ID. The output records both identifiers. Mapping fails when its declared instance supply or supported edges are insufficient. A cross-sample reference ID records the algorithm's selection; it does not prove the spatial cell's biological identity.

| Your biological question | How to choose and check the analysis |
|---|---|
| Which observed reference profiles could account for individual spatial cells? | Use `cell_unique` when you need distinct source IDs. Check tissue, stage and cell-type composition using independently available annotations. A reference pool with ten cells of a type can supply that type only ten times, even if it has thousands of other cells. |
| Which reference profiles could fill the cells counted in a mixed spot? | Use `spot_capacity` when each spot has an independently supported cell count. DBiT-Plus derives these counts from registered CellScape imaging. If you need cell-type proportions and have no credible counts, use a proportion-estimating method and validate it on measured compositions. [Worked capacity example](DBITPLUS_SPOT_CAPACITY.md) |
| How well can RNA or a paired assay be recovered in my tissue? | Start with Pearson or cosine as inexpensive-to-configure comparators on a budgeted subset. Reserve measured spatial genes before choosing a method. Compare predictions on the same held-out genes, report coverage, and keep any final test separate from selection. For ATAC or protein, assess recovery against an independently measured spatial assay. [Existing results and controls](RESEARCH_RESULTS.md) |

For large inputs, run `spatialmapkit inspect path/to/mapping.json` before assignment and read the estimated memory against your budget. `pearson` and `cosine` switch to blockwise scoring and a sparse top-k candidate graph in auto mode above 512 query rows or 10 million query-reference pairs. Scores on retained edges are exact; the solver is globally optimal only on that graph. Preflight reports its candidate and expanded-edge memory estimate. Small jobs and `candidate_mode: exact` retain the full score matrix; a 100,000 × 100,000 float64 matrix alone occupies 80 GB (74.5 GiB). [Comparator storage, approximation limits and preflight](SPARSE_COMPARATORS.md)

## 3. Try the bundled examples

The examples below create small synthetic H5AD matrices, run the mapper and inspect their output. They teach the data shapes, stable IDs, row alignment and separation between mapping and evaluation. They do not show biological accuracy. Choose a destination that does not already exist.

### Cell-level mapping and separate identity evaluation

```bash
spatialmapkit example NEW_CELL_EXAMPLE
spatialmapkit inspect NEW_CELL_EXAMPLE/mapping.json
spatialmapkit run NEW_CELL_EXAMPLE/mapping.json
spatialmapkit evaluate NEW_CELL_EXAMPLE/run_pearson/mapping.json \
  --identity-truth NEW_CELL_EXAMPLE/identity_truth.json \
  --output NEW_CELL_EXAMPLE/identity-evaluation.json
```

The generator writes `spatial.h5ad` with shape 6 × 20, `reference_rna.h5ad` with shape 12 × 20, and paired `reference_atac.h5ad` and `reference_protein.h5ad` matrices. AnnData stores cells or spatial units in rows and measured features in columns. The unique cell IDs are in `obs_names`; gene IDs are in `var_names`; the six query coordinates are in `obsm["spatial"]`. ATAC and protein use the same twelve reference IDs as RNA but deliberately have their own feature IDs and row orders.

Run the commands in order. `example` generates the inputs and a truth file for the synthetic fixture. `inspect` checks the mapping configuration and resource budget. `run` scores and assigns references and transfers paired rows without reading identity truth. `evaluate` reads the generated truth only after mapping. Every example output path must be new.

### Spot-capacity mapping and exact capacity check

```bash
spatialmapkit example-spot NEW_SPOT_EXAMPLE
spatialmapkit inspect NEW_SPOT_EXAMPLE/mapping.json
spatialmapkit run NEW_SPOT_EXAMPLE/mapping.json
```

The fixture writes three spatial units, eight reference cells, twelve shared RNA genes and a paired seven-peak ATAC matrix. Its capacities are 2, 0 and 1. The zero-capacity spot is absent from assignment rows because no reference cell belongs there. The other two spots receive two and one cells, for three distinct reference IDs total. ATAC rows are deliberately shuffled relative to RNA, so a correct transfer demonstrates why stable cell IDs matter.

### Estimate spot capacity from segmented nuclei

For Visium, a segmentation label image can provide an image-based estimate of how many nuclei fall within each tissue spot. The command assigns each positive label's centroid to its nearest in-tissue spot, counts it only when it is within half the registered spot diameter, and therefore counts each segmented object at most once. It writes the provenance columns required by the mapping capacity input:

```bash
spatialmapkit estimate-visium-capacity \
  --labels nuclei_labels.npz \
  --positions tissue_positions.csv \
  --scalefactors scalefactors_json.json \
  --dataset-id DATASET --slice-id SECTION --split-id all \
  --memory-mib 512 --output capacities.csv
```

`nuclei_labels.npz` is a SciPy sparse 2-D label image with zero for background and a positive integer for each segmented object. `tissue_positions.csv` may use the six-column Space Ranger header or its headerless legacy form. Use full-resolution image pixel coordinates from the same registered image represented by the label matrix. The output contains in-tissue spots only, including zero counts; align the spatial H5AD to that exact spot axis before mapping. The source is recorded as `image_estimate`. A nucleus count estimates cell capacity and can diverge from cell counts when nuclei are missing, segmented twice, or cells are multinucleated; check image registration and segmentation quality before interpreting downstream assignments. This command does not segment an image or establish segmentation accuracy. The separate [Visium DAPI example](../examples/segmentation/visium_dapi_mouse_brain_section_1.json) currently documents the project's historical StarDist route; use labels from the segmentation method you intend to evaluate.

CytoSPACE also estimates spot capacities from spatial RNA. It normalizes each spot to counts per million, applies `log2(1 + CPM)`, sums across genes, and linearly anchors the minimum RNA-content spot and mean RNA-content spot to 1 (or 0 when the minimum is zero) and the declared mean cell count. For Visium, the CytoSPACE default mean is 5; provide a different value only when your platform or independent calibration supports it:

```bash
spatialmapkit estimate-capacity \
  --rna spatial_raw_counts.h5ad \
  --dataset-id DATASET --slice-id SECTION --split-id all \
  --mean-cell-numbers 5 --memory-mib 512 --block-rows 128 \
  --output capacities_cytospace_rna.csv
```

The RNA input must contain finite, nonnegative integer counts in `X`; select a count layer with `--layer`. The estimate processes rows in bounded blocks and preserves sparse matrices. Its output uses the same `spot_id` and capacity CSV schema as the image estimate, so compare the two by spot ID. The `cytospace_rna_estimate` source and the assumed mean are recorded in the sidecar. This is an RNA-derived estimate, not independent cell-count truth; if it is used as the mapping input, it cannot also validate that mapping's capacity accuracy.

### Segment a Visium DAPI image with Cellpose-SAM

The first full-resolution Cellpose-SAM example is the registered Brain Section 1 OME-TIFF. Install the optional segmentation extra into a dedicated environment, then inspect and submit its bounded job:

```bash
python -m pip install -e '.[cellpose-sam]'
spatialmapkit inspect-operation examples/segmentation/visium_dapi_mouse_brain_section_1_cellpose_sam_v1.json \
  --operation cellpose_sam_segmentation
spatialmapkit submit examples/segmentation/visium_dapi_mouse_brain_section_1_cellpose_sam_v1.json \
  --operation cellpose_sam_segmentation --job-directory jobs/visium-brain-section-1-cellpose-sam-v1
spatialmapkit job-status jobs/visium-brain-section-1-cellpose-sam-v1
```

The config selects OME channel 0 by the metadata name `DAPI`, retains full-resolution pixels, and pins Cellpose 4.2.1 with `cpsam_v2` weights from model revision [`b415529`](https://huggingface.co/mouseland/cellpose-sam/commit/b415529). First use downloads the model into that job's `model_assets/`; the weights are not bundled in the project package or repository. The [Hugging Face model repository](https://huggingface.co/mouseland/cellpose-sam) labels the weights BSD-3-Clause, while the [upstream Cellpose project](https://github.com/MouseLand/cellpose) notes its models were trained on CC-BY-NC data; review both terms for the intended use and cite [Cellpose-SAM](https://doi.org/10.1101/2025.04.28.651001). `device: auto` selects CUDA when PyTorch reports it available and otherwise uses CPU; set `cpu` or `cuda` explicitly to control that choice. Inspect the measured peak RAM and duration in the job record before choosing budgets for another image. Segmented nuclei are an image-derived capacity proxy, not cell identity truth. After successful segmentation, use `result.json`'s `labels` file with `estimate-visium-capacity` above.

### Run a resource-bounded CytoSPACE spot mapping

The registered `cytospace_score_graph` operation runs the pinned CytoSPACE score-graph producer and SpatialMapKit decoder under one detached process-tree memory, disk and wall-time supervisor. It runs the producer before the decoder, retains both logs, and records the source score graph and final mapping. The spatial H5AD must have stable feature IDs on the same axis as the reference; prepare it with `feature_link_prepare` when needed. The example config assumes the repository's existing CytoSPACE 1.1.0 environment; change `cytospace_python` to that environment's Python executable and edit the three input paths when using another dataset. If that environment needs a C++ runtime preload for R, set `r_library_preload`; the adapter applies it to its Rscript calls only.

```bash
spatialmapkit inspect-operation examples/method_plugin/cytospace_mapping.example.json \
  --operation cytospace_score_graph
spatialmapkit submit examples/method_plugin/cytospace_mapping.example.json \
  --operation cytospace_score_graph --job-directory jobs/brain-section-1-cytospace
spatialmapkit job-status jobs/brain-section-1-cytospace
```

The example reserves 200 GiB memory and 64 GiB disk, permits four CPU threads, and stops after 24 hours. The static estimate must fit within both the declared budget and 75% of live `MemAvailable`; the process-tree cap is also limited to 70% of that reading, leaving reserve for sampling and host fluctuations. During execution the supervisor samples the Python/R process tree and system `MemAvailable`; it terminates the job if either allowance is crossed. `resource_usage.json` records the preflight estimate, sampled process-tree peak, lowest sampled available memory and termination reason. Check other active jobs before submission. The 73,347-cell Section 1 example currently estimates about 183 GiB memory and 54 GiB temporary storage; those estimates are not measured peaks. The operation output root contains `resource_usage.json` and `result.json`; its `producer/` subdirectory contains `producer_result.json`, logs and transferred RNA, while `producer/spatialmapkit_mapping/` contains `mapping.json`.

### Read the mapping and transferred data

After either run, the output folders contain an assignment and one or more AnnData matrices:

```text
NEW_CELL_EXAMPLE/
├── mapping.json
├── run_pearson/
│   ├── mapping.json
│   ├── result.json
│   ├── selected_reference_rna.h5ad
│   ├── transferred_atac.h5ad
│   └── transferred_protein.h5ad
└── identity-evaluation.json
```

The top-level `mapping.json` is the input configuration. The run's `mapping.json` is the output assignment table. Each assignment contains `spatial_id`, `reference_id` and `score`. A spatial cell has one row. A spot with capacity above one has one row per assigned reference cell. Scores rank candidate matches under the selected method; they are not probabilities or truth labels. `result.json` reports whether the run completed, how many assignments it made and that mapping did not read identity truth.

The transferred H5AD matrices also contain one row per assignment. `obs["spatial_id"]` tells you where the selected cell was placed; `obs["reference_id"]` identifies the source measurement. When the query includes coordinates in `obsm["spatial"]`, the transferred matrix carries the coordinates for each spatial ID. Features remain in `var_names`. `selected_reference_rna.h5ad` contains the selected RNA rows, and `transferred_atac.h5ad` and `transferred_protein.h5ad` contain paired assay measurements selected by reference ID. The source values are copied from the reference matrices. They are not measurements made at those tissue coordinates.

Read and check an output with the core Python dependencies:

```python
import json
import anndata as ad
import pandas as pd

run = "NEW_SPOT_EXAMPLE/run_cosine"
mapping = json.load(open(f"{run}/mapping.json", encoding="utf-8"))
assignments = pd.DataFrame(mapping["assignments"])
print(assignments[["spatial_id", "reference_id", "score"]])

atac = ad.read_h5ad(f"{run}/transferred_atac.h5ad")
print(atac.obs[["spatial_id", "reference_id"]])
print(atac.shape)  # (3 assignments, 7 measured peaks)
```

For the capacity fixture, verify `len(assignments) == 3`, that there are three unique `reference_id` values, and that `spot:1` is absent. The accepted example run recorded these rows:

| `spatial_id` | `reference_id` | Cosine score |
|---|---|---:|
| `spot:0` | `ref:1` | 0.95115 |
| `spot:0` | `ref:4` | 0.94996 |
| `spot:2` | `ref:6` | 1.00000 |

These scores are the comparator outputs on the synthetic fixture, not correctness probabilities. The transferred ATAC matrix has three rows and seven peaks, and its values match the selected reference rows exactly by cell and feature ID. For the cell fixture, mapping returns six unique spatial IDs and six unique reference IDs; each paired matrix contains six rows.

The synthetic `identity_truth.json` gives the expected source cell for each generated spatial cell. Passing this truth to `evaluate` demonstrates an identity metric only because the fixture was constructed with known identities. Real experiments may not have cell identity truth. They can still map, then evaluate label agreement or held-out spatial RNA/ATAC/protein measurements when a suitable independent dataset is available. The evaluation target answers which claim a metric supports; it does not change the assignments.

## 4. Configure your own data

### Prepare the AnnData inputs

The core mapper consumes AnnData `.h5ad` files. In each expression matrix, rows are cells/spatial units, columns are genes, `obs_names` are unique stable cell or spatial IDs, and `var_names` are stable feature IDs. The query needs measured spatial RNA in `X`; the reference needs measured RNA for every candidate cell. The built-in Pearson and cosine comparators match features by exact shared IDs and require at least two shared genes. They do not normalize input counts or invent gene aliases.

Check what `X` contains on both sides. The reader accepts finite, nonnegative values. A nonnegative `log1p` matrix may pass that check and should be documented as transformed expression. The scVI count model requires nonnegative integer counts with known provenance. If `X` holds signed z-scores, SCTransform Pearson residuals or a signed CLR or batch-corrected representation, prepare a mapping H5AD from the retained measured layer and record which layer you used. Shifting or clipping residuals changes their meaning and cannot reconstruct counts.

If you will transfer ATAC or protein, prepare one H5AD per assay. Each file must cover every candidate reference cell using the same IDs as the reference RNA matrix. The file can store the cells in a different row order. Put spatial coordinates in `spatial.obsm["spatial"]` when the source provides them; mapping carries query coordinates onto the selected reference rows.

For a basic cell task, copy [`cell_unique_template.json`](../examples/user_data/cell_unique_template.json) beside your inputs. Change `spatial`, `reference`, `paired_modalities`, and `output` to paths accessible from that configuration. Remove optional assays you do not have. Set a realistic memory, disk, thread and timeout budget for the machine. Keep the output directory new. For a basic spot task, copy [`spot_capacity_template.json`](../examples/user_data/spot_capacity_template.json) and the adjacent [capacity CSV template](../examples/user_data/capacities_template.csv). Supply one reviewed nonnegative integer per spot and identify the dataset, slice and split. The selected capacity column is `cell_count`; `capacity_source` records where the count came from. The project does not treat RNA totals as observed cell counts or allow benchmark truth as production input.

Example configurations require local data. The committed M068 and DBiT-Plus configurations retain project data-root paths, so replace their source and output paths before use. They do not download the data. For a vendor-native platform export, import and audit it first using the matching example under [`examples/platforms/`](../examples/platforms/) and the exact version/layer scope in the [platform matrix](PLATFORM_SUPPORT_MATRIX.md). Importing a file alone does not establish that it is scientifically eligible for a mapping task.

### Real cell-level example: M068 animal-12

The project includes a real MERFISH held-out split for a cell-level workflow. The prepared files are `data/m068_merfish_v1/prepared/benchmark_split_v1/spatial_test_animal_12.h5ad` and `reference_train.h5ad`. The query contains 5,787 spatial cells from animal 12; the reference contains measured cells from the training animals. The committed Pearson and Cosine configurations are [`m068_animal12_split_pearson_v1.json`](../examples/benchmark/m068_animal12_split_pearson_v1.json) and [`m068_animal12_split_cosine_v1.json`](../examples/benchmark/m068_animal12_split_cosine_v1.json). Their recorded paths point to the project's gs150 data root. Before a new run, copy a configuration and set `spatial`, `reference`, and a new `output` path to files available on the target machine.

Inspect and run either comparator in the core environment:

```bash
spatialmapkit inspect CONFIG.json
spatialmapkit submit CONFIG.json --job-directory NEW_JOB_DIRECTORY
spatialmapkit job-status NEW_JOB_DIRECTORY
```

The existing Pearson and Cosine mappings completed as a truth-free campaign on the same frozen split. They each assigned all 5,787 query cells to distinct reference cells. The separate evaluator-only report found label ARI values of 0.162738 for Pearson and 0.156631 for Cosine, with full query and reference-label coverage. These values describe agreement with the available categorical annotation in this sample. They do not measure cell identity, held-out modality recovery, donor generalization, or statistical superiority, and the small difference does not select a winner. Mapping must finish before the label-truth evaluator is run. The exact input provenance and limitations are documented in [`METHOD_SELECTION.md`](METHOD_SELECTION.md#m068-animal-12-comparator-label-evaluation).

A separate clean WSL2 acceptance on 2026-11-17 verified the standalone workflow against a fresh Python 3.12 core-lock environment and a wheel built from source commit `8f8066c`. The prepared split inputs were re-materialized from the existing combined M068 processed source with the committed staging rules and `prepare-split-data`, using the repository's frozen `m068_animal_split_v1.json`; IDs and order matched the previous animal-12 query and training reference. Pearson completed all 5,787 unique assignments without reading evaluator truth, then the split-bound evaluator scored the run (`evaluated=1`, `unscored=0`) with cell-type ARI 0.162738 and full coverage. The first attempt using the older prepared files was correctly rejected because their metadata referred to a gs150 absolute split-manifest path; its failure was retained, and the files were rebuilt rather than editing provenance metadata. The successful artifacts and logs are in `E:\SpatialMapKit\acceptance\m068-real-cell-v1\` (with split-preparation intermediates under `D:\SpatialMapKit\data\acceptance_m068_20261117\`). This is one real cell-level workflow check. It does not establish annotation independence, cell identity accuracy, a method recommendation, spot workflow completion, or general support for other datasets and environments.

For a separate label evaluation of a completed run, use a copied evaluator manifest and operation configuration. Set each case's `run_directory` to the completed supervised run directory, preserve the registered `dataset_id`, set `label_truth` to the evaluator-only annotation file, and choose a new output path. Inspect and submit the operation only after confirming that the mapping job completed:

```bash
spatialmapkit inspect-operation EVALUATION_OPERATION.json --operation benchmark_evaluation
spatialmapkit submit EVALUATION_OPERATION.json --operation benchmark_evaluation --job-directory NEW_EVALUATION_JOB
spatialmapkit job-status NEW_EVALUATION_JOB
```

The committed comparator evaluator manifests show the schema and evaluator-only truth placement: [`m068_animal12_pearson_cosine_label_evaluator_v1.json`](../examples/benchmark/m068_animal12_pearson_cosine_label_evaluator_v1.json) and [`m068_animal12_pearson_cosine_label_evaluation_operation_v1.json`](../examples/benchmark/m068_animal12_pearson_cosine_label_evaluation_operation_v1.json). They refer to already completed historical runs and fixed output paths, so copy and edit them before submission. The evaluator report is auxiliary label agreement, not direct identity truth.

Mapping inputs are H5AD files with finite, nonnegative measured values and unique stable observation and feature IDs. Paired RNA, ATAC or protein matrices must carry the same reference-cell IDs; row order may differ because transfer aligns by ID. Features are aligned by exact stable IDs unless a separately reviewed feature-link operation is supplied. The core workflow does not silently normalize, fill missing measurements or invent feature correspondences.

For a frozen spatial query with a paired measured modality, `paired_spatial_subquery_prepare` accepts the source RNA H5AD, a separately held evaluator-modality H5AD, and a coordinate-only frozen query manifest. It preserves the manifest ID order and source coordinates, writes a mapping-only `query_rna.h5ad` and a separate `evaluator_protein.h5ad`, and reopens both outputs to compare all selected values and coordinates to their source rows. Do not add the evaluator artifact to a mapping config. The operation proves subsetting and source-value fidelity only; it does not prove biological identity or method accuracy.

For a null baseline, the registered `random_unique_control` operation samples a seeded uniform one-to-one injection from the paired reference pool and transfers only the selected original protein rows. It uses the same frozen query IDs and reference pool, records every assignment, and never reads evaluator-only spatial protein. The resulting prediction can be passed to a separate modality evaluator; its result is a random-assignment baseline, not a candidate mapping method.

To transfer a measured assay after a cell-level mapping has completed, use `paired_assignment_transfer` with the `mapping.json`, the same frozen query manifest, and the corresponding paired reference assay. This operation accepts `cell_unique` mappings only. It verifies the frozen query order and unique reference assignments, selects reference rows by ID, and audits the saved output against those source rows. This lets you add RNA, ATAC, or protein transfer without repeating the mapping run. Keep evaluator truth separate until assignments and transferred predictions are fixed.

For `spot_capacity`, declare paired assays (for example, `rna`) in the mapping config's `paired_modalities`; the mapping workflow writes the selected original rows to `transferred_rna.h5ad`. Then use `spatialmapkit audit-mapping-transfer` to compare every selected value and ID axis against the original paired reference. Do not use `paired_assignment_transfer` for a spot mapping. Run evaluator truth only after this audit succeeds.

For protein spatial-pattern evaluation against a frozen grid, use `spatial_protein_pattern_evaluation` with the transferred prediction, evaluator-only spatial protein, and the same query manifest. It applies per-cell `log1p` centered-log-ratio over the declared shared feature panel, computes per-target Spearman correlation over supported frozen spatial bins, and reports undefined targets and coverage. An optional `null_replicates`/`null_seed` pair adds a reproducible selected-reference permutation null: the evaluator permutes the fixed transferred protein rows across frozen query IDs before it reads measured protein values, preserving the exact selected reference pool and its paired measurements. The result reports the observed score and the null distribution on the common-defined target axis. This comparison tests spatial pattern association for the fixed subquery; it does not establish per-cell identity or clone equivalence.

For a user-owned dataset, copy [`cell_unique_template.json`](../examples/user_data/cell_unique_template.json) or [`spot_capacity_template.json`](../examples/user_data/spot_capacity_template.json) beside the input files, then replace every path, output directory, budget and dataset selector with values appropriate to the data and machine. The output directory must be new, and its parent directory must already exist when you inspect the configuration; the resource preflight checks free disk space at that parent and does not create arbitrary parent paths. The templates place the output directly under the existing configuration directory. The adjacent [`capacities_template.csv`](../examples/user_data/capacities_template.csv) gives the required header for spot capacities; add exactly one source-backed integer row per spot. The CSV rows join by `spot_id`, and the selected dataset/slice/split must cover every spatial ID exactly once. Supported `capacity_source` values are `user`, `image_estimate`, `independent_estimate`, `cytospace_rna_training_panel_mcn5`, `same_section_registered_mxif_cell_count`, and `same_section_CODEX_registered_cell_count`. `benchmark_truth` is reserved for evaluator use and is forbidden in production mapping. Unsupported values fail during configuration inspection, before a worker starts. Inline capacities are also accepted when supplied in spatial row order with a documented `capacity_source`.

Both templates use Pearson or Cosine only as transparent comparator examples. They are not method recommendations. The RNA paired-modality entry demonstrates transfer from the same reference file; when its path matches `reference`, the workflow reuses the already loaded reference and does not count that matrix twice in preflight. Remove the entry if no separate post-mapping RNA output is needed. Add ATAC or protein only when the measured assay is paired to the full reference cell-ID axis and its features are valid for that assay. Check `spatialmapkit methods` and the method qualification notes before selecting an available route. Paths resolve relative to the config file. Under WSL2, use paths visible to Linux (for example, `/mnt/e/data/sample.h5ad`) or config-relative paths; Windows drive notation such as `E:\data\sample.h5ad` is not translated automatically. Keep outputs new and inside the project data/output root when using MCP.

Configuration inspection and job submission use the active Python interpreter. For an optional external method, run both commands from that method's pinned environment; the core environment may not contain its package. Inspection checks the exact registered package version and fails before creating a run directory when the required runtime is missing or mismatched. A method-specific Python environment does not by itself provide an MCP server; use MCP for that route only when its configured server runtime also contains the pinned dependency.

### Qualified external example: adapted Celloc

`spatialmapkit methods`, Python `list_methods()`, MCP `list_methods`, and the SpatialMapKit Skill expose adapted Celloc under `external_method_candidates`. Its qualification covers measured held-out RNA recovery for one frozen DBiT-Plus `spot_capacity` split only; it does not establish cell identity accuracy or general performance. The catalog links the pinned producer, frozen example config, dedicated Python 3.9 environment lock, resource measurements and qualification evidence. See the [Celloc adaptation record](CELLOC_ADAPTATION.md) for the source pins, disclosed adaptations, frozen thresholds and completed evidence chain.

The external producer writes a native score graph and a mapping config. The catalog-linked frozen config records the completed gs150 case. Copy [`celloc_spot_capacity.example.json`](../examples/method_plugin/celloc_spot_capacity.example.json) for a new run, set `input_root` to the directory containing its relative DBiT-Plus inputs, and set the pinned Celloc source directory, a new output directory and cache directory. Run the adapter from the separate Python 3.9 environment in `environments/celloc-linux-py39.lock`; `--preflight-only` checks full input axes, capacities, paired-RNA coverage and the estimated resource requirement before launch. This producer adapter is separate from the core method configuration.

After a successful producer report, inspect the generated `mapping_config.json`. The completed case required four CPUs, 192 GiB and at most 24 hours for assignment; its 64-GiB and 96-GiB failures remain recorded. Refresh host resources before submitting it with `spatialmapkit submit CONFIG.json --job-directory NEW_JOB`, then poll `spatialmapkit job-status NEW_JOB`. After mapping, audit selected rows against the original paired reference values with `spatialmapkit audit-mapping-transfer --reference REFERENCE.h5ad --selected SELECTED.h5ad --output AUDIT.json`. Run evaluator and null/bootstrap configs only after mapping and transfer audit succeed. The committed evaluator manifests and qualification thresholds are listed in the adaptation record. Keep the claim bound to the named split and held-out measured-RNA endpoint.

Run an inspection before execution:

```bash
spatialmapkit inspect CONFIG.json
spatialmapkit run CONFIG.json
```

For long or resource-intensive operations, submit a detached supervised job instead of keeping a terminal session open:

```bash
spatialmapkit submit CONFIG.json --job-directory NEW_JOB_DIRECTORY
spatialmapkit job-status NEW_JOB_DIRECTORY
```

Use the same declared CPU, memory, disk and time budget in the configuration. A failed preflight is a stop condition: address the specific input or budget constraint before submitting again. Do not retry by silently sampling or trimming the reference pool. `job-cancel` checks the recorded process identity before terminating it.

## 5. Read and evaluate results

Keep the mapping output, `run_config.json`, `resource_usage.json`, logs, source audits and code version together. Mapping does not read evaluator truth. Evaluate identity only when suitable identity truth exists:

```bash
spatialmapkit evaluate MAPPING.json --identity-truth TRUTH.json --output EVALUATION.json
```

Use `evaluate-modality` or the registered modality-evaluation operation for independently measured held-out features or paired spatial assays. Results report defined metrics and coverage; undefined features and failed cases must remain visible. Label agreement, held-out measurement recovery and resource usage answer different questions. None should be substituted for direct identity accuracy.

For split-bound evaluation of a completed standalone mapping, use an evaluator manifest with `run_directory`, the frozen `split_manifest`, `unit_id`, and a top-level `partition`. The evaluator verifies supervisor completion, the recorded `run_config.json`, split provenance in the query/reference H5ADs, and complete query assignment or spot-capacity coverage. A sibling campaign manifest is not required for this standalone path. Keep `run_directory` with its run config, mapping, result and resource record; a bare `mapping_file` does not provide the same split and completion evidence.

## 6. Existing real-data spot example and its limits

The prepared DBiT-Plus example is [`examples/benchmark/gse308167_dbitplus_gsm9239734_cosine_v1.json`](../examples/benchmark/gse308167_dbitplus_gsm9239734_cosine_v1.json); its complete source and capacity rationale, budgets and evaluation caveats are in [`DBITPLUS_SPOT_CAPACITY.md`](DBITPLUS_SPOT_CAPACITY.md). The case uses 1,991 spots with capacities measured from registered CellScape mxIF cells, totaling 9,814 slots. The GEO attachment retains a `CODEXfeature` filename, but the paper describes this sample as CellScape-imaged. Use a fresh config/output directory for any new run and keep evaluator-only label truth outside the mapping config. This example qualifies mechanics and resource use only; its labels are reference-dependent and its paired-protein reference is not yet sufficient for transfer.

This case is useful for real spot-capacity mechanics and measured-resource evidence. Its broad cell-type labels depend on the same single-cell reference and are not independent spatial truth; reported Jensen-Shannon divergence is auxiliary composition agreement, not cell identity accuracy or a method recommendation. Protein transfer is not qualified by this example because a reviewed paired protein reference and cross-assay feature interpretation remain unavailable.

For a spot-level RNA recovery check on features withheld from matching, inspect and submit the frozen split preparation as a supervised operation:

```text
spatialmapkit inspect-operation examples/benchmark/prepare_gse308167_spot_rna_holdout_v2.json --operation spot_rna_holdout_prepare
spatialmapkit submit examples/benchmark/prepare_gse308167_spot_rna_holdout_v2.json --operation spot_rna_holdout_prepare --job-directory /data/linzishu/spatialmapkit/jobs/gse308167-spot-rna-holdout-prepare-v3
```

After reviewing the preparation manifest, inspect and submit the Pearson/Cosine campaign. Once the supervisor verifies that campaign completed, inspect and submit the separate evaluator:

```text
spatialmapkit inspect-operation examples/benchmark/gse308167_spot_rna_holdout_comparators_operation_v1.json --operation benchmark_run
spatialmapkit submit examples/benchmark/gse308167_spot_rna_holdout_comparators_operation_v1.json --operation benchmark_run --job-directory /data/linzishu/spatialmapkit/jobs/gse308167-spot-rna-holdout-comparators-v1
spatialmapkit inspect-operation examples/benchmark/gse308167_spot_rna_holdout_evaluation_operation_v1.json --operation benchmark_evaluation
spatialmapkit submit examples/benchmark/gse308167_spot_rna_holdout_evaluation_operation_v1.json --operation benchmark_evaluation --job-directory /data/linzishu/spatialmapkit/jobs/gse308167-spot-rna-holdout-evaluation-v1
```

The frozen feature list is stored in the preparation manifest. Only the 80% matching feature set enters mapping; selected reference cells' values on the disjoint 20% set are summed by spot and compared with the evaluator-only measured spatial values. This measures held-out spot RNA recovery for this one sample, not cell identity, donor generalization, or a universal method ranking. Tangram is configured separately because it requires its pinned optional runtime. The historical DBiT-Plus Tangram run and its corrected eight-thread retry are terminal. The corrected run filled all 9,814 registered capacities and transferred paired RNA exactly, but its held-out RNA Pearson score fell below both assignment-null 95th percentiles on the common-defined feature domain; it is a valid negative `spot_capacity` result and must not be described as qualification evidence. Do not resubmit the same candidate without a new, predeclared method-specific reason that changes task feasibility or input validity. The older example below is historical and is not a current submission recipe.

Historical Tangram example (not a current submission recipe):

```text
spatialmapkit inspect-operation examples/benchmark/gse308167_spot_rna_holdout_tangram_v1.json --operation mapping
spatialmapkit submit examples/benchmark/gse308167_spot_rna_holdout_tangram_v1.json --operation mapping --job-directory /data/linzishu/spatialmapkit/jobs/gse308167-spot-rna-holdout-tangram-v1
```

## 7. Common failure messages

- **Not enough reference cells or infeasible support:** verify the task units, full reference axis and native method support. CytoSPACE spot mapping can reuse a source cell only through explicitly recorded replacement instances; other routes require distinct reference cells. Correct the inputs or method without silently reducing the query.
- **No observed values on the shared matching-feature axis:** the mapping method cannot use a required spatial unit or reference candidate without an expression profile. Check source counts and the feature link, then correct the source or prepare a scientifically justified new feature axis. Do not drop the row or fill it with synthetic counts. Zero-capacity spots are exempt because they receive no assignment.
- **Capacity missing, invalid or from `benchmark_truth`:** supply one nonnegative integer capacity per spot from an allowed, documented source and rerun inspection.
- **Missing paired IDs or feature mismatch:** repair the input pairing or create a reviewed explicit feature link. Do not align by row order or guess aliases.
- **Transfer audit fails:** stop evaluation; the transferred matrix does not match the selected reference values by stable ID.
- **Metric is undefined or coverage is partial:** preserve the undefined status and denominator. Do not coerce undefined values to zero or report only the scored subset without its coverage.
- **Budget preflight or supervisor stops a job:** inspect the report and measured limit, then choose an explicit resource adjustment or narrower scientifically valid task. Do not launch repeated attempts without a diagnosed change.
- **Preflight rejects memory, disk, threads, or time:** read the preflight's estimated requirement and available resource report. Increase the declared budget only when the machine can provide it; otherwise choose a scientifically valid smaller task and record the changed scope. Do not submit a job that failed inspection.
- **Worker reports a timeout or resource limit:** read `job-status`, the supervisor outcome, `resource_usage.json`, and the worker log for the same job. Preserve the failed record and any partial output for diagnosis, but do not evaluate partial output as a completed mapping. Correct the identified input, implementation, or justified budget cause before submitting a new job.
- **Job reports `stopped_without_outcome`:** the recorded supervisor process is no longer verified and no terminal outcome proves success. Treat partial files as incomplete. Inspect the recorded log and job metadata, then determine whether the process failed, was interrupted, or the host became unavailable before any retry.
- **Job cancellation or a stale process record:** `job-cancel` terminates the recorded process tree only when the PID creation time and command still match the submitted supervisor. If the PID has been reused or the process cannot be verified, cancellation leaves the process alone and returns its current status. Check `job-status` and the recorded process details; never terminate a process by PID alone.
- **SSH or submit-terminal disconnect:** `submit` starts a detached supervisor, so a disconnected client does not by itself establish that the job stopped or failed. After reconnecting, query `job-status` for the same job directory and inspect its terminal outcome before deciding what to do. Do not submit a duplicate while the original job may still be running.

## 8. Python, MCP and method developers

Python callers use the same registered operations as the CLI:

```python
from spatialmapkit import inspect_operation, run_operation

inspection = inspect_operation("mapping.json", operation="mapping")
result = run_operation("mapping.json", operation="mapping")
```

Use `submit_operation`, `operation_status` and `cancel_operation` for durable jobs. MCP exposes the same fixed operations under a configured data root; see the project [Skill](../skills/spatialmapkit/SKILL.md) for client tools, path confinement and long-job behavior. MCP does not add a separate mapping algorithm.

Method developers should follow the [developer guide](METHOD_DEVELOPER_GUIDE.md): export native scores and support, preserve frozen axes, disclose project-side adaptations, pin the producer environment, keep truth evaluator-only and use the separate evaluator. Producer declarations are provenance supplied by the developer, not independent verification of the method's upstream behavior.
