# SpatialMapKit user guide

SpatialMapKit is still in development. Read the [acceptance ledger](REQUIREMENTS.md) and [current implementation status](IMPLEMENTATION_STATUS.md) before treating any method, platform export or benchmark as release-qualified. Pearson and cosine are reference comparators. No method is certified as universally best.

## Install

Use the Linux Python 3.12 core lock. Commands and the WSL2 procedure are in the [README](../README.md#run-from-source). Optional methods, platform readers and segmentation use separate environments; the core install does not include them.

## Choose the task

| Task | Use when | Assignment contract |
|---|---|---|
| cell_unique | Each spatial observation represents one cell | Assign one different measured reference cell per spatial cell. Unused references are allowed. |
| spot_capacity | Each spatial observation is a spot with a justified cell count | Assign the declared nonnegative integer number of distinct reference cells per spot. Never reuse a reference cell. |

Do not use cell_unique to approximate a mixed spot. Do not infer capacities from evaluator truth. An insufficient reference pool, infeasible feature support or missing required input must fail explicitly.

## Prepare inputs

H5AD inputs need unique observation and feature IDs, finite nonnegative measured values, and finite coordinates in obsm['spatial']. Spatial and reference matrices must share at least two exact feature IDs. Mapping uses that intersection without implicit normalization.

For RNA, ATAC or protein transfer, supply the paired reference H5AD under paired_modalities. Its cell IDs must match the RNA reference IDs; row order may differ because transfer joins by ID. A cross-sample reference ID records the algorithm's selection and does not establish a true cell origin.

Spot capacities may be inline with a clear capacity_source, or loaded from a CSV with columns dataset_id, slice_id, split_id, spot_id, cell_count, capacity_source, mean_cell_numbers and pipeline_version. Rows must cover the spatial spot IDs exactly. Use traceable user measurements, image segmentation or an independently justified estimate.

Existing [cell example](../examples/mapping/xenium_sample2_region_vs_flex_development.json) and [spot example](../examples/mapping/her2st_a1_spot_cosine_existing_data.json) point to benchmark data and fixed capacities. They are schema examples only. Replace all paths, output directories and capacity selectors before use. The spot example's capacities are invalid for another spatial input.

## Inspect, run and evaluate

Paths resolve relative to the config file. Output must be a new directory under an existing parent.

```bash
spatialmapkit methods
spatialmapkit tasks
spatialmapkit inspect path/to/mapping.json
spatialmapkit run path/to/mapping.json
```

For long runs:

```bash
spatialmapkit submit path/to/mapping.json --job-directory path/to/new-job
spatialmapkit job-status path/to/new-job
```

Submission is not completion. Wait for a terminal successful outcome, then inspect the run report and transfer audit. Failed, cancelled, timed-out or partial outputs are not successful results.

Keep identity and modality truth in separate evaluator configs. Label agreement, held-out feature recovery, modality transfer and identity accuracy are different claims. Undefined metrics remain undefined. See [modality evaluation](MODALITY_EVALUATION.md), [label evaluation](LABEL_EVALUATION.md) and the task-specific benchmark docs.

## Common failures

- Reference pool too small or assignment infeasible: add eligible measured references or reduce the request for a scientific reason. Never duplicate reference cells.
- Capacity missing or invalid: provide exact ID-aligned nonnegative integer capacities with traceable provenance; never use hidden truth.
- No shared features or zero support: check stable feature IDs and measured values. Do not silently alias genes, drop unsupported cells or invent edges.
- Paired modality IDs mismatch: provide the same reference-cell IDs in both assays.
- Output already exists: select a new path; runs are immutable.
- Timeout or resource limit: inspect logs and resource records before changing a budget. A timed-out method did not complete.

## MCP and Skill

CLI, Python and MCP share the registered operation logic. The MCP server runs over stdio with a fixed data root; submit long operations and poll job status. See the [MCP section](../README.md#ai-interface) and the repository Skill at skills/spatialmapkit/SKILL.md.
