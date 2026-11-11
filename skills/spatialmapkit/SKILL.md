---
name: spatialmapkit
description: Run or inspect SpatialMapKit unique spatial-cell mapping, paired RNA/ATAC/protein transfer and independent mapping evaluation through its CLI or MCP tools. Use for this toolkit; not for general spatial analysis or modifying benchmark truth.
---

# SpatialMapKit

Use the installed `spatialmapkit` command or `python -m spatialmapkit`. Source invocation needs the project's `src` on `PYTHONPATH`. Inspect `methods` before proposing a route: implemented, experimental, dependency-ready and formally validated are different states. Pearson/cosine are reference comparators, and current Tangram uses a disclosed adapted unique decoder. Do not describe them as universal benchmark winners.

The user selects a task:
- `cell_unique`: every spatial cell gets one distinct observed reference cell, with unused references allowed.
- `spot_capacity`: fill declared spot capacities using distinct reference cells; capacity source must be user/image/independent estimate, never hidden truth in a production run.

Read the toolkit README for current configuration fields. Inputs are H5AD measured matrices with unique IDs; paired modalities share stable reference IDs, not necessarily row order. Identity shortage or unsupported/infeasible matching must fail; do not add edges, duplicate references, downsample the pool or replace raw reconstructed values.

Use `inspect CONFIG` (or MCP `inspect_mapping`) to check shape and estimated RAM/disk. Explain the selected task, method/adaptation, input/output paths and resource budget before execution. When the user has authorized that configuration, run it with the same budget; do not ask again merely because this Skill is used. A budget failure calls for an explicit revised choice, not automatic approximation or unbounded retry.

MCP runs via `spatialmapkit serve-mcp --root DATA_ROOT`. Its tools are `list_methods`, `inspect_mapping`, `run_mapping`, `get_run_status`, `submit_mapping` and `get_job_status`. Execution/submission needs `execute=true`; all input/output/config/job paths must remain under that root. The interface exposes no arbitrary shell execution or truth-reading tool. Prefer detached `submit_mapping` for long native jobs, then query its actual process/outcome. CLI equivalents are `submit CONFIG --job-directory NEW_DIRECTORY`, `job-status DIRECTORY` and `job-cancel DIRECTORY`; cancellation checks PID, creation time and exact worker command before terminating its process tree.

Success requires worker completion and a successful supervisor/resource record. Retained native scores, partial files or a missing job handle alone do not prove success. Never overwrite an existing run. Original RNA and transferred ATAC/protein values are selected measurements, not generated predictions; spot-task transferred rows are individual assignments rather than aggregated spot profiles.

Evaluate truth separately with `evaluate MAPPING --identity-truth TRUTH --output REPORT`. Partial truth reports its denominator. Without identity truth, do not call regional agreement, correlation or confidence cell-identity accuracy. Synthetic examples prove workflow mechanics only.

For this user's gs150 deployment, all new files, environments, caches, temporary files and outputs must stay under `/data/linzishu/spatialmapkit`; `/home/ug1128u9` is read-only reuse. Use the project runtime configuration, preserve existing research work and never start broad biological benchmarks just to verify an interface.
