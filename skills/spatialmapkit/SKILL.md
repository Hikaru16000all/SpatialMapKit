---
name: spatialmapkit
description: Use SpatialMapKit for versioned platform import, Bin2cell reconstruction, native image segmentation, unique reference-cell mapping, paired modality transfer and separate benchmark evaluation through CLI or bounded MCP jobs. Not for unrelated spatial analysis or editing benchmark truth.
---

# SpatialMapKit

Use the installed `spatialmapkit` command or `python -m spatialmapkit`. Source invocation needs the project's `src` on `PYTHONPATH`. Inspect `datasets` to select existing inputs, then `tasks` to choose a mapping contract and `methods` to select a route: implemented, experimental, dependency-ready and formally validated are different states. Pearson/cosine are reference comparators, and current Tangram uses a disclosed adapted unique decoder. Do not describe them as universal benchmark winners.

The user selects a task:
- `cell_unique`: every spatial cell gets one distinct observed reference cell, with unused references allowed.
- `spot_capacity`: fill declared spot capacities using distinct reference cells; capacity source must be user/image/independent estimate, never hidden truth in a production run.

Read the toolkit README for current configuration fields. Inputs are H5AD measured matrices with unique IDs; paired modalities share stable reference IDs, not necessarily row order. Identity shortage or unsupported/infeasible matching must fail; do not add edges, duplicate references, downsample the pool or replace raw reconstructed values.

Use `inspect CONFIG` (or MCP `inspect_mapping`) to check shape and estimated RAM/disk. Explain the selected task, method/adaptation, input/output paths and resource budget before execution. When the user has authorized that configuration, run it with the same budget; do not ask again merely because this Skill is used. A budget failure calls for an explicit revised choice, not automatic approximation or unbounded retry.

MCP runs via `spatialmapkit serve-mcp --root DATA_ROOT`. Its tools include `list_datasets`, `list_tasks` and `list_methods`, `inspect_mapping`, `run_mapping`, `get_run_status`, `submit_mapping` and `get_job_status`. Execution/submission needs `execute=true`; all input/output/config/job paths must remain under that root. The interface exposes no arbitrary shell execution or truth-reading tool. Prefer detached `submit_mapping` for long native jobs, then query its actual process/outcome. CLI equivalents are `submit CONFIG --job-directory NEW_DIRECTORY`, `job-status DIRECTORY` and `job-cancel DIRECTORY`; cancellation checks PID, creation time and exact worker command before terminating its process tree.

For preprocessing/evaluation, use `inspect_operation` / `submit_operation` with a fixed `operation` of `platform_import`, `reconstruction`, `segmentation`, `segmentation_spot_evaluation` (or `mapping`). CLI submission accepts `--operation KIND`; the same process/outcome checks apply. Pick an environment containing that operation's pinned dependencies. See the project `docs/PLATFORM_INGESTION.md`, `docs/BIN2CELL_ADAPTATION.md`, `docs/IMAGE_SEGMENTATION.md` or `docs/SEGMENTATION_SPOT_AGGREGATION.md` when using that stage, rather than guessing native input formats.

Platform imports must declare export version/schema, spatial unit, coordinate system and coordinate unit. CosMx global and FOV-local coordinates differ. HD bins are not already cells. Stable original feature IDs take precedence over renamed display symbols; duplicate stable IDs fail. Bin2cell currently accepts only declared 2 µm HD bins and existing labels/masks, retaining all bin membership/background accounting. A separate image-segmentation stage can produce masks but registration/scaling still needs validation; a hires-image mask is not automatically aligned to full-resolution coordinates. Reconstructed or predicted boundaries are not ground-truth cell boundaries.

For fluorescence OME-TIFF segmentation, set both `image_channel_index` (zero-based) and the exact `image_channel_name` from OME metadata. Do not infer channel identity from a dataset manifest's numbering convention. The supported path extracts one uncompressed 2-D OME page with original values and XY geometry, then passes it to the unchanged native Bin2cell/StarDist loader. Record the OME physical pixel size and verify the full-resolution coordinate scale against companion Space Ranger positions; dimension/range consistency alone is not independent registration. Fluorescence labels without independent boundaries remain exploratory and must not be reported as segmentation accuracy.

Success requires worker completion and a successful supervisor/resource record. Retained native scores, partial files or a missing job handle alone do not prove success. Never overwrite an existing run. Original RNA and transferred ATAC/protein values are selected measurements, not generated predictions; spot-task transferred rows are individual assignments rather than aggregated spot profiles.

Execution completion is separate from scientific quality. Inspect any `visual_review.json` returned by `get_run_status` and source/boundary previews before describing segmentation as usable. The hires Visium demonstration completed natively but failed visual QC (mostly fiducials detected); preserve that negative result and use an appropriately resolved input for subsequent validation. Do not retune thresholds or delete predicted objects merely to make a failed example look successful.

Evaluate truth separately with `evaluate MAPPING --identity-truth TRUTH --output REPORT`. Partial truth reports its denominator. Without identity truth, do not call regional agreement, correlation or confidence cell-identity accuracy. Synthetic examples prove workflow mechanics only.

For this user's gs150 deployment, all new files, environments, caches, temporary files and outputs must stay under `/data/linzishu/spatialmapkit`; `/home/ug1128u9` is read-only reuse. Use the project runtime configuration, preserve existing research work and never start broad biological benchmarks just to verify an interface.
