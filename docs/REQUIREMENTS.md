# Agreed release requirements

Status: implementation in progress. No public-release readiness claim.

## Users and interfaces

An independent research-quality toolkit for mapping users and mapping-method developers. CLI and Python are primary; MCP and Skill both expose the same bounded operations. Linux and Windows WSL2 are supported targets. Public licensing/distribution is deferred until internal validation. No hosted compute or public leaderboard service is required.

## Scientific contract

- Cell task: every measured/reconstructed spatial cell selects one distinct, observed reference cell. Reference leftovers are allowed. Infeasible support or insufficient reference cells fails without fabricated edges, copying or silent pool reduction.
- Spot task: integer capacity-constrained assignment is separate; multiple distinct reference cells may occupy a spot. Capacity provenance is explicit and hidden evaluation truth cannot be production input.
- RNA, ATAC and antibody-panel/spatial-protein workflows are all first-release requirements. Unique identities are selected before transferring paired measured modalities. Generated values are auxiliary and never called original measurements.
- Preserve native scores/support and disclose independent unique decoding or other adaptations. Native hard assignments must be validated rather than replaced silently.
- Subcellular data uses an appropriate reconstruction workflow (Bin2cell for qualified Visium HD inputs); reconstructed cells retain source-bin and segmentation provenance.
- Read platform segmentations and support resegmentation. Validate representative Visium, Visium HD, Stereo-seq, Xenium, CosMx and MERFISH/MERSCOPE export versions; offer documented generic inputs.
- Deliver at least two validated, mechanism-complementary eligible routes for each task, using task-specific evidence and resources rather than a universal ranking. Pearson and Cosine are transparent comparators, not two complementary qualified routes. Experimental and restricted-license plugins are separate; a method that merely runs does not meet this requirement.

## Evaluation and reproducibility

Evaluator-only `label_truth` supports auxiliary anatomical-region/cell-type agreement for `cell_unique` mappings and spot label-composition divergence for `spot_capacity` mappings; both remain separate from direct identity accuracy. Existing `mapping_file` outputs can be evaluated without rerunning the method, but do not carry an independent supervisor-completion claim.

Built-in standard tasks plus user datasets/method plugins; fixed splits, method/evaluator separation, exact ID alignment or explicitly declared observed-subset modality coverage, uncertainty/undefined coverage reporting, resource statistics and reports. Biological validation covers at least two independent dataset sources; multiple slices do not automatically constitute independent donors or animals. RNA, ATAC and protein each require at least one spatially measured case consistent with its task assumptions; nonspatial paired assays are supplementary. Direct identity/location/modality metrics require appropriate truth. Held-out measured features can evaluate transfer but do not establish cell identity; regional agreement, stability and QC are auxiliary. No false accuracy or universal composite score. Freeze source release/commit, dependency environment, model assets, feature links, parameters and implementation/adaptation identity.

## Execution

User-provided CPU/server resources, CPU-capable basic route and optional accelerators. Preflight RAM, disk, threads and time; stop and suggest explicit adjustments on budget failure. Do not silently approximate or subsample. Durable remote jobs and resumable stages must not imply arbitrary native training checkpoint support. Server-scale acceptance target: 10,000 spatial cells and 100,000 reference cells, with method-specific measured limits. Tiny bundled examples plus on-demand fixed-source standard datasets. All directions must pass phased acceptance before formal first release.

## Current environment and boundaries

Local code: `D:\SpatialMapKit`; remote project: `/data/linzishu/spatialmapkit`. Existing `/home/ug1128u9` sources can be read/reused but not modified. Existing D:\Benchmarking research worktree has unrelated changes and must remain untouched. Local disks were low at discovery; do not install large local environments or download biological data without adequate space.

## Existing-data-first policy

Prefer data already present under `/data/linzishu/spatialmapkit/data` or explicitly identified in the existing benchmark tree. `spatialmapkit datasets` and MCP `list_datasets` expose the currently reviewed inventory without scanning files or downloading data. The explicit CLI `audit-dataset-paths` checks only registered paths and confines external checks to the catalog's read-only allowlist. Dataset availability, import audit, technical mapping execution and independent biological truth are separate evidence levels; a dataset may support resource or adapter testing while remaining ineligible for accuracy ranking. Add new sources only when an existing asset cannot answer a required question, and record the reason before any acquisition.

## Acceptance evidence required

| Requirement | Evidence required |
|---|---|
| Unique cell and spot assignment | Known-answer correctness and infeasibility tests, real task-admissible inputs, explicit capacity provenance and original-value transfer audits. |
| Paired RNA, ATAC and protein | Paired reference IDs, independent measured spatial cases and held-out feature or modality evaluation with undefined metrics and coverage reported. |
| Interfaces and installation | Reproducible Linux and Windows WSL2 installation; consistent CLI, Python, MCP and Skill workflows. |
| Complementary method routes | At least two scientifically qualified, mechanism-complementary routes per task, with fixed source, environment, native support, adaptation disclosure, comparable evaluation and measured resources. Pearson and cosine remain comparators. |
| Platform formats | Representative native exports for Visium, Visium HD, Stereo-seq, Xenium, CosMx and MERFISH/MERSCOPE with declared versions and audited axes, coordinates and supported geometry. |
| Reconstruction and resegmentation | Real biological Bin2cell reconstruction with complete bin membership and unassigned counts; independent boundary or quality evidence and a usable resegmentation workflow. |
| Benchmark and developer workflow | Frozen splits, evaluator-only truth, external method integration, resource and failure records, and a comparable independent evaluation report. |
| Durable execution | Enforced resource limits, cancellation and timeout behavior, process identity checks, and disconnect-independent long-running remote work. |
| Scale and release | Valid 10,000-spatial by 100,000-reference technical evidence, measured method-specific limits, clean-environment user/developer acceptance, fixed package and environment, version and release evidence. |

Current evidence and next actions are maintained in [IMPLEMENTATION_STATUS.md](IMPLEMENTATION_STATUS.md); prior evidence and superseded states remain in [IMPLEMENTATION_HISTORY.md](IMPLEMENTATION_HISTORY.md). Method-specific qualification criteria are in [METHOD_SELECTION.md](METHOD_SELECTION.md).

The exact platform/export-version/input-layer evidence and remaining gates are tracked in [PLATFORM_SUPPORT_MATRIX.md](PLATFORM_SUPPORT_MATRIX.md), with detailed source audits in [PLATFORM_INGESTION.md](PLATFORM_INGESTION.md).
