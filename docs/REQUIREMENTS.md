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
- Recommend approximately 2–3 validated complementary routes per task, using task-specific evidence and resources rather than a universal ranking. Experimental and restricted-license plugins are separate.

## Evaluation and reproducibility

Built-in standard tasks plus user datasets/method plugins; fixed splits, method/evaluator separation, exact ID alignment, uncertainty/undefined coverage reporting, resource statistics and reports. Direct identity/location/modality metrics require appropriate truth. Held-out features, regional agreement, stability and QC remain auxiliary. No false accuracy or universal composite score. Freeze source release/commit, dependency environment, model assets, feature links, parameters and implementation/adaptation identity.

## Execution

User-provided CPU/server resources, CPU-capable basic route and optional accelerators. Preflight RAM, disk, threads and time; stop and suggest explicit adjustments on budget failure. Do not silently approximate or subsample. Durable remote jobs and resumable stages must not imply arbitrary native training checkpoint support. Server-scale acceptance target: 10,000 spatial cells and 100,000 reference cells, with method-specific measured limits. Tiny bundled examples plus on-demand fixed-source standard datasets. All directions must pass phased acceptance before formal first release.

## Current environment and boundaries

Local code: `D:\SpatialMapKit`; remote project: `/data/linzishu/spatialmapkit`. Existing `/home/ug1128u9` sources can be read/reused but not modified. Existing D:\Benchmarking research worktree has unrelated changes and must remain untouched. Local disks were low at discovery; do not install large local environments or download biological data without adequate space.

## Existing-data-first policy

Prefer data already present under `/data/linzishu/spatialmapkit/data` or explicitly identified in the existing benchmark tree. `spatialmapkit datasets` and MCP `list_datasets` expose the currently reviewed inventory without scanning files or downloading data. Dataset availability, import audit, technical mapping execution and independent biological truth are separate evidence levels; a dataset may support resource or adapter testing while remaining ineligible for accuracy ranking. Add new sources only when an existing asset cannot answer a required question, and record the reason before any acquisition.

## Acceptance ledger

| Requirement | Evidence needed | State |
|---|---|---|
| Unique cell and capacity spot mapping | Exhaustive small-graph correctness; forbidden-edge/infeasibility tests; actual workflow outputs | core verified; real HER2ST A1 Pearson and cosine spot-capacity runs plus exact transfer audits passed using the same estimated capacity source; no independent accuracy evidence, so neither establishes a winner |
| Paired RNA/ATAC/protein transfer | Reordered ID tests and original-value equality; real paired examples | synthetic and RNA/protein self-controls plus GSE126074 same-source cell-held-out RNA→ATAC transfer are implemented; held-out ATAC scores were near chance (not a method recommendation). Spatial multi-omics and independent donor/animal biological qualification remain pending |
| Independent package, CLI/Python | Installation and invocation on Linux/WSL2 | local Windows, gs150 Linux, and WSL2 CPython 3.12.14 core lock verified; optional WSL2 method/platform stacks remain separate |
| Scientific method routes/version isolation | Actual native runs, recorded versions, adaptations and licenses | Pearson/cosine comparators and pinned Tangram/scVI exploratory routes are implemented; exact cosine completed on frozen M068 animal-13 and animal-12 held-out queries with exact transfer audits. After adding the full-pool sparse Pearson path, cosine and Pearson both completed on the same animal-12 split within 8 GiB. There is no independent identity truth or method recommendation; complementary biologically qualified routes and remaining license/version acceptance are pending |
| Six platform families | Representative real export read and axis/coordinate validation per version | real Visium 1.1.0, Visium HD Space Ranger 4.0.1 developer-format bins and Xenium 1.4.0.6 cell RNA/centroids audited; second existing Xenium 10x HDF5 + cells.csv sample preserves exact 51,372-cell/5,001-RNA axis and centroids plus full panel audit; existing MERFISH Cellpose sample preserves 27,856 × 285 counts/centroids and 194,992 source polygons across seven Z indices with exact ID/WKB audit; MOStA processed H5AD passes generic audit; Allen MERFISH CSV and Kizhakeyil DLBCL CosMx F1_6 and F2_1 cell tables pass source audits (F1_6 excludes 58 expression-only IDs; F2_1 excludes four malformed duplicate IDs/4,832 incomplete rows); exporter version/geometry layers remain limited on some inputs; native Stereo-seq GEF/cell-bin and MERSCOPE exports and additional Xenium layers/versions remain pending |
| Reconstruction/resegmentation | Actual image/molecule processing, retained membership and QC | real HD 2 µm reader→StarDist→Bin2cell chain executes and membership sums pass, but segmentation completeness fails badly (106 units from 330,035 bins, 311,978 unassigned); existing Visium H&E and reused DAPI images now have per-spot overlap diagnostics, and DAPI native image segmentation executes with exploratory ROI review. Independent boundary truth, accepted segmentation quality and qualified biological reconstruction remain pending |
| Benchmark evaluation and plugin SDK | Isolated evaluation, fixed splits, failure/undefined reporting; third-party plugin example | synthetic plugin producer→campaign→separate evaluator passes end to end; on existing GSE126074 SNARE-seq cell-heldout split, cosine and Pearson campaigns completed without evaluator truth, then the separate evaluator scored 2/2 cases on the common held-out ATAC domain (161,236/244,544 features had defined correlation; cosine mean Pearson 0.002834, mean AP 0.016798, mean AUROC 0.501536; Pearson mean Pearson 0.002877, mean AP 0.016790, mean AUROC 0.501554; no identity truth or winner claim); benchmark tools ran through pinned official MCP Python SDK 2.3.0; biological benchmark admission and independent third-party scientific qualification pending |
| MCP and Skill | Protocol invocation and bounded execution checks; usable documented Skill | typed operations/Skill/jobs include root-confined detached benchmark run/evaluator jobs; pinned MCP Python SDK 2.3.0 client validated advertised object `outputSchema` and matching text/`structuredContent`, invoked `benchmark_run` and `benchmark_evaluation`, queried detached process status, and observed both terminal reports; other AI hosts/desktop client UX pending |
| Resource controls/durable execution | Timeout/RAM/disk enforcement and disconnect-independent job evidence | SNARE-seq MCP campaign: 2 truth-free mapping cases completed in 131.35 seconds total (81.83s cosine, 49.51s Pearson), sampled RSS ~0.81 GiB each, ~86.6 MB output each, one CPU enforced. Baseline separate evaluator took 1,217.55 seconds (20.29 min), sampled RSS 417,091,584 bytes; after vectorizing per-feature Pearson/Spearman it took 329.34 seconds (5.49 min), sampled RSS 437,485,568 bytes, a 3.70× throughput improvement with unchanged undefined coverage, MSE/AP/AUROC exactly equal and max absolute correlation delta <2e-14 across both 244,544-feature cases. Both produced ~117 MB outputs, one CPU enforced, under the declared 8 GiB/3,600s limit. Abrupt network-loss/long-training scenarios pending |
| Server scale | Measured 10k × 100k case; method-specific peak RSS/time | constructed sparse decoder/IO verified; scientific methods pending |
| Full release | All preceding requirements verified; clean committed source and audited release artifacts | pending |
