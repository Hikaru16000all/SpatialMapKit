# Implementation evidence and remaining work

Updated 2026-11-11. The full first-release objective is **active and incomplete**. This file records working increments, not a reduced release scope.

## Implemented and exercised

- Independent Git project `D:\SpatialMapKit`, branch `codex/initial-release`. Existing `D:\Benchmarking` files were not modified by this project.
- Dense exact cell assignment and capacity-slot spot assignment, explicit boolean support, infeasibility without fabricated edges, negative-score preservation and original full-reference reconstruction.
- Sparse exact matching over producer-supplied native edges; exhaustive small-graph checks cover signed/zero scores, Hall deficiency and duplicate-edge rejection. Zero-weight encoding refuses loss of score distinctions. The decoder never prunes candidates.
- Strict complete axes and source/adaptation disclosures for developer native-score graph interchange; no model installation or arbitrary shell invocation needed for this import path.
- CLI/Python execution, immutable submitted config, resource preflight, worker-tree sampled RSS/timeout supervisor, retained native scores and original paired RNA/ATAC/protein row transfer by stable IDs.
- Pinned `tangram-sc==1.0.4` native CPU training plus separately disclosed unique decoding. Native local test and actual 20-epoch paired example ran. Status remains experimental, not a validated recommendation.
- Experimental `scvi_latent`: pinned native scvi-tools 1.2.1 joint RNA-count representation, project-derived negative squared latent distance, exact unique cell decoding and retained native model/latent axes. Actual two-epoch CPU synthetic workflow checks reordered paired-protein observed-value transfer. This is RNA-anchored transfer, not ATAC/protein-input integration or biological qualification. See `docs/SCVI_LATENT_ADAPTATION.md`; Linux runtime qualification remains pending.
- Separate identity evaluator and per-feature recovery metrics preserving undefined values/coverage. Tiny paired synthetic example ran locally and on Linux; the reference-comparator synthetic identity check was 6/6. This is not biological accuracy evidence.
- Root-confined stdio MCP tools: initialize/list/call, read-only inspection, explicitly authorized bounded execution/detached submission and supervisor-aware run/job status. Protocol/escape checks pass; broad client compatibility remains pending.
- Detached jobs verify PID, creation time and command; final outcomes are separate from submission. CLI cancellation verifies the same process identity. Memory/timeout monitoring is complemented by sampled disk reserve/output-size checks and a final disk check; supervisor metadata survives failures before worker output creation.
- Developer campaigns use separate truth-free run and evaluator manifests, retain independent failures and enforce a total declared time budget. Group split utility keeps donor/animal/section groups intact; three-way splitting refuses fewer than three groups. Built-in biological benchmark dataset admission and split consumption still require integration.
- Toolkit Skill in `skills/spatialmapkit/SKILL.md`, validated with bundled skill-creator validator. Not installed into global user skills.
- Versioned platform ingestion and source-value audits are implemented. Real Space Ranger 1.1.0 mouse-brain input passed Windows and Linux: 2,702 spots × 32,285 original feature IDs, exact counts/barcode order/positions, images/shapes and saved Zarr. See `docs/PLATFORM_INGESTION.md`.
- Real Xenium prototype breast Sample 2 `xenium-1.4.0.6`: all 142,272 cells × 288 RNA features imported on Linux with source cell/nucleus polygons; images/transcripts/raster loading deliberately excluded. A metadata-only complete-ID adapter fixes the missing native table target in v2; v2 completed at 21.89 s / 959,078,400-byte sampled tree RSS / one CPU. Independent v2 audit passed every original RNA value, cell ID, centroid, cell/nucleus polygon vertex/ID, pixel transform and saved table link. The 65 invalid source cell polygons and 57 invalid source nucleus polygons remain unchanged and disclosed. See `docs/PLATFORM_INGESTION.md` and `docs/XENIUM_ADAPTATION.md`. Biological/reference-pairing qualification remains pending.
- Native Bin2cell 0.3.5 mask/label insertion and aggregation preserve all bin membership/background accounting and raw-bin sums. A 24-bin example ran on Windows and Linux: 22 assigned bins, two background bins, six cells. This is not a real HD qualification. See `docs/BIN2CELL_ADAPTATION.md`.
- Native StarDist 0.9.2 / CSBDeep 0.8.2 / TensorFlow CPU 2.18.0 image stage, fixed v0.1 model assets and offline preparation are implemented. The real hires image ran but failed visual QC; technical completion is separate from scientific acceptance. See `docs/IMAGE_SEGMENTATION.md`.
- Fixed typed operations share durable jobs and MCP inspection/submission; all declared paths, including native reader overrides/model bundles, are confined. Optional `visual_review.json` is returned separately from execution state. Local package validation: 49 tests passed, plus associated review tests and Skill validation after the extension. Real native-image execution is separate evidence, not a mocked test.

## Server evidence

All project writes are under `/data/linzishu/spatialmapkit`. Source is deployed through a Git bundle and checkout, not git clone. Existing home paths are read-only reuse only. Runtime `runtime/core-py312` uses Python 3.12.2 and read-only base site-packages; this development reuse is not a portable isolated release lock. Installation log: `logs/core-environment-v1.log`; actual installed versions: `runtime/core-py312/installed-packages.json`.

Actual core run: `outputs/paired-demo-v1/run_pearson`, completed worker and supervisor records, paired original-value outputs, separate `identity-evaluation.json`. No biological truth or prior sealed test was opened.

Platform runtime: `runtime/platform-py312-v3`, successful preparation log `logs/platform-environment-v6.log`, installed package list retained. Compatibility pins include NumPy 2.0.2, AnnData 0.12.16, Scanpy 1.12.1, SpatialData 0.8.0, IO 0.7.1, Dask/Distributed 2026.6.0, xarray 2025.6.1, Zarr 3.2.1 and compatible Arrow/geospatial wheels. Earlier failed preparation logs remain. This inherited development environment is not yet a clean portable transitive lock.

Linux Visium result: `outputs/visium_coronal_linux_v1`, original-file audit `source_audit.json`, exit 0, worker wall 31.01 s, sampled peak RSS 807,747,584 bytes and one CPU. Source/staged assets are under `data/visium_mouse_coronal`. No physical pixel calibration or independent biological truth is claimed.

Segmentation runtime: `runtime/segmentation-py312-v1`, successful log `logs/segmentation-environment-v1.log`, installed package list retained. Its NumPy 1.26.4 / SciPy 1.13.1 and headless OpenCV 4.10 stack is separate from the platform runtime. Use `scripts/run_runtime.sh` to redirect framework caches/config/model writes into the authorized project root.

Image stage: first direct download `outputs/visium_hires_stardist_v1` timed out at 600 s without inference success. Fixed offline model bundle `cache/model_bundles/stardist_he_v01` allowed `jobs/visium-hires-stardist-v2` to finish: worker wall 75.30 s, sampled peak RSS 1,282,424,832 bytes, one CPU, 588 objects on 3,842,000 pixels. **Visual QC failed:** most objects follow external fiducials while tissue nuclei are missed. The native labels remain unchanged; `visual_review.json` records the negative finding. Local inspected figure: `outputs/segmentation_preview_linux_v1.png`. No post-hoc threshold tuning or cleanup was used.

Linux native reconstruction: `jobs/reconstruction-demo-linux-v1`, completed outcome and `outputs/reconstruction-demo-linux-v1/reconstructed`; the 24-bin count/membership/background checks passed. Real HD image/bin registration is still pending.

Detached Linux execution was submitted through a nohup-wrapped launcher at source commit `66fda54`; the SSH invocation returned submission PID 57614. A subsequent, separate SSH session queried `jobs/paired-detached-v1` and verified final `completed` outcome, worker exit 0, no termination reason, six unique assignments and 68,191 output bytes. Its final process handle was no longer live, consistent with the recorded terminal outcome. Artifacts: `jobs/paired-detached-v1/{job.json,outcome.json,supervisor.log}` and `outputs/paired-detached-v1/run_pearson/resource_usage.json`. This proves execution outlives the submitting SSH invocation; abrupt network-loss and long native-training survival remain separate acceptance scenarios.

Actual sparse decoder/IO scale run at source commit `5c18630`: `outputs/decoder-10k-100k-v1/acceptance.json`.

- 10,000 required spatial cells, complete 100,000-reference axis, 320,000 explicitly constructed candidate edges, 50 features.
- Known unique optimum recovered; 10,000 distinct reference identities and original RNA rows exported.
- Generation plus workflow: 6.1163 seconds. Worker supervisor wall time: 4.8213 seconds; process-tree sampled peak RSS 250,621,952 bytes (0.2-second sampling).
- **Only constructed sparse decoder/IO scale is established.** No native method at this scale, real biological accuracy, dense all-pairs search, or arbitrary sparse graph worst case is certified.

## Latest full-resolution validation (terminal)

Full-resolution validation at source commit `7b550cb` finished: job `jobs/visium-fullres-stardist-v1` (former supervisor PID 5027), output `outputs/visium_fullres_stardist_v1`. Native result: 8,999 objects on the original 132,748,287-pixel TIFF; worker exit 0, wall 555.41 s, sampled peak RSS 3,108,298,752 bytes and four enforced CPUs. Limits were 12 GiB / 1,800 s / 4 GiB output. This is not an HD dataset.

Overview and fixed central 1,000×1,000-pixel ROI were inspected. Tissue nuclear structures are outlined without obvious global offset, but many smaller visible structures remain unlabelled and some background objects persist. `visual_review.json` records **partial**, no ground truth/accuracy estimate, no retuning or label cleanup. Local artifacts: `outputs/preview_overview.png` and `outputs/preview_central_roi.png`. This establishes native full-resolution execution, not formal segmentation quality. No known live project job remains from this increment; query job metadata/processes before any subsequent execution rather than reusing historical PIDs.

## Required next increments (all remain in scope)

1. Production execution: abrupt network-loss/long-training survival, resumable immutable stage records, stronger enforcement where supported, cancellation/timeout monitoring across environments. Linux detached execution outliving its submitting SSH invocation is verified; local detached execution, cancellation, timeout, stale PID rejection and disk-failure tests exist.
2. Benchmark SDK: qualified dataset/task registries and split consumption, additional direct/auxiliary metrics, common-valid-domain comparison, richer method/resource reports and biological custom-method examples. Truth-free orchestration and separate identity-evaluation campaigns are implemented/tested.
3. Platforms: real Visium counts/positions and Xenium cell counts/centroids have original-file audits. Qualify real HD, Stereo-seq, CosMx and MERFISH/MERSCOPE exports, expand Xenium layers/versions, physical calibration and membership evidence. Match export versions, not platform names alone.
4. Reconstruction/resegmentation: full-resolution image execution is verified with partial visual QC. Qualify actual HD reconstruction, molecule/image registration and needed molecule backends; obtain appropriate independent quality evidence before recommending segmentation. Preserve failed/partial QC; reconstructed cells are not ground-truth boundaries.
5. Scientific workflows: qualify approximately 2–3 complementary legal, maintained routes per task; source/environment/asset/version locks and native identity/adapter disclosures; paired RNA/ATAC/protein biological cases and resource measurements. Restricted MaxFuse/MARIO are not default integrated dependencies. No silent reversal of older project-specific method exclusions.
6. Release: reproducible isolated environments; Linux/WSL2 installation; MCP client integration; full docs and examples; full requirement audit. Public release/licensing decision remains deferred as agreed.

## Known implementation limits

Memory monitoring is sampled, not a hard kernel limit. Worker CPU affinity is enforced where supported and reported; numerical thread variables alone are not CPU quotas. Disk reserve/output-size limits are sampled and checked on completion, not filesystem quotas. Sparse/dense tied optima can differ; no artificial score perturbation is used. External score-graph truth declarations are producer attestations, not a sandbox proof. Synthetic examples demonstrate mechanics, not comparative quality. Full first-release completion remains unproven.
