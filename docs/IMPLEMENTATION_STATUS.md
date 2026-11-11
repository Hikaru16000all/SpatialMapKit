# Implementation evidence and remaining work

Updated 2026-11-11. The full first-release objective is **active and incomplete**. This file records working increments, not a reduced release scope.

## Implemented and exercised

- Independent Git project `D:\SpatialMapKit`, branch `codex/initial-release`. Existing `D:\Benchmarking` files were not modified by this project.
- Dense exact cell assignment and capacity-slot spot assignment, explicit boolean support, infeasibility without fabricated edges, negative-score preservation and original full-reference reconstruction.
- Sparse exact matching over producer-supplied native edges; exhaustive small-graph checks cover signed/zero scores, Hall deficiency and duplicate-edge rejection. Zero-weight encoding refuses loss of score distinctions. The decoder never prunes candidates.
- Strict complete axes and source/adaptation disclosures for developer native-score graph interchange; no model installation or arbitrary shell invocation needed for this import path.
- CLI/Python execution, immutable submitted config, resource preflight, worker-tree sampled RSS/timeout supervisor, retained native scores and original paired RNA/ATAC/protein row transfer by stable IDs.
- Pinned `tangram-sc==1.0.4` native CPU training plus separately disclosed unique decoding. Native local test and actual 20-epoch paired example ran. Status remains experimental, not a validated recommendation.
- Separate identity evaluator and per-feature recovery metrics preserving undefined values/coverage. Tiny paired synthetic example ran locally and on Linux; the reference-comparator synthetic identity check was 6/6. This is not biological accuracy evidence.
- Root-confined stdio MCP tools: initialize/list/call, read-only inspection, explicitly authorized bounded execution/detached submission and supervisor-aware run/job status. Protocol/escape checks pass; broad client compatibility remains pending.
- Detached jobs verify PID, creation time and command; final outcomes are separate from submission. CLI cancellation verifies the same process identity. Memory/timeout monitoring is complemented by sampled disk reserve/output-size checks and a final disk check; supervisor metadata survives failures before worker output creation.
- Developer campaigns use separate truth-free run and evaluator manifests, retain independent failures and enforce a total declared time budget. Group split utility keeps donor/animal/section groups intact; three-way splitting refuses fewer than three groups. Built-in biological benchmark dataset admission and split consumption still require integration.
- Toolkit Skill in `skills/spatialmapkit/SKILL.md`, validated with bundled skill-creator validator. Not installed into global user skills.

## Server evidence

All project writes are under `/data/linzishu/spatialmapkit`. Source is deployed through a Git bundle and checkout, not git clone. Existing home paths are read-only reuse only. Runtime `runtime/core-py312` uses Python 3.12.2 and read-only base site-packages; this development reuse is not a portable isolated release lock. Installation log: `logs/core-environment-v1.log`; actual installed versions: `runtime/core-py312/installed-packages.json`.

Actual core run: `outputs/paired-demo-v1/run_pearson`, completed worker and supervisor records, paired original-value outputs, separate `identity-evaluation.json`. No biological truth or prior sealed test was opened.

Detached Linux execution was submitted through a nohup-wrapped launcher at source commit `66fda54`; the SSH invocation returned submission PID 57614. A subsequent, separate SSH session queried `jobs/paired-detached-v1` and verified final `completed` outcome, worker exit 0, no termination reason, six unique assignments and 68,191 output bytes. Its final process handle was no longer live, consistent with the recorded terminal outcome. Artifacts: `jobs/paired-detached-v1/{job.json,outcome.json,supervisor.log}` and `outputs/paired-detached-v1/run_pearson/resource_usage.json`. This proves execution outlives the submitting SSH invocation; abrupt network-loss and long native-training survival remain separate acceptance scenarios.

Actual sparse decoder/IO scale run at source commit `5c18630`: `outputs/decoder-10k-100k-v1/acceptance.json`.

- 10,000 required spatial cells, complete 100,000-reference axis, 320,000 explicitly constructed candidate edges, 50 features.
- Known unique optimum recovered; 10,000 distinct reference identities and original RNA rows exported.
- Generation plus workflow: 6.1163 seconds. Worker supervisor wall time: 4.8213 seconds; process-tree sampled peak RSS 250,621,952 bytes (0.2-second sampling).
- **Only constructed sparse decoder/IO scale is established.** No native method at this scale, real biological accuracy, dense all-pairs search, or arbitrary sparse graph worst case is certified.

## Required next increments (all remain in scope)

1. Production execution: abrupt network-loss/long-training survival, resumable immutable stage records, stronger enforcement where supported, cancellation/timeout monitoring across environments. Linux detached execution outliving its submitting SSH invocation is verified; local detached execution, cancellation, timeout, stale PID rejection and disk-failure tests exist.
2. Benchmark SDK: qualified dataset/task registries and split consumption, additional direct/auxiliary metrics, common-valid-domain comparison, richer method/resource reports and biological custom-method examples. Truth-free orchestration and separate identity-evaluation campaigns are implemented/tested.
3. Platforms: qualified SpatialData/AnnData ingestion, coordinates/units and membership audits, real representative exports for Visium/HD, Stereo-seq, Xenium, CosMx, MERFISH/MERSCOPE, plus generic input specification. Match export versions, not platform names alone.
4. Reconstruction and resegmentation: pinned Bin2cell for applicable HD data, selected image/molecule backends, preserved source membership, QC, actual end-to-end image/molecule validation. Do not claim reconstructed cells have ground-truth boundaries.
5. Scientific workflows: qualify approximately 2–3 complementary legal, maintained routes per task; source/environment/asset/version locks and native identity/adapter disclosures; paired RNA/ATAC/protein biological cases and resource measurements. Restricted MaxFuse/MARIO are not default integrated dependencies. No silent reversal of older project-specific method exclusions.
6. Release: reproducible isolated environments; Linux/WSL2 installation; MCP client integration; full docs and examples; full requirement audit. Public release/licensing decision remains deferred as agreed.

## Known implementation limits

Memory monitoring is sampled, not a hard kernel limit; thread environment variables are not CPU quotas. Disk reserve/output-size limits are sampled and checked on completion, not filesystem quotas. Sparse and dense optimal assignments may choose different tied optima; no artificial tie perturbation is used. Truth-separation declarations on externally supplied graphs are producer attestations, not a sandbox proof. Synthetic data and graphs demonstrate mechanics, not comparative method quality. The project must not be marked complete until the full requirements ledger is proven.
