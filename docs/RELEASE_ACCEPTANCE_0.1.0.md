# SpatialMapKit 0.1.0 Internal Release Acceptance

**Decision: accepted for internal use on 2026-11-23.** This report records the revised release scope, clean installation checks, interface checks and representative use of the final package. It does not expand scientific method qualifications.

## Accepted scope

The 0.1.0 release provides two case-bounded `cell_unique` measured-RNA routes, Tangram on the named M068 case and adapted scVI on the frozen Slide-tags case, plus one case-qualified `spot_capacity` route, adapted Celloc on the frozen DBiT-Plus case. The second complementary spot route remains a post-0.1.0 research item. Existing thresholds, results and qualification limits are unchanged.

The release includes the six platform families and their documented input limits, reconstruction and resegmentation workflows, paired RNA/ATAC/protein transfer, separate evaluation, CLI, Python API, MCP operations and the SpatialMapKit Skill. These statements are bounded by the evidence in the [acceptance matrix](ACCEPTANCE_MATRIX_20261118.md), [method selection](METHOD_SELECTION.md), [platform support matrix](PLATFORM_SUPPORT_MATRIX.md) and [known limitations](KNOWN_LIMITATIONS.md).

## Package and installation checks

The source commit identified by `v0.1.0` was built with the command and artifact names in [`RELEASE_MANIFEST_0.1.0.json`](RELEASE_MANIFEST_0.1.0.json), under `E:\SpatialMapKit\acceptance\release-0.1.0-candidate\dist-v0.1.0\`. The wheel and sdist both declare version `0.1.0`. Archive inspection confirmed the user and developer guides, platform and method locks, examples, adapters, Skill, acceptance report and release manifest are present in the source distribution. Neither distribution includes `data/`, `outputs/`, `runtime/` or `jobs/` research contents.

The Windows CPython 3.13.3 environment installed the wheel after syncing `environments/core-win-py313.lock`. The installed CLI printed its help and `uv pip check` found all 24 packages compatible. The Linux WSL2 CPython 3.12.16 environment installed the sdist after syncing `environments/core-linux-py312.lock`; `uv pip check` passed all 15 packages. The WSL2 package import resolved to the installed `site-packages/spatialmapkit` directory and reported version `0.1.0`.

The official MCP client lock installed MCP SDK 2.3.0 and pytest into the WSL2 acceptance environment. All three checks in `tests/test_mcp_interop.py` passed. They cover tool discovery, Python/CLI/MCP parity, exact spot capacities including a zero-capacity spot, distinct reference assignment, paired original-value transfer, validation failures and MCP path confinement. The test subprocess points at the matching source checkout; installed CLI and Python package resolution were checked separately.

The final installed WSL2 package was also started as an MCP stdio server and called through the official MCP SDK. The client discovered 12 tools, listed methods, inspected the 3 × 12 spot fixture, completed a three-assignment mapping and verified terminal job status. The mapping reported `truth_read=false`.

## Packaged developer workflow

The final sdist's `examples/method_plugin/native_score_graph.py` was extracted from the built archive and run against the bundled synthetic H5ADs, using the installed WSL2 runtime. The installed CLI imported the resulting score graph, completed six unique cell assignments and evaluated them against the separate synthetic identity truth. The assignment stage reported `truth_read=false`; the evaluator reported 6/6 valid identities and accuracy 1.0. This confirms the developer handoff and evaluator separation on a synthetic example only. It does not qualify any biological method.

## Existing real-result workflows

The final wheel was installed in the project-owned gs150 core release environment and reported version `0.1.0`. The package read existing mapping artifacts only; it did not rerun mapping producers or training.

- The DBiT-Plus Celloc result passed `audit-mapping-transfer` for 9,814 assigned references across the complete 10,237-feature RNA reference axis. All transferred values matched the original reference rows, with complete reference and feature ID alignment. The audit report is under `/data/linzishu/spatialmapkit/runtime/release-0.1.0-final/celloc-transfer-audit.json`.
- The M068 label evaluator scored all three existing Pearson, Cosine and Tangram runs. It reported `evaluated=3`, `unscored=0` and `truth_read=evaluator_only`. The report is under `/data/linzishu/spatialmapkit/outputs/m068_animal12_three_method_label_eval_release_0_1_0/`.
- The DBiT-Plus held-out RNA evaluator scored Pearson, Cosine and adapted Celloc from existing frozen mappings. It reported `evaluated=3`, `unscored=0` and `truth_read=evaluator_only`. The supervised job reached a verified terminal completion. Its report is under `/data/linzishu/spatialmapkit/outputs/dbitplus_spot_rna_holdout_celloc_pca_retry1/evaluation_release_0_1_0/`.

The added Celloc evaluation confirms the installed workflow can consume its existing mapping and evaluator-only truth. It does not replace the frozen null and bootstrap reports that established case qualification. The additional M068 categorical-label results likewise do not measure cell identity or replace held-out-RNA evidence.

## Release boundary and follow-up

The internal release is complete under the revised requirement of one qualified spot route. SWOT's timed-out attempt produced no scientific result, SIMO was not run, and neither outcome changes the Celloc qualification. The second spot route remains a separate research objective. Public PyPI upload and public repository release are outside this internal release.

The `v0.1.0` tag points to the verified source commit used to build the final wheel and sdist. Exact package files are retained in the linked release acceptance directory; this report and the tag provide the source-to-artifact trace.
