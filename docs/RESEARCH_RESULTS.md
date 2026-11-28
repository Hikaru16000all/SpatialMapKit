# SpatialMapKit research results

This report presents the measured outcomes behind the internally accepted 0.1.0 release. Prepared on 2026-11-28 from the existing frozen result records; no new mapping, training or scientific evaluation was run for this presentation.

## Contribution

SpatialMapKit implements a common workflow for selecting distinct observed reference cells, satisfying declared spot capacities, transferring their original paired measurements and evaluating the result against separately held spatial measurements. The contribution is the integrated assignment, data-provenance and evaluation system. The connected biological methods retain their own attribution and documented adaptations.

The accepted scope contains two case-qualified `cell_unique` RNA routes and one case-qualified `spot_capacity` RNA route. [Release decision](RELEASE_ACCEPTANCE_0.1.0.md)

## Held-out RNA recovery

Matching genes and evaluator-only genes were separated before mapping. Each qualification compares the method with 99 full-reference uniform assignments and 99 permutations of its selected reference cells. Scores use the features defined for the method and every replicate of both controls. All three cases also report 999 query/spot-row bootstrap replicates.

| Route and case | Queries / complete reference pool | Common-defined / held-out genes | Mean Pearson | Uniform-assignment q95 | Selected-reference permutation q95 | Empirical p, each control | Bootstrap 95% interval |
|---|---|---:|---:|---:|---:|---:|---|
| Tangram + unique decoder; M068 animal-12 | 5,787 cells / 14,284 | 30 / 31 (96.77%) | 0.11717 | 0.00472 | 0.00366 | 0.01 | [0.07573, 0.13019] |
| scVI latent scores + unique decoder; strict SCP2176/eSpatial Slide-tags split | 664 cells / 1,328 | 3,638 / 7,320 (49.70%) | 0.18203 | 0.01153 | 0.00826 | 0.01 | [0.16898, 0.19853] |
| Adapted Celloc + capacity decoder; DBiT-Plus | 1,991 spots / 73,260; 9,814 capacity slots | 1,867 / 1,942 (96.14%) | 0.013228 | -0.003520 | -0.002405 | 0.01 | [0.009341, 0.017867] |

Each route passed its frozen case-specific rule. Tangram required mean Pearson at least 0.05, at least 25 of 31 common-defined genes, a score above both null q95 values and p ≤ 0.05. scVI required separation from both nulls, p ≤ 0.05 and a bootstrap lower bound above both q95 values. Celloc applied the same separation and bootstrap conditions, with at least 25 common-defined genes and at least 80% feature coverage. The criteria were not harmonized after seeing the scores.

These findings establish recovery of held-out RNA in the named cases. Celloc's absolute correlation is small despite passing its relative-effect criterion. Different samples, feature domains and qualification rules preclude a pooled ranking. The bootstrap intervals describe row-sampling uncertainty within each fixed sample and split; the 0.01 p value is the minimum resolvable with 99 random replicates.

Source records:

- [M068 Tangram results](M068_ANIMAL12_TANGRAM_FEATURE_HOLDOUT_RESULTS_20261117.md), [frozen M068 design](M068_TANGRAM_FEATURE_HOLDOUT_DESIGN_20261117.md) and [cell-route qualification](CELL_UNIQUE_ROUTE_QUALIFICATION_20261118.md).
- [scVI strict-run results and adaptation](SCVI_LATENT_ADAPTATION.md#strict-slide-tags-run-3-2026-11-17) and [Slide-tags design](SLIDETAGS_EVALUATION_DESIGN.md). The upstream processing and selection of the redistributed 1,992-cell matrix remain incompletely traced; qualification applies to that export.
- [Celloc adaptation and result records](CELLOC_ADAPTATION.md), [DBiT-Plus capacity source](DBITPLUS_SPOT_CAPACITY.md) and [frozen qualification rules and outcomes](METHOD_SELECTION.md#frozen-qualification-rule-for-the-two-dbit-plus-candidates).

## Additional measured outcomes

| Experiment | Result | Interpretation |
|---|---|---|
| Slide-tags spatial ATAC, adapted scVI | 664 query cells, 53,401 source peaks; mean AUROC 0.51317 | Near-chance recovery on this fixed split. Original-value transfer passed its separate audit. [Record](SCVI_LATENT_ADAPTATION.md#strict-slide-tags-run-3-2026-11-17) |
| A02677B5 spatial protein, Pearson | 10,000-cell subquery; 37 targets; 82 supported spatial bins. Median Spearman 0.04265; permutation q95 0.04625; p = 0.08 | No detected spatial protein-pattern association under the frozen permutation test. [Record](A02677B5_PROTEIN_PATTERN_RESULTS_20261114.md#selected-reference-permutation-null-evaluation-2026-11-18) |
| A02677B5 spatial protein, adapted Tangram | Same subquery and panel. Median Spearman -0.00243; permutation q95 0.04055; p = 0.50 | No detected association under that test. [Record](A02677B5_PROTEIN_PATTERN_RESULTS_20261114.md#selected-reference-permutation-null-evaluation-2026-11-18) |
| Tangram on the independent Slide-tags case | Mean Pearson -0.01886 on 3,574 common-defined held-out genes; p = 1.00 for both controls | The M068 qualification does not extend to this case. [Record](CELL_UNIQUE_ROUTE_QUALIFICATION_20261118.md) |
| M068 native Tangram soft projection versus unique decoding | Mean Pearson on the same 30 genes: 0.22930 for soft projection, 0.11717 for unique decoding | Enforcing one distinct reference per query changed the output semantics and reduced expression recovery in this case. The soft projection aggregates weighted reference measurements. [Record](M068_ANIMAL12_TANGRAM_FEATURE_HOLDOUT_RESULTS_20261117.md#native-soft-projection-and-unique-decoder-effect) |

The spatial protein subquery covers 10,000 of 208,332 source units (4.80%). Its result does not describe the whole chip. All 37 evaluated reagents have barcode-and-clone links, while full-panel equivalence and assay calibration remain unresolved. None of these modality scores establishes the true biological identity of a selected cross-sample reference cell.

Two controls help interpret near-chance ATAC scores. On the strict Slide-tags split, the **Pearson comparator** achieved mean AUROC 0.51362, above the full-pool and selected-reference null 95th percentiles of 0.50122 and 0.50148. The observed advantage was small. The scVI value in the table comes from a separate run. Across the three GSE205055 sections (P21 primary, P21 replicate 2 and P22), Pearson and cosine each assigned one reference cell per 20 µm spatial unit. Mean peak-wise RNA-guided ATAC correlations were close to zero, and detection AUROCs were close to 0.5. These sections test a cross-stage reference on potentially mixed units. [Slide-tags controls](SLIDETAGS_EVALUATION_DESIGN.md) · [GSE205055 section results](SPATIAL_RNA_ATAC_TRANSFER.md)

The methodological review assesses the input, adaptation and reproducibility claims of 0.1.0. The next release plan covers type-specific reference resampling, image- and RNA-based spot capacities, and independent tests of RNA, ATAC and protein recovery. [Review (中文)](METHODOLOGY_REVIEW.zh-CN.md) · [Project completion plan (中文)](VALIDATION_PRIORITIES.zh-CN.md)

## Engineering results

| Component | Observed evidence | Source |
|---|---|---|
| Exact capacity assignment and transfer | DBiT-Plus: all 9,814 slots filled with distinct references; final-package audit matched 9,814 × 10,237 transferred RNA values by stable cell and feature IDs. | [Release acceptance](RELEASE_ACCEPTANCE_0.1.0.md#existing-real-result-workflows) |
| Technical scale | Historical synthetic 10,000-query × 100,000-reference case. Pearson: approximately 1,416 s and 25.23 GB sampled peak tree RSS; cosine: 2,747 s and 25.25 GB. Both recovered 10,000/10,000 planted identities. | [Implementation history](IMPLEMENTATION_HISTORY.md) |
| Real Celloc resources | Producer: 42,160 s and 182,199,721,984-byte sampled peak tree RSS. Subsequent exact mapping: 887.06 s and 172,289,798,144-byte peak. | [Celloc record](CELLOC_ADAPTATION.md) |
| Platform imports | Source-value, ID and supported geometry/image audits for named exports from six platform families. | [Version and layer matrix](PLATFORM_SUPPORT_MATRIX.md) |
| Bin2cell reconstruction | SPATCH tile retained all 62,539 bins: 8,320 assigned to 895 nuclear regions and 54,219 unassigned. | [Platform matrix](PLATFORM_SUPPORT_MATRIX.md), [Bin2cell record](BIN2CELL_ADAPTATION.md) |
| Installation | Windows CPython 3.13.3 wheel and WSL2 CPython 3.12.16 sdist installed with their core dependency locks; dependency checks passed. | [Release acceptance](RELEASE_ACCEPTANCE_0.1.0.md#package-and-installation-checks) |
| Interfaces and developer handoff | Three official MCP interoperability tests passed; installed-package MCP discovered 12 tools and completed the spot fixture. The sdist's external score producer completed six synthetic unique assignments through the installed package. | [Release acceptance](RELEASE_ACCEPTANCE_0.1.0.md) |

Scale timings are historical synthetic evidence, while the Celloc figures describe one real frozen run. They are separate measurements with different inputs and method costs. Memory figures are sampled process-tree RSS, not guaranteed peaks for future workloads.

## Methods and adaptations

| Route | Integration | Adaptation record |
|---|---|---|
| Tangram 1.0.4 | Native method scores followed by SpatialMapKit's exact unique assignment. | [Tangram](TANGRAM_ADAPTATION.md) |
| scvi-tools 1.2.1 | Joint RNA representation, project latent-distance scores and exact unique assignment. | [scVI](SCVI_LATENT_ADAPTATION.md) |
| Celloc, pinned source | Native producer integrated through a score graph and exact capacity assignment, with disclosed source and adapter changes. | [Celloc](CELLOC_ADAPTATION.md) |
| Pearson and cosine | Transparent score comparators used in examples and engineering checks. | [Comparator implementation](SPARSE_COMPARATORS.md) |

SWOT's frozen 24-hour attempt timed out without a score graph; SIMO was not run. Polyomino failed its frozen bootstrap-bound criterion. These outcomes remain in [method selection](METHOD_SELECTION.md); the second complementary spot route is deferred beyond 0.1.0.

## Reproduction and access

Start with the [small synthetic examples](USER_GUIDE.md#3-try-the-bundled-examples), then use the [real-data guide](USER_GUIDE.md#4-configure-your-own-data) and committed configurations under [`examples/benchmark/`](../examples/benchmark/). The [setup guide](SETUP_AND_OPERATIONS.md) identifies the separate core, platform and method environments. Real-case configurations retain project-specific paths and require the corresponding source data and pinned external method assets.

The accepted software source is tagged `v0.1.0`. Its original wheel and source distribution are identified in the [release manifest](RELEASE_MANIFEST_0.1.0.json). This repository contains source, configurations and evidence documents; large biological datasets, generated predictions and raw run reports remain outside Git. Each result document records the retained report locations. The repository alone is therefore sufficient for the bundled synthetic examples, but not a self-contained archive of every biological experiment.
