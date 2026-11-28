# SpatialMapKit

**Map spatial cells and spots to distinct observed reference cells, then transfer their paired RNA, ATAC and protein measurements.**

English | [简体中文](README.zh-CN.md)

[Research results](docs/RESEARCH_RESULTS.md) · [User guide](docs/USER_GUIDE.md) · [Method integration](docs/METHOD_DEVELOPER_GUIDE.md) · [Release acceptance](docs/RELEASE_ACCEPTANCE_0.1.0.md)

SpatialMapKit connects platform import, method scores, exact assignment and independent evaluation in one Python toolkit. It keeps the selected reference-cell IDs and original measured values together, so each transferred row can be traced to its source.

Version **0.1.0** was accepted for internal use on **2026-11-23**. The accepted software is tagged `v0.1.0`; the default branch also contains the repository presentation prepared on 2026-11-28.

## What it does

| Capability | Behavior |
|---|---|
| Cell mapping | `cell_unique` assigns one distinct reference cell to each spatial cell. Unused references are allowed. |
| Spot mapping | `spot_capacity` fills declared integer capacities with globally distinct reference cells. Capacity provenance is recorded. |
| Measured-value transfer | RNA, ATAC and protein rows are joined by stable reference IDs, including when assay row orders differ. |
| Method integration | Native score graphs connect external methods to the exact assignment solver and common evaluation interfaces. |
| Platform and image workflows | Named exports from six platform families, Bin2cell reconstruction and image segmentation have documented input and layer scopes. |
| Execution and evaluation | CLI, Python, MCP and Skill interfaces share operations, resource controls, durable jobs and separate evaluators. |

```mermaid
flowchart LR
    A[Spatial export] --> B[Import or reconstruction]
    B --> C[Spatial matching features]
    R[Reference RNA] --> S[Method scores]
    C --> S
    S --> M[Exact unique or capacity assignment]
    M --> T[Transfer selected measured rows by ID]
    P[Paired reference RNA / ATAC / protein] --> T
    T --> E[Independent evaluation]
    H[Held-out spatial measurements] --> E
```

The toolkit supplies the assignment and provenance workflow. Tangram, scVI and Celloc remain attributed methods with [documented adaptations](docs/RESEARCH_RESULTS.md#methods-and-adaptations).

## Research results

Three frozen cases passed their prespecified held-out RNA criteria. The score is the mean per-feature Pearson correlation on the feature axis defined for the method and both random-assignment controls.

| Adapted route | Frozen case | Assignment scale | Evaluated RNA features | Mean Pearson | 95% query/spot bootstrap interval |
|---|---|---|---:|---:|---|
| Tangram + unique decoder | M068 animal-12 MERFISH | 5,787 cells / 14,284 references | 30 / 31 | 0.11717 | [0.07573, 0.13019] |
| scVI latent scores + unique decoder | SCP2176/eSpatial Slide-tags subset | 664 cells / 1,328 references | 3,638 / 7,320 | 0.18203 | [0.16898, 0.19853] |
| Celloc + capacity decoder | DBiT-Plus | 1,991 spots; 9,814 assignments / 73,260 references | 1,867 / 1,942 | 0.013228 | [0.009341, 0.017867] |

Each result exceeded both frozen null 95th percentiles, with empirical upper-tail **p = 0.01** for each control. Celloc's absolute correlation is small. These are case-specific RNA recovery results; their different datasets and feature domains do not form a method ranking or establish cell identity. [Read the thresholds, controls, adaptations and source records.](docs/RESEARCH_RESULTS.md)

The same evaluation workflow also recorded near-chance spatial ATAC recovery and no detectable spatial protein-pattern association in the tested cases. Those findings and the Tangram decoder's effect are included in the [full results](docs/RESEARCH_RESULTS.md#additional-measured-outcomes).

## Engineering evidence

- The final package audited **9,814 assigned reference rows × 10,237 RNA features** against original DBiT-Plus reference values, with exact ID and value agreement.
- Historical Pearson and cosine scale runs completed **10,000 queries × 100,000 references**, using approximately **25.2 GB** sampled peak process-tree RSS. These were synthetic engineering cases.
- Source audits cover named exports from **Visium, Visium HD, Stereo-seq, Xenium, CosMx and MERFISH/MERSCOPE**. See the [version and layer matrix](docs/PLATFORM_SUPPORT_MATRIX.md).
- Clean **Windows Python 3.13 wheel** and **WSL2 Python 3.12 source-distribution** installations passed dependency checks. The release also passed CLI/Python workflows, three official MCP interoperability tests, a direct installed-package MCP workflow and the packaged external-method example.

The [release report](docs/RELEASE_ACCEPTANCE_0.1.0.md) distinguishes final-package checks from historical method and scale evidence.

## Run from source

Download the repository as a ZIP and open its extracted root. The commands below use the pinned Linux/WSL2 Python 3.12 core environment:

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r environments/core-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .

spatialmapkit example demo_cell
spatialmapkit run demo_cell/mapping.json
spatialmapkit evaluate demo_cell/run_pearson/mapping.json \
  --identity-truth demo_cell/identity_truth.json \
  --output demo_cell/identity-evaluation.json
```

This generates six synthetic spatial cells, twelve references and paired RNA/ATAC/protein matrices. Evaluation reads the separate synthetic identity truth after mapping. Use a new output directory for every run.

Try the spot-capacity example in the same environment:

```bash
spatialmapkit example-spot demo_spot
spatialmapkit run demo_spot/mapping.json
```

The three spots have capacities `2, 0, 1`; the result assigns three distinct reference cells. Its ATAC rows are deliberately reordered to demonstrate ID-based transfer.

For Windows, optional method environments, real-data configurations and long jobs, follow [setup and operations](docs/SETUP_AND_OPERATIONS.md) and the [user guide](docs/USER_GUIDE.md). The core demo uses transparent Pearson/cosine comparators; the research routes have separate pinned runtimes.

## Python and MCP

The Python API exposes the same registered operations:

```python
from spatialmapkit import list_methods, inspect_operation, run_operation

methods = list_methods()
inspection = inspect_operation("my_config.json")
result = run_operation("my_config.json")
```

For an MCP client, launch `spatialmapkit serve-mcp --root DATA_ROOT` in the appropriate environment. The service exposes method discovery, inspection, mapping, detached submission and job status within that data root. See [host setup](docs/CODEX_HOST_SETUP.md) and the distributable [SpatialMapKit Skill](skills/spatialmapkit/SKILL.md).

## Repository layout

```text
SpatialMapKit/
├── src/spatialmapkit/     Core, adapters, importers, evaluators, CLI and MCP
├── examples/             Small examples and frozen real-case configurations
├── environments/         Platform- and method-specific dependency locks
├── tests/                Assignment, transfer, workflow and interface checks
├── docs/                 Results, source evidence, guides and adaptation records
└── skills/spatialmapkit/  Agent workflow instructions
```

Large datasets, environments and generated run outputs are stored outside version control. Real-case configurations retain the original project paths; the [user guide](docs/USER_GUIDE.md#4-configure-your-own-data) explains how to use local inputs and new output paths.

## Scope and next research

The accepted 0.1.0 scope contains two case-qualified cell routes and one case-qualified spot route. A second complementary spot route is deferred. Broader biological validation and stronger spatial ATAC/protein recovery require further research. Current platform, provenance and runtime limits are collected in [known limitations](docs/KNOWN_LIMITATIONS.md).

The release artifacts are identified in the [release manifest](docs/RELEASE_MANIFEST_0.1.0.json). Public PyPI distribution has not been performed. This repository currently has no project-wide open-source license; third-party method terms remain separate.
