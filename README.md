# SpatialMapKit

**Map measured reference-cell profiles onto spatial data, then trace every inferred assignment and transferred measurement to its source cell.**

[简体中文](README.zh-CN.md)

## The analysis this project supports

You have an RNA matrix measured in tissue and an RNA reference from dissociated single cells. You want to ask which reference cell best matches each measured spatial cell. If the reference cells also have paired ATAC or protein measurements, you can associate those measurements with the spatial locations selected by the RNA mapping.

SpatialMapKit connects these steps: prepare an eligible spatial input, score spatial-to-reference matches, assign distinct observed reference cells, transfer their original paired assay rows by cell ID, and evaluate predictions against separately held-out spatial measurements.

The spatial-to-reference relationship is computationally inferred. A transferred ATAC or protein row contains measurements taken from the selected reference cell and inherits its inferred spatial association. It is not a measurement taken directly from the tissue.

## Inputs and outputs

```mermaid
flowchart LR
    A[Spatial RNA<br/>cells or spots] --> M[SpatialMapKit]
    B[Reference RNA<br/>stable cell IDs] --> M
    C[Optional paired reference<br/>ATAC / protein] --> M
    M --> D[Assignment table<br/>spatial ID → reference ID]
    M --> E[Selected measured rows<br/>with spatial ID and coordinates]
    F[Separately measured<br/>held-out spatial values] --> G[Independent evaluation]
    D --> G
    E --> G
```

| You provide | SpatialMapKit produces |
|---|---|
| Spatial RNA with one row per measured spatial unit and stable feature IDs | One assignment per required spatial cell, or one assignment per declared spot-capacity slot |
| Reference RNA with one row per observed reference cell and stable cell IDs | `mapping.json` linking each `spatial_id` to a selected `reference_id` and recording the method score |
| Optional ATAC or protein matrices measured on the same reference cells | H5AD matrices containing the selected original assay rows, annotated with their spatial and reference IDs |
| Optional, separate spatial truth | An evaluation report with metrics and coverage for that declared truth |

The method score ranks supported candidates; it is not a calibrated probability that an assignment is correct. Transfer preserves original values and their feature IDs.

## Choose the spatial unit

**Use cell mapping** for a cell-resolved assay such as MERFISH or Xenium, or for cells reconstructed from a qualified Visium HD workflow. Each spatial cell receives one distinct reference cell. For example, the included six-cell tutorial makes six assignments from a pool of twelve references.

**Use spot mapping** when one spatial observation may contain several cells. Each spot needs a nonnegative integer capacity from a documented source, such as a registered cell count. A spot with capacity zero receives no assignment. The included spot tutorial uses capacities 2, 0 and 1, so three distinct reference cells fill the three slots.

Both tasks require enough eligible reference cells and RNA features shared by spatial and reference data. Optional paired assays must identify the same reference cells as the RNA reference. Row order may differ because transfer joins by cell ID. See the [data preparation and input requirements](docs/USER_GUIDE.md#4-configure-your-own-data).

## Try a complete example

Install the pinned Linux/WSL2 Python 3.12 core environment:

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r environments/core-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
```

Run and evaluate the six-cell example:

```bash
spatialmapkit example demo_cell
spatialmapkit run demo_cell/mapping.json
spatialmapkit evaluate demo_cell/run_pearson/mapping.json \
  --identity-truth demo_cell/identity_truth.json \
  --output demo_cell/identity-evaluation.json
```

The example creates six spatial cells, twelve reference cells and paired RNA/ATAC/protein matrices. Evaluation reads the generated identity truth only after mapping, to teach the distinction between assignment and evaluation.

To run a spot-capacity example, use `spatialmapkit example-spot demo_spot` followed by `spatialmapkit run demo_spot/mapping.json`. The generated result contains three assignments, uses three distinct references, and leaves the capacity-zero spot empty. The [step-by-step tutorial](docs/USER_GUIDE.md#3-try-the-bundled-examples) shows how to inspect these outputs.

These fixtures are synthetic and demonstrate software behavior. To adapt the workflow to a study, start at [prepare your own data](docs/USER_GUIDE.md#4-configure-your-own-data). For vendor-export ingestion, use the [platform support matrix](docs/PLATFORM_SUPPORT_MATRIX.md).

## What has been demonstrated

In three named frozen cases, Tangram, adapted scVI and adapted Celloc each exceeded their prespecified random-assignment controls for held-out RNA recovery. The experiments cover M068 MERFISH cells, a Slide-tags subset and DBiT-Plus spots. Their datasets and feature domains differ, so their scores do not form a cross-study ranking. Separately measured spatial ATAC was near chance in the tested Slide-tags case, and the tested protein analysis found no detectable spatial-pattern association.

The software ties a mapping to distinct observed reference IDs, transfers paired values by ID, and keeps evaluation truth out of the assignment input. Its [research-results report](docs/RESEARCH_RESULTS.md) describes the experiments, thresholds, source evidence and limits.

## Find your next step

- [Run and understand the tutorials](docs/USER_GUIDE.md)
- [Prepare an AnnData dataset and configure a real run](docs/USER_GUIDE.md#4-configure-your-own-data)
- [Check supported export versions and input layers](docs/PLATFORM_SUPPORT_MATRIX.md)
- [Review route qualifications and methods](docs/RESEARCH_RESULTS.md#methods-and-adaptations)
- [Integrate an external method](docs/METHOD_DEVELOPER_GUIDE.md)
- [Set up Windows, MCP or optional runtimes](docs/SETUP_AND_OPERATIONS.md)

Version 0.1.0 completed internal release acceptance on 2026-11-23. A second complementary spot route is a later research objective. The project has no repository-wide open-source license; the release and third-party method terms are described in the [acceptance report](docs/RELEASE_ACCEPTANCE_0.1.0.md).
