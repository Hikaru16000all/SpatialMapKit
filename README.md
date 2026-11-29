# SpatialMapKit

**Map measured reference-cell profiles onto spatial data, then trace every inferred assignment and transferred measurement to its source cell.**

[简体中文](README.zh-CN.md)

**New here?** Start with the [Furo guide](docs/site/index.md), then run the [real Visium brain capacity and mapping tutorial](docs/site/first_real_slice.ipynb) and its [held-out RNA evaluation](docs/site/heldout_rna_evaluation.ipynb). Tagged release builds package the generated HTML documentation as a downloadable artifact in [GitHub Actions](https://github.com/Hikaru16000all/SpatialMapKit/actions).

See the [0.2.0 development completion status](docs/site/completion_status.md) for delivered capabilities, open evidence and release gates.

## The analysis this project supports

You have an RNA matrix measured in tissue and an RNA reference from dissociated single cells. You want to ask which reference cell best matches each measured spatial cell. If the reference cells also have paired ATAC or protein measurements, you can associate those measurements with the spatial locations selected by the RNA mapping.

SpatialMapKit connects these steps: prepare an eligible spatial input, score spatial-to-reference matches, assign reference profiles to cells or declared spot slots, transfer the selected cells' measured paired assay rows by cell ID, and evaluate predictions against separately held-out spatial measurements. CytoSPACE can sample rare cell types with replacement. Its output records a unique assignment-instance ID and the original reference-cell ID, which may recur.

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
| Reference RNA with one row per observed reference cell and stable cell IDs | `mapping.json` linking each spatial unit to a selected reference ID and recording the method score; CytoSPACE also records the sampled instance ID |
| Optional ATAC or protein matrices measured on the same reference cells | H5AD matrices containing the selected original assay rows, annotated with their spatial and reference IDs |
| Optional, separate spatial truth | An evaluation report with metrics and coverage for that declared truth |

The method score ranks supported candidates; it is not a calibrated probability that an assignment is correct. Transfer preserves original values and their feature IDs.

## Choose the spatial unit

**Use cell mapping** for a cell-resolved assay such as MERFISH or Xenium, or for cells reconstructed from a qualified Visium HD workflow. Each spatial cell receives one distinct reference cell. For example, the included six-cell tutorial makes six assignments from a pool of twelve references.

**Use spot mapping** when one spatial observation may contain several cells. Each spot needs a nonnegative integer capacity from a documented source, such as a registered cell count. A spot with capacity zero receives no assignment. The included spot tutorial uses capacities 2, 0 and 1, so three distinct references fill the slots. CytoSPACE can sample a rare cell type more often than the reference contains cells of that type; repeated draws retain separate instance IDs and point back to the same measured source row.

For `cell_unique`, the reference pool must contain at least as many cells as query cells. Other spot routes also require enough unique references. CytoSPACE instead records one assignment instance per requested slot and may draw the same source cell more than once within a rare cell type. Check reference composition with independent annotations where available. If your endpoint is the proportion of each cell type in a spot, choose a method that estimates proportions and evaluate it against composition measurements. [Task selection](docs/USER_GUIDE.md#2-choose-the-task)

The RNA inputs need shared gene IDs and finite, nonnegative measurements in `X`. The scVI adapter also needs integer counts. Optional ATAC or protein assays join to reference RNA by cell ID and may have a different row order. [Prepare your own inputs](docs/USER_GUIDE.md#4-configure-your-own-data)

## Try a complete example

From the repository root on Linux or WSL2, install the [Python 3.12 core lock](environments/core-linux-py312.lock). This is the only environment needed for the tutorial. Tangram and scVI each have a separate optional runtime. [Full installation instructions](docs/SETUP_AND_OPERATIONS.md#run-from-source)

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r environments/core-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
```

Run and evaluate the six-cell example:

```bash
spatialmapkit example demo_cell
spatialmapkit inspect demo_cell/mapping.json
spatialmapkit run demo_cell/mapping.json
spatialmapkit evaluate demo_cell/run_pearson/mapping.json \
  --identity-truth demo_cell/identity_truth.json \
  --output demo_cell/identity-evaluation.json
```

The example creates six spatial cells, twelve reference cells and paired RNA/ATAC/protein matrices. Evaluation reads the generated identity truth only after mapping, to teach the distinction between assignment and evaluation.

To run a spot-capacity example, use `spatialmapkit example-spot demo_spot` followed by `spatialmapkit run demo_spot/mapping.json`. The generated result contains three assignments, uses three distinct references, and leaves the capacity-zero spot empty. The [step-by-step tutorial](docs/USER_GUIDE.md#3-try-the-bundled-examples) shows how to inspect these outputs.

These fixtures are synthetic and demonstrate software behavior. To adapt the workflow to a study, start at [prepare your own data](docs/USER_GUIDE.md#4-configure-your-own-data). For vendor-export ingestion, use the [platform support matrix](docs/PLATFORM_SUPPORT_MATRIX.md).

## What has been demonstrated

On the M068 mouse-brain MERFISH section, the same Tangram scores gave two different RNA predictions. A weighted projection across references recovered 30 held-out genes with mean Pearson correlation **0.22930**. Selecting one distinct reference per spatial cell gave **0.11717**. The latter output identifies the measured reference profile behind each prediction at a cost in RNA recovery in this sample. [Paired comparison](docs/M068_ANIMAL12_TANGRAM_FEATURE_HOLDOUT_RESULTS_20261117.md#native-soft-projection-and-unique-decoder-effect)

Adapted scVI on a Slide-tags subset (0.18203) and adapted Celloc on DBiT-Plus spots (0.01323) exceeded their case-specific RNA controls. Tangram scored −0.01886 on that Slide-tags split. On a new sample, set aside measured spatial genes to evaluate method choice. Spatial ATAC recovery was near chance in the cases tested, and the protein case showed no detectable spatial-pattern association. Both assays support tracing transferred measurements to their reference cells. Their predictive utility in tissue remains unestablished. [Results, denominators and controls](docs/RESEARCH_RESULTS.md)

## Find your next step

- [Run and understand the tutorials](docs/USER_GUIDE.md)
- [Prepare an AnnData dataset and configure a real run](docs/USER_GUIDE.md#4-configure-your-own-data)
- [Check supported export versions and input layers](docs/PLATFORM_SUPPORT_MATRIX.md)
- [Review route qualifications and methods](docs/RESEARCH_RESULTS.md#methods-and-adaptations)
- [Read the 0.1.0 methodological review (中文)](docs/METHODOLOGY_REVIEW.zh-CN.md) and [the next release plan for reference resampling, spot capacity and Furo tutorials (中文)](docs/VALIDATION_PRIORITIES.zh-CN.md)
- [Integrate an external method](docs/METHOD_DEVELOPER_GUIDE.md)
- [Set up Windows, MCP or optional runtimes](docs/SETUP_AND_OPERATIONS.md)

Version 0.1.0 completed internal release acceptance on 2026-11-23. The current source is version `0.2.0.dev2` and continues development of CytoSPACE replacement sampling, image-derived spot capacities and independent validation; it is not a formal release. SpatialMapKit's own code is licensed under MIT; external methods, model weights and datasets retain their own terms. [0.1.0 release acceptance](docs/RELEASE_ACCEPTANCE_0.1.0.md) · [Celloc source and license record](docs/CELLOC_ADAPTATION.md#source-and-license)
