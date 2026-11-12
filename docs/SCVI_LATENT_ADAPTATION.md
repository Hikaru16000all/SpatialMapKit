# Experimental scVI RNA-count bridge

This is a project adapter using scvi-tools 1.2.1 (BSD-3-Clause), not an official scVI spatial mapping method or a qualified recommendation. Upstream source: https://github.com/scverse/scvi-tools/tree/1.2.1 ; API overview: https://docs.scvi-tools.org/en/stable/api/reference/scvi.model.SCVI.html . Installed 1.2.1 source/signatures were inspected because current online documentation can differ.

## Methodological change

`src/spatialmapkit/scvi_adapter.py` trains the unmodified native SCVI model jointly on reference and spatial **RNA integer counts**, using an explicit reference/spatial batch covariate. No input annotations, truth, HVG selection, pool pruning, generated observations or rounding are used. Every shared gene is retained. The model uses its ZINB count likelihood, one 128-unit hidden layer and configurable latent size, seed, epochs and minibatch size. CPU is explicit. All observations participate in training; there is no hidden train/validation sample exclusion or early stopping.

The native posterior mean is a representation, not a mapping probability. The adapter defines negative squared Euclidean distances between spatial and reference latent vectors and uses the project's independent exact unique decoder. These scores are explicitly labelled **project-derived**. Finite nonflat rows support all references, including negative and zero distances; flat rows are unsupported. No distance normalization, threshold, top-k search or score perturbation is applied. A native collapsed/nonfinite result fails rather than being repaired.

`workflow.py` integrates count validation, a conservative model/dense-distance memory estimate, native artifact output and existing measured-value transfer. `registry.py` exposes `scvi_latent` only for `cell_unique`, marked experimental. The trained native model, shared feature order and both full latent/identity axes are retained under `scvi_artifacts`. The original inputs are unchanged.

## Scope and limits

This is RNA-anchored matching followed by ID-safe selection of **observed paired** RNA/ATAC/protein rows. It does not ingest an ATAC-only or protein-only spatial query and does not establish MultiVI/TOTALVI integration. scVI normalized expression or imputed accessibility/protein is never substituted for original measurements. Joint training is transductive; reference/spatial domain correction may remove biology confounded with domain. Tiny panels, platform mismatch, convergence and scientific accuracy require task-specific qualification.

## Validation

`tests/test_scvi_adapter.py` rejects fractional/nonfinite/zero-library input and invalid controls, then exercises actual native 1.2.1 CPU training through the workflow, exact uniqueness, retained model/latent axes, and reordered paired-protein original-value equality. This synthetic test establishes mechanics, not identity accuracy or biological multimodal qualification. Full dependency closure and real-data resource/convergence measurements remain required before release.

## Linux runtime qualification (2026-11-12)

A clean isolated CPython 3.12.2 CPU environment was installed under `runtime/scvi-py312-v1` on gs150, separately from core and Tangram because scvi-tools 1.2.1 requires NumPy <2. The tested stack is frozen in `environments/scvi-linux-py312.lock`: scvi-tools 1.2.1, PyTorch 2.5.1+cpu, NumPy 1.26.4, JAX/JAXlib 0.4.38 and Flax 0.10.2. CUDA was unavailable/disabled, and `pip check` found no broken requirements. `tests/test_scvi_adapter.py` passed on Linux (2 passed, 8 upstream/deprecation or worker-count warnings, 7.04 s), including the actual two-epoch CPU workflow and paired-protein row transfer. This qualifies dependency compatibility and the small synthetic execution path only. It does not measure production-scale resources, convergence, biological accuracy, or multi-dataset performance. For reproducible installation steps see the scVI section in the project README.

## Existing Xenium/Flex engineering run (2026-11-12)

To measure a real-sized input path without obtaining new data, the existing 1 mm Xenium Sample 2 region (7,860 × 288) and Chromium Flex reference (30,365 × 18,082) were reused. The exact shared feature-ID intersection contained 284 genes. The pinned scvi-tools 1.2.1 CPU route was run for 20 epochs, seed 0, batch size 128 and latent size 10, with one enforced CPU and an explicit 64 GiB memory budget (preflight estimate 61,926,533,504 bytes). No reference cells or genes were silently removed beyond the explicit shared measured feature axis; the output contains 7,860 distinct selected reference identities from the complete 30,365-cell pool. The mapping did not read identity truth.

The supervised worker exited 0 in 299.04 s, sampled process-tree peak RSS was 7,234,617,344 bytes at 0.2 s sampling, output size was 1,900,817,289 bytes, CPU affinity was enforced, and no termination reason was recorded. A separate transfer audit passed for all 7,860 selected rows × 18,082 reference features with complete ID alignment and exact equality to the original reference values. Run artifacts are under `outputs/xenium_sample2_region_vs_flex_scvi_20epoch_v1`; job record is `jobs/xenium-sample2-region-scvi-20e-v1`; source commit is `543b3d0819b6aeeaf140d12ba098e1afd0584d22`.

This is a resource and end-to-end transfer engineering case only. Twenty epochs are not convergence evidence; the two specimens are cross-sample and have no independent cell-identity truth. It does not establish accuracy, donor equivalence, recommended performance, or a qualified scVI route.

## Existing PBMC full-default timeout (2026-11-13)

The existing 10x TotalSeq-B 10% random-cell holdout was also run with the full adapter setting: 200 epochs, seed 0, batch size 128, latent size 10, one enforced CPU, 24 GiB RAM budget and a 3,600-second wall limit. The query was 787 × 33,538 and the reference 7,078 × 33,538; preflight estimated 19,662,668,064 working bytes. The worker reached the wall limit with exit code -9, sampled peak process-tree RSS 2,198,458,368 bytes, and no mapped output or evaluator result. The worker log contains scVI initialization and dependency notices but no epoch-level progress or Python exception, so the evidence identifies timeout as the terminal cause but cannot estimate epoch throughput or convergence. No retry with an extended timeout was started. This is a failed resource attempt, not evidence of accuracy or model failure; its report is `/data/linzishu/spatialmapkit/outputs/pbmc_protein_holdout_scvi_campaign_v2/summary.json` on gs150.
