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
