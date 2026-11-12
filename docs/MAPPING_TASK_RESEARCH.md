# Mapping task and method research

Updated 2026-11-13. This note supports the user decision on task scope. It does not change the current strict identity-assignment contract or claim a method ranking for SpatialMapKit.

## Product users

- **Mapping users** need source-preserving import, an explicit choice of task and method, resource preflight, interpretable outputs, and an evaluation report whose claims match the available truth.
- **Method developers** need a versioned input/output contract, isolated execution, fixed splits, complete source/reference axes, a truth-free prediction stage, separate evaluation, and comparable resource records.
- Both roles need the same task registry and provenance records. MCP and the Skill should invoke those typed operations rather than define a second scientific interface.

## These are separate task families

| Task family | Output contract | Candidate methods / role | Suitable evidence |
|---|---|---|---|
| Unique cell identity assignment | Every query spatial cell is assigned to a distinct observed reference cell; infeasible support fails. | Exact Pearson/cosine comparator; constrained assignment. CytoSPACE is related but maps atlas cells toward spatial positions, so it needs a direction-specific contract and is not a drop-in comparator. | Known paired identities or controlled synthetic truth; exact transferred rows; coverage, uncertainty and resource use. |
| Soft spatial alignment / expression transfer | A mapping matrix or predicted expression across spatial support; one-to-one identity is not implied. | Tangram maps sc/snRNA-seq profiles onto spatial supports ranging from spots to single-cell technologies. | Held-out measured genes, spatial references, independent markers and uncertainty; report transfer error separately from cell identity. |
| Spot deconvolution | Cell-type proportions or abundances per spot, possibly with posterior uncertainty. | Cell2location and RCTD are distinct model-based routes for cell-type decomposition. | Mixture truth, matched single-cell/spatial data, or calibrated simulations; report proportion error and uncertainty. |
| Bin-to-cell reconstruction | Source bins are grouped into reconstructed cells with explicit bin membership and segmentation provenance. | Bin2cell is a Visium HD 2 μm bin-to-cell route combining morphology segmentation and expression. | Independent segmentation or molecule evidence, membership completeness, boundary checks and resource use; mapping is a later stage. |
| Spatial segmentation import/resegmentation | Segmented entities and source polygons/masks are preserved or newly inferred. | Platform-native segmentation import; optional image segmentation methods in a separate runtime. | Exact source geometry preservation and, when available, independent boundary/instance truth; do not equate preservation with accuracy. |
| Spatial multi-omics integration | Shared spatial domains/embeddings or modality-specific predictions, not necessarily cell identities. | SpatialGlue integrates spatially measured omics to resolve domains; GLUE integrates unpaired single-cell modalities using regulatory links. DIRAC is a recent spatial multi-omic annotation/integration candidate, not yet admitted. | Task-matched spatial labels, held-out modalities and mixing/biological-preservation metrics; no single cross-task score. |

The methods differ in direction, output and assumptions. A method that predicts cell abundance in spots cannot be ranked against a unique-cell decoder using one accuracy score. Tangram's paper demonstrates mapping across multiple spatial supports; CytoSPACE formulates constrained cell placement; Cell2location and RCTD estimate mixture composition; Bin2cell reconstructs cells from bins. These claims describe their intended methods and published evidence, not proof of performance on this project's datasets.

## Restricted method candidates and source reuse

The read-only `/home/ug1128u9/single_cell_st_mapping_benchmark/CytoSPACE_fixed_downstream_v0.4.57_ready` tree contains an existing project-specific CytoSPACE adapter and bundled upstream source. Its native single-cell-unique mode is an adaptation candidate, not a drop-in official route or a SpatialMapKit result. The upstream license is a Stanford non-commercial license: it prohibits use by commercial entities and use on behalf of organizations that are not non-profit. Keep this method outside the default install and do not redistribute its source or imply general-purpose/public-release compatibility without license review or separate permission. The upstream describes its intended problem as assigning scRNA-seq cells to spatial transcriptomics and publishes its method in Nature Biotechnology; that direction is distinct from every SpatialMapKit task contract. See the [upstream license](https://github.com/digitalcytometry/cytospace/blob/main/LICENSE) and [CytoSPACE paper](https://www.nature.com/articles/s41587-023-01697-9).

The existing `/home/ug1128u9/GS150_UPLOAD/gs150_work/gs150_code/software/` assets include SIMO (`setup.py` v1.0.0, GPL-3.0), SWOT (`setup.py` v1.0.1, MIT), and SpaTrio (`setup.py` v1.0.0, GPL-3.0). The prior `core_360_recovery_v2_final_completed_v7` report is a useful discovery signal: SIMO, SWOT, and SpaTrio were among the top routes on its 15-slice, task-specific region-label benchmark. Its `method_identity.json` records project-specific adapters/unique re-decode for these routes, and the report explicitly leaves formal ranking unchanged. It is not an identity-mapping result or a SpatialMapKit recommendation. SIMO pins an older stack (including NumPy 1.22.4, SciPy 1.8.1 and POT 0.8.2); SWOT's requirements pin NumPy 1.26.4/SciPy 1.13.1 and Torch 2.7.0; SpaTrio's requirements list an older SIMO-like stack that does not match its setup metadata. The source directories are not Git checkouts, so their exact source revisions cannot currently be established. Package version strings therefore do not meet the release source-lock requirement. Exclude all three from reproducible recommendations until a verifiable source revision and complete isolated runtime lock are available. Do not copy or modify upstream source in this repository. License presence alone does not constitute redistribution or commercial-use approval.

## What the existing data can support

Reuse policy for the first release: inventory registered existing assets first; read or reference them in place where possible; create only derived inputs/outputs under the project-owned data root; never redownload an already-present dataset just to fit a new layout. A candidate enters a benchmark only when its source/sample pairing, task direction, required truth, support/feature overlap and split policy are auditable. If an existing asset is insufficient, record the exact missing evidence and ask for a dataset decision before any new download. Reusing data avoids transfer/storage cost but does not waive provenance, licensing, privacy, or independent-truth requirements.

- **Kizhakeyil DLBCL CosMx F2_1** is a valuable existing cell-table import and resource case: the clean import contains 775,829 cells × 1,208 features. Its paired reference has 107,677 cells, and the manifest reports no verifiable sample-ID mapping. It therefore cannot enter the current one-to-one identity task: the query is larger than the reference before any score computation. Its spatial cell-type annotations are reported as reproduced from a marker-scoring workflow, so they are not independent per-cell identity truth. A separately defined, leakage-controlled cell-type transfer task could be considered, but needs an explicit truth and feature-leakage policy.
- **M068 animal-13 MERFISH** has a 5,726-cell query and a 16,288-cell same-sex reference; exact cosine assignment and transferred-RNA audit already completed with `truth_read=false`. It is technical execution/transfer evidence, not accuracy evidence.
- **Xenium breast region / Chromium Flex** has a 7,860-cell query and 30,365-cell reference; cosine, Tangram and scVI engineering routes exist, but the pair is cross-sample and lacks independent identity truth. It supports resource and adapter comparison only.
- **Existing spatial MOStA plus paired RNA/ATAC H5MU candidate** was inspected without copying or downloading assets. `/data/linzishu/ST-RNA-ATAC_Palate/data/big_data/multiomic/2025-06-22_python.h5mu` has 34,700 cells with exactly matching ordered RNA/ATAC cell IDs (33,696 RNA features and 196,043 ATAC peaks). The existing spatial MOStA H5AD has 54,134 bins × 2,000 RNA features, no ATAC modality, and zero observation-ID overlap with the paired H5MU. It is therefore not an admissible spatial RNA→ATAC identity benchmark: the reference pool is also smaller than the full query under the current one-to-one contract, and there is no spatial ATAC truth. This is a useful paired-modality asset for separately scoped nonspatial workflows only after its sample provenance and evaluation contract are established.
- The existing Visium HD segmentation chain has a retained negative completeness finding; Bin2cell must remain experimental here until source-bin membership and segmentation quality are qualified.
- Native Stereo-seq GEF/cell-bin and native MERSCOPE exports remain absent from the existing data inventory. A processed generic H5AD or MERFISH-derived CSV does not substitute for those formats.

The F2_1 raw-source and adapter evidence is in `PLATFORM_INGESTION.md`; the real-data mapping boundaries and acceptance state are in `IMPLEMENTATION_STATUS.md` and `REQUIREMENTS.md`.

## Proposed decision

Recommended: add a versioned **task kind** above the existing method interface. Keep unique identity assignment unchanged as one task. Add separate task contracts only when their evaluators, truth types, input direction and output semantics are defined. Start with label transfer only if an existing dataset supplies labels that can be held out without leaking marker genes; start spot deconvolution with independent or controlled mixture truth. Keep one result table per task family and do not emit a universal winner.

This keeps the stricter identity behavior intact while allowing methods designed for soft alignment, spot mixtures, reconstruction and spatial multi-omics to be evaluated on their own terms.

## Primary references

- [Tangram, Nature Methods (2021)](https://www.nature.com/articles/s41592-021-01264-7)
- [CytoSPACE, Nature Biotechnology (2023)](https://www.nature.com/articles/s41587-023-01697-9)
- [Cell2location, Nature Biotechnology (2022)](https://www.nature.com/articles/s41587-021-01139-4)
- [RCTD, Nature Biotechnology (2022)](https://www.nature.com/articles/s41587-021-00830-w)
- [Bin2cell, Bioinformatics (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11419951/)
- [SpatialGlue, Nature Methods (2024)](https://www.nature.com/articles/s41592-024-02316-4)
- [GLUE, Nature Biotechnology (2022)](https://doi.org/10.1038/s41587-022-01284-4)
- [DIRAC, Nature Methods (2026)](https://www.nature.com/articles/s41592-026-03282-9)
