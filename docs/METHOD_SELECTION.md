# Method selection and qualification status

Updated 2026-11-13. This document separates methods that the package can execute from methods that the evidence supports recommending. Pearson and Cosine remain transparent comparators. They are both correlation-based scores and do not count as two complementary recommendation routes.

## Task contracts

- `cell_unique` assigns every spatial cell to a different measured reference cell. A method's native output and supported candidate range must be retained before the project decoder applies this contract.
- `spot_capacity` assigns distinct reference cells to spots using a registered, source-supported integer capacity for every spot. A method-inferred count is not itself evidence for that capacity.
- RNA, ATAC and protein transfer read paired measurements from the selected reference cells after assignment. A transferred modality score does not establish cell identity.

## Current routes

| Route | Native mechanism and current status | Eligible interpretation |
|---|---|---|
| Pearson / Cosine | Reference comparators. Real-data runs establish technical execution and value-transfer fidelity. An evaluator-only M068 animal-12 run scored both on the same 5,787-cell domain: label ARI 0.1627 and 0.1566, respectively, with full label coverage. These are categorical label-agreement results, not direct cell-identity truth; the small difference does not establish a winner. | Keep as transparent baselines; do not count as complementary recommendations or declare a winner from the available evidence. |
| Tangram | Experimental adapter. It learns a probabilistic cell-to-spot mapping by matching reconstructed gene expression. The project applies a separately disclosed unique decoder. The full-default Xenium/Flex run timed out; a shorter run and other technical checks are not biological qualification. | Candidate for cell-level and spot-level experiments only. Any hard assignment remains a project adaptation and must be reported separately from Tangram's native mapping. |
| scVI latent | Experimental adapter. It learns a shared latent representation, then the project converts latent distances to scores and applies its decoder. A normalized-expression M068 case stopped before training because raw counts were absent; the default PBMC campaign timed out. | Candidate for count-compatible cell-level experiments only. The project score and decoder are adaptations; no recommendation is supported yet. |

## Candidates to qualify

| Candidate | Mechanism and input limits | Initial task fit | Required gate before implementation or recommendation |
|---|---|---|---|
| SIMO | GPL-3.0 probabilistic multi-omics alignment using optimal transport. The reviewed v1.0.0 source emits a dense spot-by-cell transport plan. | Spot-capacity candidate only when raw-count provenance is valid and source capacities are supplied. It is not a direct cell-identity route. | Initial source audit is complete; see below. Before running, resolve the current DBiT reference count discrepancy, produce a bounded memory preflight for SIMO's dense graph distances and plan, preserve every positive native transport edge, and use the project's exact capacity decoder. |
| SWOT | Official `Gaolab-XDU/SWOT` source is MIT and exposes a cell-to-spot transport plan. The reviewed `main` source has no immutable release pin in the inspected repository metadata. Its constructor requires `sc_meta`; with default `Spa_cost=True`, `compute_transportplan` passes the configured `cluster` column, default `celltype`, into spot-neighborhood weighting. The plan is unbalanced and SWOT separately estimates cell-type composition, spot cell counts, and cell coordinates. | This source revision does not qualify for the registered `spot_capacity` route. Its estimated counts cannot define task capacity, and its label-driven spatial cost requires a leakage-safe label source and an explicit scientific justification. | Candidate audit closed without a run. The default path cannot meet immutable source/version qualification and the spot-capacity contract from the reviewed evidence. Reconsider only after an immutable source release is pinned, label provenance is admissible, and an upstream-supported execution path accepts registered capacities while preserving native scores/support. |
| SpaTrio | GPL-3.0-only package metadata. The method uses probabilistic/fractional alignment, paired single-cell multi-omics, cell-type labels and spatial cluster or region labels. Its documented workflow accepts expected cell numbers per spot and estimates within-spot coordinates from nearby spot expression. | Conditional spot-capacity and multimodal-transfer candidate. It is not a direct identity method. The expected count must come from the registered source; spatial labels must be available without leaking evaluation truth. | Pin the exact source release and license file; inspect whether its native assignment plan and support can be preserved; verify compatibility with externally fixed capacities and project resource limits; validate RNA and at least one paired spatial ATAC or protein measurement on an admissible case. |
| CytoSPACE | Existing project-specific adaptation uses bundled upstream source with a Stanford non-commercial license and has different native input/output semantics. | Excluded from the default internal recommendation and package route while the license restrictions remain unresolved. | Preserve the exclusion unless the project obtains a compatible license or confirms that the intended internal use is permitted; do not treat its previous pilot as SpatialMapKit evidence. |

The candidate ordering is a review order, not a recommendation ranking. Scientific fit, source license, exact output semantics and measured resource cost decide whether a candidate proceeds.

## SWOT official-source feasibility gate

Read-only inspection of the official [`SWOT` repository](https://github.com/Gaolab-XDU/SWOT) and its `main` source found that `SWOTscsm.compute_transportplan` calls `compute_costs` before the transport solver. The current implementation uses SciPy Dijkstra over the reference-cell k-nearest-neighbor graph with `return_predecessors=False`, which yields a dense all-pairs reference distance matrix. It also constructs a dense reference-cell-by-query-spot feature-distance matrix with `scipy.spatial.distance.cdist`. For the already staged DBiT-Plus axes (73,260 reference cells and 1,991 spots), those float64 arrays alone are approximately 42.9 GiB and 1.02 GiB respectively, before solver intermediates, plan storage, DataFrames, or process overhead. The run is not resource-qualified under the currently measured project envelope.

The constructor always receives `sc_meta`; its default `Spa_cost=True` path uses a configured reference label column, default `celltype`, to compute spot-neighborhood weights. The source also estimates cell counts from its transport plan in a separate cell-mapping component. The inspected API does not document an input for externally registered per-spot capacities. Substituting the inferred counts would violate the project task contract. Although its returned transport plan could be considered as a native score source in principle, source support, capacity compatibility, valid label provenance, immutable release identity, and feasible resource use remain unqualified. No environment was installed and no SWOT run was started. SWOT is excluded from the current formal spot-capacity candidate set; this is a source/data/resource eligibility decision, not a quality result.

## SIMO v1.0.0 source and data gate

The official source tag identifies SIMO v1.0.0 under GPL-3.0. Its PyPI wheel pins an older stack, including Python 3.8 guidance, AnnData 0.9.2, NumPy 1.22.4, SciPy 1.8.1, POT 0.8.2 and Scanpy 1.9.1; no runtime was installed. In the reviewed [`alignment_1` implementation](https://github.com/ZJUFanLab/SIMO/blob/v1.0.0/simo/simo.py), the spatial and reference AnnData objects must each have a `layers["counts"]` matrix; the query must expose `obsm["spatial"]` and the reference `obsm["reduction"]`. The default `aware_st`/`aware_sc` settings consume `obs["type"]`; a label-free run must explicitly disable both. It constructs a complete cross-domain feature-cost matrix, obtains and returns the dense transport plan, then materializes and sorts a long-form row for every spot-cell pair. Positive plan entries can represent native support; zero transport entries must be omitted from the score graph without a top-k cutoff.

The bundled `assign_coord_1` accepts `expected_num`, but then estimates within-spot category proportions with NNLS and rounds category counts. That output is not itself proof that the exact registered integer capacity was filled. A SpatialMapKit route must use the native plan as its score graph and disclose the project capacity decoder separately.

The existing DBiT-Plus candidate is the first practical spot-capacity case: its spatial input is 1,991 × 35,457, its reference 73,260 × 10,237, with 9,814 shared genes and measured capacities. The spatial matrix was source-audited as raw integer counts. The reference has no explicit `counts` layer; all X entries were finite, nonnegative and integer-valued after reading its 93,239,174 stored entries, but its `obs["n_counts"]` values disagreed with X row sums for all 73,260 cells (maximum absolute difference 2,030). Until the source explains whether this comes from feature-axis filtering or another transformation, X cannot be relabeled as raw counts. The reference does contain a 73,260 × 100 `X_pca` representation, but SIMO expects the key `reduction`; an alias would be an explicit input adapter. SIMO's all-pairs Dijkstra call returns a dense reference graph-distance matrix, requiring at least 42.9 GiB for one 73,260 × 73,260 float64 matrix before intermediate copies, preprocessing, transport and long-form output. This candidate is therefore not installed or run on this case until count provenance and a bounded resource plan are resolved.

## Qualification evidence required

Each route must have all of the following before the method catalog calls it qualified:

1. An immutable official source release, dependency lock, model assets and license record.
2. A truth-free method input manifest with frozen train/query split and stable feature and observation axes.
3. Native score values and the full native supported-edge range, including failed or unsupported units.
4. A separately recorded unique-assignment adaptation, if the native output is probabilistic, fractional, duplicated or incomplete.
5. A fixed-input run with actual wall time, peak process-tree RSS, output size, CPU/thread limit and termination status.
6. A separate evaluator that reports only the evidence its truth source supports: identity, labels, held-out RNA/ATAC/protein, capacity composition, or technical transfer fidelity.
7. A comparison on the same spatial axis, reference, eligible features, capacity source and evaluation domain. Undefined metrics, coverage, failures and resource costs remain visible.

No route is recommended solely because its adapter returns successfully. If the candidate set cannot pass these gates, the route remains explicitly incomplete and the report records the missing evidence.

## M068 animal-12 comparator label evaluation

The existing Pearson and Cosine mappings from `m068_animal12_sparse_comparator_campaign_v1` were scored without rerunning either method. The campaign report verifies that mapping completed truth-free on the same frozen held-out animal-12 split, with 5,787 unique reference assignments per method. A separate evaluator job completed 2/2 cases with `truth_read=evaluator_only`; both used the full 5,787 annotated query cells, 100% reference-label coverage, 15 observed categories and 14 predicted categories. Adjusted Rand index was 0.162738 for Pearson and 0.156631 for Cosine. The common-domain comparison includes all 5,787 query cells and excludes no cases for missing or discordant labels.

This comparison establishes only consistency with the available categorical cell-type annotation under this reference and split. It does not measure cell identity, modality transfer, donor generalization or statistical uncertainty. The small ARI difference is not a basis for choosing Pearson over Cosine. Machine-readable report and job records are under `/data/linzishu/spatialmapkit/outputs/m068_animal12_pearson_cosine_label_eval_v1` and `/data/linzishu/spatialmapkit/source/jobs/m068_animal12_pearson_cosine_label_eval_v1`; the committed evaluator configuration is `examples/benchmark/m068_animal12_pearson_cosine_label_evaluator_v1.json`.

## Primary sources reviewed

- [SIMO paper](https://www.nature.com/articles/s41467-025-56523-4) and [official source repository](https://github.com/ZJUFanLab/SIMO).
- [SIMO v1.0.0 source tag](https://github.com/ZJUFanLab/SIMO/tree/v1.0.0), [official alignment code](https://github.com/ZJUFanLab/SIMO/blob/v1.0.0/simo/simo.py), and [PyPI 1.0.0 package metadata](https://pypi.org/project/simo-omics/1.0.0/).
- [SWOT paper](https://www.nature.com/articles/s42003-025-09001-y) and [official source repository](https://github.com/Gaolab-XDU/SWOT).
- [SpaTrio paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10726534/), [official source repository](https://github.com/ZJUFanLab/SpaTrio), and [Bioconda package metadata](https://bioconda.github.io/recipes/spatrio/README.html).
- [CytoSPACE upstream license](https://github.com/digitalcytometry/cytospace/blob/main/LICENSE) and [method paper](https://www.nature.com/articles/s41587-023-01697-9).
