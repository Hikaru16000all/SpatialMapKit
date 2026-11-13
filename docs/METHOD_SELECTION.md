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
| SIMO | GPL-3.0 probabilistic multi-omics alignment using optimal transport. The paper describes sequential mapping of single-modality data and evaluates spatial cell-type distributions. | Highest-priority candidate for paired RNA-to-ATAC or RNA-to-protein transfer. Its probabilistic alignment does not by itself prove one-to-one cell identity or source-supported integer spot capacities. | Inspect a fixed source release and native score/output semantics; verify that its candidate support can be preserved without threshold-based pruning; determine whether an exact cell-unique or capacity-constrained decoder is a disclosed adapter; test one existing paired-modality case under the frozen evaluator. |
| SWOT | MIT spatially weighted optimal transport with an explicit cell-type-label input. It estimates spot composition, cell counts and cell coordinates; it exports a cell-to-spot transport plan. | Spot-level candidate only. The estimated counts cannot replace the registered source capacity. Label inputs must come from permitted reference or training data and must not expose held-out evaluator truth. | Inspect the transport-plan support and count-estimation dependency. Show that a run can accept the fixed registered capacities without using SWOT-estimated counts to define the task. If it cannot, exclude it from `spot_capacity`. |
| SpaTrio | GPL-3.0-only package metadata. The method uses probabilistic/fractional alignment, paired single-cell multi-omics, cell-type labels and spatial cluster or region labels. Its documented workflow accepts expected cell numbers per spot and estimates within-spot coordinates from nearby spot expression. | Conditional spot-capacity and multimodal-transfer candidate. It is not a direct identity method. The expected count must come from the registered source; spatial labels must be available without leaking evaluation truth. | Pin the exact source release and license file; inspect whether its native assignment plan and support can be preserved; verify compatibility with externally fixed capacities and project resource limits; validate RNA and at least one paired spatial ATAC or protein measurement on an admissible case. |
| CytoSPACE | Existing project-specific adaptation uses bundled upstream source with a Stanford non-commercial license and has different native input/output semantics. | Excluded from the default internal recommendation and package route while the license restrictions remain unresolved. | Preserve the exclusion unless the project obtains a compatible license or confirms that the intended internal use is permitted; do not treat its previous pilot as SpatialMapKit evidence. |

The candidate ordering is a review order, not a recommendation ranking. Scientific fit, source license, exact output semantics and measured resource cost decide whether a candidate proceeds.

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
- [SWOT paper](https://www.nature.com/articles/s42003-025-09001-y) and [official source repository](https://github.com/Gaolab-XDU/SWOT).
- [SpaTrio paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10726534/), [official source repository](https://github.com/ZJUFanLab/SpaTrio), and [Bioconda package metadata](https://bioconda.github.io/recipes/spatrio/README.html).
- [CytoSPACE upstream license](https://github.com/digitalcytometry/cytospace/blob/main/LICENSE) and [method paper](https://www.nature.com/articles/s41587-023-01697-9).
