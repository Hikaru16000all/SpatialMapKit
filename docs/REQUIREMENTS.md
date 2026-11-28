# Agreed release requirements

Status: expanded project-completion scope approved on 2026-11-29. The 0.1.0 decisions below remain historical evidence; they do not satisfy or narrow the current completion gates. Repository visibility remains private. SpatialMapKit-authored code uses MIT; third-party methods, weights and data retain their own terms.

## Users and interfaces

An independent research-quality toolkit for mapping users and mapping-method developers. CLI and Python are primary; MCP and Skill expose the same bounded operations. Linux and Windows/WSL are supported targets. The first user deliverable is an executable real-slice workflow; the candidate package, Furo documentation and private GitHub release follow the acceptance gates. No hosted compute or public leaderboard service is required.

## Scientific contract

- Cell task: every assignment uses a distinct reference-instance ID and an observed source cell. Source cells may be sampled more than once only through an explicit, method-supported with-replacement policy for underrepresented cell types (CytoSPACE `sampling_method="duplicates"`). Record each type's requested instances, available source cells, distinct sampled sources and replacement count; retain the source cell ID and exact source measurements for every instance. A wholly absent type or infeasible support fails. Do not silently shrink the pool or fabricate measurements.
- Spot task: integer capacity-constrained assignment is separate; multiple distinct reference cells may occupy a spot. Capacity provenance is explicit and hidden evaluation truth cannot be production input.
- Built-in expression-based routes accept documented raw-count or standard finite, nonnegative normalized matrices when the method permits them. Method-specific restrictions remain explicit (for example, scVI's raw-count requirement). Require observed values on the shared matching-feature axis for every spatial unit requiring assignment and every source reference candidate. Fail explicitly and retain affected IDs; do not silently densify a sparse input or synthesize rows. A declared zero-capacity spot requires no expression profile for assignment.
- RNA, ATAC and antibody-panel/spatial-protein workflows are all first-release requirements. Unique identities are selected before transferring paired measured modalities. Generated values are auxiliary and never called original measurements.
- Preserve native scores/support and disclose independent unique decoding or other adaptations. Native hard assignments must be validated rather than replaced silently.
- Subcellular data uses an appropriate reconstruction workflow (Bin2cell for qualified Visium HD inputs); reconstructed cells retain source-bin and segmentation provenance.
- Read platform segmentations and support resegmentation. Validate representative Visium, Visium HD, Stereo-seq, Xenium, CosMx and MERFISH/MERSCOPE export versions; offer documented generic inputs.
- The expanded completion requires at least one complete Cellpose-SAM nuclei-segmentation → spot-capacity → CytoSPACE evaluation on a real slice, plus independent case-based RNA, ATAC and protein reviews using task-appropriate metrics. Investigate Tangram training and scVI parameter choices without replacing their declared scoring contracts. Use task-specific evidence rather than a universal ranking. Pearson and Cosine are transparent comparators, not qualified method routes. Experimental and restricted-license plugins remain clearly identified; a method that merely runs does not meet qualification.
- Engineering acceptance covers sparse-preserving large mappings, bounded memory and disk use, tested CPU/GPU paths where supported, clean core and optional-method environments, stable backward-compatible interfaces, a user-facing Furo guide and executable tutorials, CI checks, package metadata, license notices and auditable source/data provenance.

## Evaluation and reproducibility

Evaluator-only `label_truth` supports auxiliary anatomical-region/cell-type agreement for `cell_unique` mappings and spot label-composition divergence for `spot_capacity` mappings; both remain separate from direct identity accuracy. Existing `mapping_file` outputs can be evaluated without rerunning the method, but do not carry an independent supervisor-completion claim.

Built-in standard tasks plus user datasets/method plugins; fixed splits, method/evaluator separation, exact ID alignment or explicitly declared observed-subset modality coverage, uncertainty/undefined coverage reporting, resource statistics and reports. Biological validation covers at least two independent dataset sources; multiple slices do not automatically constitute independent donors or animals. RNA, ATAC and protein each require at least one spatially measured case consistent with its task assumptions; nonspatial paired assays are supplementary. Direct identity/location/modality metrics require appropriate truth. Held-out measured features can evaluate transfer but do not establish cell identity; regional agreement, stability and QC are auxiliary. No false accuracy or universal composite score. Freeze source release/commit, dependency environment, model assets, feature links, parameters and implementation/adaptation identity.

### Frozen evidence and claim matrix

| Acceptance direction | Required evidence before a result is scored | Claim the report may make | Claims it must not imply |
|---|---|---|---|
| `cell_unique` assignment | Complete query/reference axes; task-contract known-answer and infeasibility cases; eligible real spatial cells; unique assignment-instance IDs; where replacement is used, fixed type fractions plus requested/available/distinct/reused counts; supported-edge audit; held-out or separately measured spatial evidence where available | Assignment contract correctness; measured modality recovery on the named cells/features; exact case-specific resource use and source-cell reuse | Selected reference source IDs are the query cells' true identities, unless independent identity truth directly verifies that claim |
| `spot_capacity` assignment | Source-backed integer capacity for every admitted spot; complete capacity and supported-instance feasibility; unique assignment-instance IDs and exact per-spot counts; source-cell reuse only under an explicit, method-supported replacement policy with per-type reuse audit; evaluator truth isolated from mapping | Capacity-constrained assignment and measured feature/modality recovery on the named spots | RNA totals or a method's inferred abundance establish capacity; broad label agreement establishes individual cell identity |
| Held-out RNA transfer | Disjoint matching and evaluator-only measured RNA features; mapping receives only matching features; exact ID/feature join; defined and undefined metric counts and coverage reported | Recovery of the withheld measured RNA features after assignment on the specified sample | Cell identity, unseen-donor generalization, or an overall best method from a single sample |
| Spatial ATAC transfer | Paired reference RNA/ATAC IDs; task-admissible spatial units; independently measured spatial ATAC; frozen peak/feature links and split; coverage and undefined metrics | ATAC transfer on the named units and linked peak domain | Cell identity when spatial unit semantics or independent identity truth do not support it; treating bins/spots as cells |
| Spatial protein transfer | Paired reference RNA/protein cell IDs; independently measured spatial protein; reviewed target/antibody feature links; admitted query domain and modality coverage | Protein transfer for the named matched targets, cells and spatial domain | Clone equivalence from target-name overlap; general protein accuracy from unverified target links or one spatial source |
| Reconstruction and segmentation | Source membership round trip (including unassigned elements); source-to-image/coordinate alignment; independent manual boundaries or separately justified quality evidence; missed/extra objects and registration limits reported | Reconstruction integrity or segmentation quality only on the evaluated input and unit | Quality inferred from object count alone; whole-cell accuracy from nuclear masks; whole-slide calibration from one tile |
| Method resource qualification | Fixed input axes, source/environment/asset versions, parameters and declared budget; supervisor outcome and measured CPU, memory, wall time and output; failures retained | Measured resource use and completion for that exact case/configuration | Extrapolated generic runtime or supported scale beyond the observed case |
| Cross-source biological validation | At least two independent dataset sources with source-level grouping; task eligibility and evaluation claim declared before method runs | Reproducibility across the named independent sources, limited to the measured outcomes | Multiple slices from one study treated as independent sources, or pooled rankings across unlike tissue/species/panels without a justified common domain |

Passing one row does not satisfy another. In particular, source round-trip checks validate input preservation, mapping completion validates execution, and evaluator scores validate only the stated truth/evidence type; release qualification requires all applicable rows for the claimed capability.

## Execution

User-provided CPU/server resources, a usable CPU route and optional accelerators. Preflight RAM, disk, threads and time; stop and suggest explicit adjustments on budget failure. Do not silently approximate or subsample; the declared CytoSPACE type-based replacement policy is the exception and must be fully recorded and source-traceable. Preserve sparse operations where possible and state when an upstream method requires dense input. Durable remote jobs and resumable stages must not imply arbitrary native training checkpoint support. Server-scale acceptance target: 10,000 spatial cells and 100,000 reference cells, with method-specific measured limits. Tiny bundled examples plus on-demand fixed-source standard datasets. All current completion gates must pass before a formal private release.

## Current environment and boundaries

Local code: `D:\SpatialMapKit`; remote project: `/data/linzishu/spatialmapkit`. Existing `/home/ug1128u9` sources can be read/reused but not modified. Existing D:\Benchmarking research worktree has unrelated changes and must remain untouched. Local disks were low at discovery; do not install large local environments or download biological data without adequate space.

## Existing-data-first policy

Prefer data already present under `/data/linzishu/spatialmapkit/data` or explicitly identified in the existing benchmark tree. `spatialmapkit datasets` and MCP `list_datasets` expose the currently reviewed inventory without scanning files or downloading data. The explicit CLI `audit-dataset-paths` checks only registered paths and confines external checks to the catalog's read-only allowlist. Dataset availability, import audit, technical mapping execution and independent biological truth are separate evidence levels; a dataset may support resource or adapter testing while remaining ineligible for accuracy ranking. Add new sources only when an existing asset cannot answer a required question, and record the reason before any acquisition.

## Acceptance evidence required

| Requirement | Evidence required |
|---|---|
| Unique cell and spot assignment | Known-answer correctness and infeasibility tests, real task-admissible inputs, explicit capacity provenance and original-value transfer audits. |
| Paired RNA, ATAC and protein | Paired reference IDs, independent measured spatial cases and held-out feature or modality evaluation with undefined metrics and coverage reported. |
| Interfaces and installation | Reproducible Linux and Windows WSL2 installation; consistent CLI, Python, MCP and Skill workflows. |
| Complementary method routes | For 0.1.0, at least two scientifically qualified, mechanism-complementary `cell_unique` routes and one case-qualified `spot_capacity` route, with fixed source, environment, native support, adaptation disclosure, comparable evaluation and measured resources. A second complementary spot route is deferred to a later release. Pearson and cosine remain comparators. |
| Platform formats | Representative native exports for Visium, Visium HD, Stereo-seq, Xenium, CosMx and MERFISH/MERSCOPE with declared versions and audited axes, coordinates and supported geometry. |
| Reconstruction and resegmentation | Real biological Bin2cell reconstruction with complete bin membership and unassigned counts; independent boundary or quality evidence and a usable resegmentation workflow. |
| Benchmark and developer workflow | Frozen splits, evaluator-only truth, external method integration, resource and failure records, and a comparable independent evaluation report. |
| Durable execution | Enforced resource limits, cancellation and timeout behavior, process identity checks, and disconnect-independent long-running remote work. |
| Scale and release | Valid 10,000-spatial by 100,000-reference technical evidence, measured method-specific limits, clean-environment user/developer acceptance, fixed package and environment, version and release evidence. |
| Real-slice first delivery | Reproducible Cellpose-SAM nuclei segmentation, image-derived capacity sidecar, real CytoSPACE mapping, unique instance IDs, per-type replacement audit when needed, and exact transfer back to source RNA. |
| Scientific rechecks | Frozen independent datasets and task-specific RNA, ATAC and protein metrics, controls and coverage; report both positive and negative findings without overgeneralizing. |
| User-facing engineering closeout | Clean Windows and Linux/WSL install and tutorial execution, Furo guide, sparse/memory/GPU behavior, backward compatibility, CI/release artifacts, MIT notices and clean commit/data provenance. |

Current evidence and next actions are maintained in [IMPLEMENTATION_STATUS.md](IMPLEMENTATION_STATUS.md); prior evidence and superseded states remain in [IMPLEMENTATION_HISTORY.md](IMPLEMENTATION_HISTORY.md). Method-specific qualification criteria are in [METHOD_SELECTION.md](METHOD_SELECTION.md).

The exact platform/export-version/input-layer evidence and remaining gates are tracked in [PLATFORM_SUPPORT_MATRIX.md](PLATFORM_SUPPORT_MATRIX.md), with detailed source audits in [PLATFORM_INGESTION.md](PLATFORM_INGESTION.md).
