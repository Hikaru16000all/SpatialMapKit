# SpatialMapKit development-state closeout

Date: 2026-11-21 09:23 UTC  
Source branch: `codex/initial-release`  
Package version: `0.1.0.dev1`

## Latest decision (2026-11-21 12:23 UTC)

The user abandoned the CellMap candidate after its initial producer failed in `identSeedGenes` and its one documented repair retry failed on the pinned SeuratObject `slot=` API. A compatibility patch changing the bridge to `layer=` passed local parse and remote R 4.3.3 read/write checks, but no producer output, score graph, assignment or evaluation exists. Do not resume CellMap. The existing task-fit review admits no replacement DBiT-Plus candidate, so only adapted Celloc qualifies for the required `spot_capacity` routes. The project remains development-state and incomplete; do not freeze version 0.1.0 or tag it.

## Decision at 09:23 UTC

The project is not ready for the internal `0.1.0` release. The mandatory `spot_capacity` route count remains unmet: adapted Celloc qualifies for one case-specific DBiT-Plus held-out-RNA recovery result, while no second mechanism-complementary route has passed the frozen qualification rule. Keep the source on its development version and do not create a release tag.

This is a development-state closeout, not a release acceptance report. It records the state at 09:23 UTC. A later source review admitted CellMap v1.1.0 to one bounded technical preflight; that review does not yet qualify another route or change the release decision. See the candidate review in [`METHOD_SELECTION.md`](METHOD_SELECTION.md). The detailed requirements and claim boundaries remain in [`REQUIREMENTS.md`](REQUIREMENTS.md), the requirement-by-requirement evidence remains in [`ACCEPTANCE_MATRIX_20261118.md`](ACCEPTANCE_MATRIX_20261118.md), and the dated implementation record remains in [`IMPLEMENTATION_STATUS.md`](IMPLEMENTATION_STATUS.md).

## Work that can be retained

- `cell_unique` has two case-bounded measured-RNA recovery routes: Tangram on M068 animal-12 and adapted scVI on the strict SCP2176/eSpatial Slide-tags split. These results do not establish selected-reference identity or broad method performance.
- The required measured spatial modality cases exist within bounded scopes. RNA has results from M068 and Slide-tags; spatial ATAC has a paired Slide-tags evaluation near chance; spatial protein has a negative, uncalibrated A02677B5 evaluation. ATAC and protein results do not support useful-prediction claims.
- Representative named exports for Visium, Visium HD, Stereo-seq, Xenium, CosMx and MERFISH/MERSCOPE, the SPATCH Bin2cell membership record, and the named NuInsSeg nuclear-boundary evaluation have documented bounded evidence.
- User and developer flows, durable synthetic jobs, operation parity, and development-wheel checks have direct evidence on their named source revisions and platforms. These checks are not final-release installation or acceptance.
- Celloc's DBiT-Plus path completed exact-capacity assignment for all 9,814 slots with unique references and an exact paired-RNA transfer audit. Its held-out-RNA mean Pearson was 0.013228 on the frozen 1,867-feature common-defined axis; both 99-replicate null tests had empirical `p=0.01`, and the 999-query bootstrap interval was `[0.009341, 0.017867]`. This qualifies one named-case recovery route only.

See [`METHOD_SELECTION.md`](METHOD_SELECTION.md), [`CELL_UNIQUE_ROUTE_QUALIFICATION_20261118.md`](CELL_UNIQUE_ROUTE_QUALIFICATION_20261118.md), [`CELLOC_ADAPTATION.md`](CELLOC_ADAPTATION.md), and the acceptance matrix for exact inputs, adaptations, source lineage, resource measurements, and limitations.

## Open release gates

1. **Second `spot_capacity` route:** Polyomino completed the frozen chain but failed the bootstrap lower-bound rule. Tangram was negative, TangramRefinement exceeded its frozen CPU budget, and the current task-fit screen does not admit CytoSPACE, SpaTrio, SWOT, CelLink, or DistMap for another run. Do not change the case, split, capacities, feature axis, nulls, threshold, or method adaptation to obtain a pass. Reopen candidate work only when new task-matched evidence changes admission.
2. **Final package acceptance:** `0.1.0` wheel/sdist, final dependency locks, release report, Linux and Windows WSL2 clean-install workflows, and a tag have not been produced. These are intentionally downstream of the scientific gate.
3. **Bounded claims:** Existing source, platform, modality, resource, interface, and scale evidence remains limited to the exact revisions, data, versions, and workflows named in the acceptance matrix. Do not generalize development evidence to the eventual release artifact.

## Current update (2026-11-21 13:34 UTC)

The later CellMap trial and its single repair retry both failed. The user has abandoned CellMap; no further CellMap producer, mapping or evaluation is authorized. The earlier statement that no replacement candidate was admitted has changed after a pinned-source SWOT allocation-lifetime review and a truth-free full-input preflight. The exact DBiT-Plus holdout preflight passed for 1,991 spots, 73,260 references, 7,768 shared features and 44 reference labels, at 136.67 GiB estimated peak under a 160-GiB cap. RAM and disk reserve checks passed. Other shared-host jobs were still active, so the SWOT producer had not started as of this update.

The project remains incomplete with one qualified spot route. Continue with the single prepared SWOT attempt after the shared-host gate opens; then require exact-capacity mapping, paired-RNA value audit and the frozen null/bootstrap qualification before closing the second-route gate. The 0.1.0 package, final install acceptance and tag remain downstream of that scientific result. The requirements in `docs/REQUIREMENTS.md` remain frozen.

## Resume procedure

When task-matched evidence admits a second route, preserve the frozen DBiT-Plus inputs and qualification contract. Before execution, verify the exact method source and license, full-reference support, task semantics, paired measured-RNA axis, dependency environment, and current resource budget. On gs150, use no more than eight threads and 24 hours per task, reserve at least half of then-available memory, and supervise long work independently with logs. Evaluate only terminal outputs and retain failures.

After both spot routes qualify, freeze the exact source commit, set version `0.1.0`, build and inspect wheel/sdist, validate the documented clean Linux and Windows WSL2 installs and representative user/developer workflows, reconcile the evidence matrix, and tag only the verified commit. If no qualifying second route becomes admissible, retain this development-state closeout and leave the project incomplete.
