# CelLink spot-capacity adaptation

## Selection evidence and scope

The external `main15_cap4` benchmark provides the current performance-based reason to review CelLink: ARI was 0.264447 on CAROTID P1 (rank 1/4) and 0.301643 on CAROTID P3 (rank 2/4). The snapshot is incomplete and its ARI measures downstream region-label agreement after expression reconstruction. These values select a candidate for a SpatialMapKit trial; they do not qualify the adapter or predict DBiT-Plus held-out RNA recovery. See `METHOD_SELECTION.md` for the same-unit comparison and the separate capacity-module evidence.

The frozen CelLink 0.1.5 source is distributed under GPL-3.0 according to its bundled `LICENSE`, while its package metadata incorrectly carries an MIT classifier. The optional environment treats the source as GPL-3.0 and is kept separate from the SpatialMapKit core. The producer does not bundle or redistribute CelLink. A fixed `corr` invocation uses a fail-fast compatibility shim only for the source archive's missing, unused `cosine_distance` import.

## Frozen DBiT-Plus route

The candidate uses the frozen v3 split inputs: 1,991 spots, 73,260 reference cells, 7,768 mapping features, 1,942 disjoint held-out features and 9,814 registered CellScape capacity slots. The capacity CSV joins all spots by ID and remains the production capacity input. The evaluator-only measured held-out spatial RNA path is not supplied to the producer.

The producer strips annotations and invokes the native no-cell-type reciprocal UOT branch over one complete target-reference partition. It applies CP10K normalization and `log1p` to the mapping inputs, then restores CelLink's randomized partition order to the frozen axes. It retains every strictly positive native transport edge, including ties, and rejects malformed axes, nonfinite or negative values, or unsupported target rows. There is no top-k cutoff, score perturbation, pool truncation or synthetic edge.

The SpatialMapKit decoder expands each declared spot capacity into exact assignment slots and chooses distinct reference IDs from the full supported native transport graph. This changes CelLink's native partial/unbalanced soft semantics. The route is therefore reported as **CelLink 0.1.5, 经改编**. The native transport values remain unchanged in the score graph; evaluator truth remains in the separate evaluation stage.

The official examples mainly align weakly linked modalities. Applying CelLink to RNA on both sides is also a disclosed application-scope adaptation. The normalization denominator uses only the frozen matching panel because the 1,942 held-out features are absent from producer inputs.

## Resource gate

For the exact frozen axes, the CelLink adapter formula estimates 12,977,180,832 bytes (12.09 GiB) before score-graph export. At complete support, the raw transport is 1,166,885,280 bytes and the score graph's two int64 edge axes plus float64 values require 3,500,655,840 bytes before compression. The producer's combined conservative envelope, including a 2 GiB allowance, is 18,625,320,320 bytes (17.35 GiB). This is a planning bound, not measured peak RSS. The candidate config reserves 48 GiB and one CPU for each producer/mapping operation; both jobs must run sequentially under the remote supervisor after a fresh resource check. If either estimate or live reserve fails, do not truncate support or reduce the reference pool.

## Current acceptance state

The plugin producer, immutable dependency lock, candidate mapping config and focused interchange/decoder tests are prepared. No CelLink producer or mapping has run on the DBiT-Plus split. Do not call it qualified until the supervised producer and exact-capacity mapping finish, the selected original RNA values pass transfer audit, and the separate held-out evaluator beats both frozen assignment nulls and same-axis Pearson/Cosine baselines. Preserve a negative result as a valid candidate outcome.
