# SWOT candidate runtime and adaptation review

Updated 2026-11-15. SWOT remains unqualified for the spot-capacity task. Its isolated CPU runtime is installed and verified; the native HER2ST A1 run and scientific qualification remain pending.

## Source and license

The reviewed upstream source is fixed at commit cb364d2e3716bea606b79ff2ea54f0a07a3db477 from 2025-11-26. The ZIP archive at https://github.com/GaoLabXDU/SWOT/archive/cb364d2e3716bea606b79ff2ea54f0a07a3db477.zip was compared with the existing server snapshot; source trees matched. The upstream package declares version 1.0.1 and its repository contains an MIT license. SpatialMapKit does not modify the SWOT algorithm source.

## Task fit and required disclosure

SWOT returns a native cell-by-spot transport plan. The score-graph interface requires spatial-by-reference orientation, so an adapter must transpose the matrix and preserve complete spatial and reference axes. The project then applies its existing frozen-capacity decoder. SWOT-estimated cell counts do not replace the external capacities. The operation must retain the native transport scores, explicit positive-edge support, score semantics, exact source version, environment, parameters and the capacity-decoder adaptation.

Zero transport values are unsupported edges under the score-graph contract. Do not add epsilon values, prune positive values using a threshold, renormalize the plan, or alter the reference pool. If the remaining explicit support cannot satisfy all declared capacities, record infeasibility.

## Runtime adaptation on gs150

The upstream requirements pin PyTorch 2.7.0. The current server reports GLIBC 2.27, while the available PyTorch 2.7.0 Linux wheel requires GLIBC 2.28. The resolved isolated runtime therefore keeps the upstream Python 3.9 dependency pins and substitutes CPU-only PyTorch 2.5.1, matching a previously validated server ABI. This is a runtime-only adaptation, not an algorithm change, but it must be disclosed in every run and may affect numerical results. Source commit and runtime version must be independently reported.

The source-derived inputs are environments/swot-linux-py39.in and environments/swot-linux-py39.lock. The isolated Python 3.9 target is separate from the Python 3.11+ core. Recreate it with `uv python install 3.9`, `uv venv --python 3.9 runtime/swot-py39-v1`, then install the lock. It pins `wheel==0.45.1`, needed to build the upstream legacy setup.py package with `--no-build-isolation`; install the pinned SWOT source snapshot afterward with `uv pip install --python runtime/swot-py39-v1/bin/python --no-deps --no-build-isolation runtime/source-review/SWOT-cb364d2e3716bea606b79ff2ea54f0a07a3db477/SWOT-cb364d2e3716bea606b79ff2ea54f0a07a3db477`. On 2026-11-15, all 59 locked packages passed `uv pip check`; SWOT 1.0.1 imported from the pinned source under Python 3.9.25 with CPU-only PyTorch 2.5.1 and CUDA unavailable. The initial attempt failed because `wheel` was absent; adding it fixed source installation without changing the other 58 package versions. The mirror is only for package transfer; versions remain locked.

## Existing candidate data and evidence limits

HER2ST A1 has 346 spots, 1,548 reference cells and 14,908 shared genes. The frozen external capacities total 1,548 and the preparation manifest records truth-free mapping inputs, deferred truth evaluation and no capacity re-estimation. This is suitable for a technical score-ingestion and fixed-capacity assignment test. It does not establish cell-identity accuracy. Region-label agreement, if independently evaluated, supports only that label/region metric and cannot be relabeled as identity truth. The reusable external producer is `examples/method_plugin/run_swot_score_graph.py`, with mapping config `examples/mapping/her2st_a1_spot_swot_native_v1.json`. It reads only the sanitized spatial/reference H5ADs, uses exact shared genes, coordinates and the reference `cell_types` annotation required by SWOT, and never reads capacities or evaluator truth. It transposes the native cell-by-spot plan, retains all positive scores, and omits exact zeros as unsupported without thresholding or renormalization. Preflight estimated 3,347,390,336 working bytes for this case (estimate, not measured), below the declared 16 GiB ceiling. Reference cell-type labels and coordinates are method inputs; evaluation truth remains separate.

## Admission gates

1. Completed: isolated runtime installed, all 59 locked packages pass dependency checks, and SWOT 1.0.1 imports from the pinned source in CPU mode.
2. Pending native run: verify compute_transportplan output axes, finite-value behavior, zero support and positive score range without accessing evaluator-only truth.
3. Run one budget-declared HER2ST A1 spot-capacity case only after the active Tangram job is terminal. Begin with one CPU, a 16 GiB memory limit and a 7,200 second timeout; stop if preflight exceeds the cap. Do not automatically retry a timeout.
4. Verify exact spot capacities, globally distinct references, retained native scores, explicit support and source/adaptation provenance. Separately audit paired RNA transfer if that output is requested.
5. Evaluate only using a separate evaluator process and report the actual truth type, domain and coverage. Keep SWOT experimental unless independent biological evidence and the broader route qualification requirements are met.

If the runtime cannot be installed, the native plan is incompatible, support is infeasible, or the budget is exceeded, retain the failure and mark this candidate unqualified. Do not modify upstream algorithm logic or replace missing evidence with a different task claim.
