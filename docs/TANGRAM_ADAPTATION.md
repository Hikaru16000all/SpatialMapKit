# Tangram adapter (experimental)

Upstream: https://github.com/broadinstitute/Tangram, `tangram-sc==1.0.4`, BSD-3-Clause. No third-party source modified or redistributed.

The native method produces reference-cell × spatial-unit probabilities, not this project's full spatial-cell-to-distinct-reference contract. The wrapper preserves native `cells` mode training, default losses and density settings (`lambda_d=0`), records seed/epochs/rate, and uses CPU. Input objects contain only the common measured expression panel and stable axes; native zero-gene filtering is retained, name lowercasing is disabled to preserve explicit feature identity, and no extra normalization is applied.

The native matrix is transposed without reweighting. Zero native probability is not a candidate edge; entirely flat target rows are rejected as uninformative. The independent exact unique decoder changes the final selection objective and is always labeled **经改编**. This route is not certified equivalent to native hard localization or any existing fixed-pool project benchmark. Raw native values and support are retained; reconstruction uses original full reference measurements, not Tangram-generated expression. Output is a new method-plus-decoder workflow, not evidence of superiority.

## Reproducible runtime and observed result

The optional Linux CPU environment is pinned in `environments/tangram-linux-py312.lock` for Python 3.12 / x86_64 manylinux_2_28. It uses `torch==2.5.1+cpu` and `tangram-sc==1.0.4` with all resolved Python dependencies pinned. It was installed in a clean venv on gs150; `pip check` passed, CUDA was unavailable/disabled, and the method registry reported the pinned adapter ready. Installation instructions are in the README. Core users do not need this environment.

The 20-epoch paired synthetic example completed in that Linux runtime with six distinct reference identities, exit code 0, 12.99 s supervised wall time, sampled process-tree peak RSS 498,237,440 bytes, one enforced CPU and 69,222 output bytes. A separate evaluator read its held-out synthetic identity truth: Tangram matched 1/6 (0.167), while the same fixture's Pearson comparator matched 6/6. The data are deliberately tiny and spatial rows are copied from the reference pool; these values are a workflow counterexample, **not biological evidence or a fair method ranking**. The failure is retained as evidence against promoting this adapter based on execution success alone.

Real biological multi-dataset validation and native-method 10k × 100k acceptance remain pending. No recommendation is made.
