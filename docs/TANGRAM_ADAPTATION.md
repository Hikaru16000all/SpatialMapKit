# Tangram adapter (experimental)

Upstream: https://github.com/broadinstitute/Tangram, `tangram-sc==1.0.4`, BSD-3-Clause. No third-party source modified or redistributed.

The native method produces reference-cell × spatial-unit probabilities, not this project's full spatial-cell-to-distinct-reference contract. The wrapper preserves native `cells` mode training, default losses and density settings (`lambda_d=0`), records seed/epochs/rate, and uses CPU. Input objects contain only the common measured expression panel and stable axes; native zero-gene filtering is retained, name lowercasing is disabled to preserve explicit feature identity, and no extra normalization is applied.

The native matrix is transposed without reweighting. Zero native probability is not a candidate edge; entirely flat target rows are rejected as uninformative. The independent exact unique decoder changes the final selection objective and is always labeled **经改编**. This route is not certified equivalent to native hard localization or any existing fixed-pool project benchmark. Raw native values and support are retained; reconstruction uses original full reference measurements, not Tangram-generated expression. Output is a new method-plus-decoder workflow, not evidence of superiority.

Validation: native CPU training on the tiny deterministic paired example; frozen axes, finite output, original-count reconstruction and no reference reuse. Real biological multi-dataset validation and 10k × 100k acceptance are still pending.
