# A02677B5 spatial protein transfer subquery design

## Status and intended conclusion

This is a prospective, bounded `cell_unique` transfer case using the A02677B5 Stereo-CITE spatial RNA/protein pair and the seven B6 wild-type CITE-seq GEO libraries GSM5631537, GSM5631540, GSM5631544, GSM5631548, GSM5631549, GSM5631552 and GSM5631553. It is intended to test spatially varying, target-level protein transfer on a predeclared spatial sample. It cannot establish true cross-sample cell identity, whole-chip coverage, clone equivalence, or a general method recommendation.

The full spatial query contains 208,334 RNA cells, while the seven reference barcode tables contain 34,581 rows. Full-chip `cell_unique` is infeasible. A subquery is admitted only if the count-matrix audit confirms at least 10,000 distinct paired RNA/protein reference cells with all required features. IDs must be namespaced as `(GSM accession, barcode)`; barcode strings alone are not globally unique.

The seven source matrices have now passed the count-matrix audit and are **admitted for subquery preparation**: all 34,581 barcode rows have nonzero RNA and Antibody Capture totals; the 37 candidate target features each have one matching row and positive counts in every library; the seven matrices share 28,692 RNA feature IDs with no shared-ID display-name conflicts. The source feature tables report Cell Ranger 3.0.2 for the first three libraries and 3.1.0 for the latter four. The machine-readable report is `/data/linzishu/spatialmapkit/outputs/gse186078_b6_wt_reference_audit_v1/audit_retry1.json` (audit code version `ef745130bbc96027c635de2e28fc09271f40647d`). This is still target-label-level cross-assay evidence, not clone/catalog/oligo equivalence.

## Frozen query selection

1. Form the eligible spatial universe from the coordinate-linked intersection of the RNA and protein CellBin GEF axes. The source audits found 208,332 eligible cells; the two RNA-only cells and three protein-only cells are outside this evaluation universe.
2. Sort the canonical coordinate-derived observation IDs lexicographically. Using NumPy `Generator(PCG64(20261114))`, select exactly 10,000 IDs uniformly without replacement. Selection may read IDs and coordinates only; it must not read protein values, RNA values, mapping scores, method assignments, or labels.
3. The fixed manifest has been generated and independently checked for 10,000 unique IDs. It is `/data/linzishu/spatialmapkit/outputs/a02677b5_protein_subquery_v1/query_manifest.json` (split-generator code version `afd09f05bc4c51243a413e3c7bc583e79c6ce72c`). Query coverage is 10,000/208,332 (4.80%). The selection is a dispersed sample across the tissue, not a contiguous ROI or whole-chip run.
4. For reporting coverage, define a 10×10 grid using decile edges of x and y coordinates from the full eligible universe. A pre-run simulation with the frozen seed placed at least 20 sampled query cells in 82 of 100 bins; the remaining bins are reported as unsupported, never silently filled or omitted from the coverage denominator.

This design fixes the subquery independently of measured protein and method outputs. Any change to the seed, eligible ID universe, or sample size creates a new split and requires a new evaluation record.

## Reference and feature admission

- The seven GEO count matrices were downloaded after this design was committed (about 212 MiB on disk). Keep their raw Matrix Market values and ordered axes; do not use the tutorial's normalized H5AD as the count source.
- Audit for each GSM: matrix dimensions against barcode and feature files, unique cell IDs within that GSM, integer nonnegative counts, Gene Expression and Antibody Capture feature types, and a row for each barcode in both measured assays. Record per-library paired-cell counts and zero-total ADT rows; do not equate zero observed ADT counts with a missing assay or silently remove those cells. Apply only a separately declared source/QC exclusion rule.
- Use the 37 target labels common to all seven feature tables and the official SAW mouse panel as the candidate target set: `CD24`, `CD25`, `CD62L`, `CD54`, `CD83`, `CD68`, `CX3CR1`, `CD4`, `CD5`, `CD8a`, `CD23`, `CD29`, `CD38`, `CD45`, `CD49d`, `CD69`, `CD86`, `CD106`, `CD19`, `CD11c`, `CD73`, `FceRIa`, `IgD`, `CD36`, `XCR1`, `CD48`, `CD102`, `CD137`, `CD43`, `CD49f`, `CD63`, `CD11a`, `IgM`, `CD103`, `CD20`, `CD71` and `CD41`.
- For the candidate crosswalk, normalize only declared display-name syntax: case-fold; remove an `ADT_` prefix, `_TotalA`/`_TotalSeqC` suffix, and trailing `_A` plus digits. Compare the result to official panel `PIDName`. Retain original feature IDs and names. Do not infer clone identity from a normalized name. Exclude isotype controls from the 37-target evaluation.
- Before mapping, verify that every candidate target has an unambiguous source feature in all seven matrices and one corresponding spatial PIDName, and that each target has measured counts in both reference and spatial sources. If any target is absent, duplicated ambiguously, or has a zero total across a source, stop admission and revise this design before seeing method results. A clone/catalog/oligo crosswalk is not yet complete; report the assay comparison as target-label matched and identify that limitation.
- RNA feature linking, matrix orientation, selected sample metadata, and raw paired protein values must pass source audits before any method is run. The evaluator receives spatial protein values separately from mapping inputs.

## Mapping and evaluation protocol

- Task: `cell_unique`, 10,000 spatial query cells, a reference pool capped by the audited paired cells, and no repeated reference IDs. Mapping input is RNA only. Protein features and values remain evaluator-only.
- Candidate methods, if their frozen inputs and adapters pass preflight: Pearson and Cosine as transparent score baselines; adapted Tangram and the existing scVI representation/score route as experimental candidates. Preserve each method's native scores, supported candidate edges, adaptation steps, failures, and resources. This study does not qualify any method for recommendation by itself.
- Use the same selected query IDs, reference pool, shared RNA feature support, and `cell_unique` feasibility check for every method. If the method's allowed edge graph cannot support a complete one-to-one assignment, record an explicit failure; do not expand edges or duplicate references to rescue the run.
- For each of the 37 target proteins, convert measured counts to a within-cell centered log-ratio over this same 37-feature panel, separately for reference and spatial cells. Transfer the assigned reference-cell protein vector, then aggregate predicted and measured values by the frozen 10×10 spatial bins. Compute per-target Spearman correlation across bins with at least 20 selected query cells. Report all 37 values, median and interquartile range, number of evaluable bins, and undefined metrics. This tests spatial pattern transfer, not per-cell identity.
- Include a fixed-seed random one-to-one reference assignment control over the same query and reference sets. Report transfer metrics per target and coverage; do not collapse assignment identity, spatial pattern, technical fidelity, and resource use into one score.
- Preserve an evaluator-only manifest of feature links, selected cells, bin edges, minimum bin support, transforms, and metric definitions. Report selected-cell coverage (4.80%), spatial-bin coverage, reference library composition, every failed/undefined target, method adaptation facts, wall time, CPU, and peak memory.

## Stop conditions and next action

The source matrix and target-feature preflight passed, and the exact query manifest is frozen. Before method execution, materialize a paired reference from the seven raw matrices using the common stable RNA ID intersection and the audited 37 target features; audit the resulting rows and values against the source matrices. Then freeze the run configurations, method-specific resource budget, and evaluator input separation. A successful subquery remains limited to its 10,000 dispersed cells and 37 target labels; it does not resolve the full-chip reference deficit or the project's two-independent-source requirement.

## Sources

- [A02677B5 official Stereo-CITE sample page](https://www.stomics.tech/col1177)
- [SAW mouse protein panel specification](https://stereotoolss-organization.gitbook.io/saw-user-manual-v8.2/tutorials/preparation-of-reference/set-protein-panels)
- [GSE186078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186078) and its seven GSM records listed in `METHOD_SELECTION.md`
- [STOmics validated TotalSeq-A antibody list](https://enfile.stomics.tech/Stereo-CITE%20Validated%20TotalSeq-A%20antibody%20list.pdf)
