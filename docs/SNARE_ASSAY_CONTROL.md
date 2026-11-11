# Real paired-assay control: GSE126074

This task uses the six original GEO processed aggregate SNARE-seq files named `GSE126074_AdBrainCortex_SNAREseq_cDNA.{barcodes.tsv,genes.tsv,counts.mtx}.gz` and `GSE126074_AdBrainCortex_SNAREseq_chromatin.{barcodes.tsv,peaks.tsv,counts.mtx}.gz`. Official source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126074 . Existing source files are reused without modification; no hashes are computed. This is internal validation, not a redistribution license determination.

The fixed `snare_control` operation checks integer Matrix Market schema, axis lengths, nonnegative counts, unique original feature/cell IDs and exact complete RNA/ATAC barcode-set agreement. It aligns ATAC by actual barcode IDs, preserves every reference cell and native gene/peak feature, and checks written H5AD values/axes against the complete loaded sources. It does not silently intersect, filter, normalize, binarize or relabel a feature registry. Native called peaks are retained; they are not a train-only peak registry for independent testing.

`query_cells` explicitly selects the first N source RNA rows as an assay control, renames only query observation IDs, and retains the full reference pool. It invents no spatial coordinates. The query RNA is an exact copy and the same cells remain in the reference pool: identity agreement and ATAC recovery therefore test wiring/value preservation, **not spatial accuracy, modality prediction skill, generalization, or recommended-method superiority**. The aggregate cannot supply independent donor/replicate splits from these six files alone. Original barcodes/paired observed ATAC truth are stored in a separate evaluator directory and never passed into the mapping configuration.

The operation shares the existing CPU/RSS/time/disk supervisor, durable jobs and MCP root confinement. All six source paths are declared for path checks. On gs150, preparation, mapping and evaluation remain inside `/data/linzishu/spatialmapkit`. Example preparation budget is 8 GiB, one CPU, 600 seconds, 2 GiB output; full sparse expression and all-reference dense scores are still accounted for at mapping preflight.

```text
spatialmapkit submit examples/paired_assay/snare_control_linux.json --operation snare_control --job-directory NEW_PREPARATION_JOB
spatialmapkit submit /data/linzishu/spatialmapkit/data/snare_assay_control_v1/mapping.json --job-directory NEW_MAPPING_JOB
spatialmapkit benchmark-evaluate /data/linzishu/spatialmapkit/data/snare_assay_control_v1/evaluate.json --output NEW_REPORT.json
```

Run later stages only after checking the preceding supervised terminal outcome. The evaluator's explicitly declared 1,024 MiB budget covers a 32-query, very wide native ATAC axis; no ATAC peaks are downsampled. Per-feature correlations remain undefined when constant, even in an exact-copy control. MSE and identity coverage have separate meanings.

The preparation/operation tests exercise deliberately reversed paired barcode order, full-pool preservation, evaluator/method input separation, no invented coordinates, rejection of a partially paired source, and MCP source-path escape rejection. They are synthetic fixtures for an actual-data preparation operation, not biological evidence. Real execution evidence is recorded separately in `IMPLEMENTATION_STATUS.md` once verified.
