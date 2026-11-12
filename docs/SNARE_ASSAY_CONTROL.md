# Real paired-assay control: GSE126074

This task uses the six original GEO processed aggregate SNARE-seq files named `GSE126074_AdBrainCortex_SNAREseq_cDNA.{barcodes.tsv,genes.tsv,counts.mtx}.gz` and `GSE126074_AdBrainCortex_SNAREseq_chromatin.{barcodes.tsv,peaks.tsv,counts.mtx}.gz`. Official source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126074 . Existing source files are reused without modification; no hashes are computed. This is internal validation, not a redistribution license determination.

The measured source objects are **nuclei**, not complete spatial cells: [original SNARE-seq paper](https://www.nature.com/articles/s41587-019-0290-0). Generic mapping field names such as `reference_cells` describe the software axis and do not change that biological unit.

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

## Verified Linux execution

Preparation and mapping used clean source commit `ba3907e`, `runtime/core-py312`, and detached jobs `jobs/snare-control-prepare-v1` and `jobs/snare-control-mapping-v1`. Source, prepared data and all outputs remain under the authorized project root.

| Stage | Actual evidence |
|---|---|
| Complete preparation | 10,309 paired nuclei; 33,160 original RNA features / 9,805,813 nonzeros; 244,544 original ATAC peaks / 25,461,864 nonzeros; complete written count/axis roundtrip passed |
| Preparation resources | 105.69 s, sampled process-tree peak 1,255,010,304 bytes, one enforced CPU, 457,532,902 output bytes, exit 0 / no termination |
| Full-reference unique mapping | 32 explicitly selected control queries, all 10,309 references and all 33,160 shared genes retained, 32 distinct selected reference identities, measured ATAC output retained |
| Mapping resources | 76.48 s, sampled process-tree peak 772,145,152 bytes, one enforced CPU, 20,856,842 output bytes, exit 0 / no termination; preflight estimate 2,816,945,728 bytes |
| Separate evaluator | `outputs/snare-control-evaluation-v1.json`: identity 32/32, ATAC MSE 0, 74,904 defined Pearson features (mean 1), 169,640 undefined of 244,544 total peaks, no evaluation errors |
| Evaluator resources | `logs/snare-control-evaluation-v1.log`: external 600 s timeout not reached, wall 226.47 s, `/usr/bin/time` maximum RSS 354,688 KiB, exit 0. This is command-level measurement, not the mapping supervisor's process-tree sampling or a hard memory quota. |
| Detection-metric evaluator-only rerun | `outputs/snare-control-evaluation-detection-v1.json`: all 244,544 ATAC peaks retained; 74,904 AP/AUROC-defined and 169,640 undefined; mean AP 1.0 and mean AUROC 1.0 on defined peaks. This expected perfect self-control validates metric wiring only; query nuclei and observed paired ATAC are not independent. |

Prepared artifacts are `data/snare_assay_control_v1`, mapping artifacts its `mapping_cosine` directory. The original evaluation report's generic metric wording refers to spatial cells; this control is explicitly nonspatial. Subsequent metric wording says query units and requires dataset evidence for spatial provenance. The original report is preserved. Perfect self-control scores are expected from copied query RNA and paired original ATAC, and must not enter a scientific method ranking as independent accuracy evidence. Real spatial/reference-independent qualification and RNA/protein cases remain required.
