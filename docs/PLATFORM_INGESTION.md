# Platform ingestion and evidence

`inspect-platform CONFIG` and `import-platform CONFIG` use the same RAM/time/disk supervisor as mapping. Native readers are pinned to `spatialdata-io==0.7.1`; SpatialData is pinned/tested at 0.8.0 in the platform development environment. Their presence is not proof that every platform/export combination is qualified.

Import configurations require `schema_version: 1`, `platform`, `source`, new `output`, `dataset_id`, `export_version`, `spatial_unit` (`cell`/`spot`/`bin`), `coordinate_unit` (`micrometer`/`pixel`/`source_unit`), `coordinate_system`, and `estimated_memory_gib`. Optional keys are `reader_options`, `table_key`, `coordinate_key`, `feature_id_column`, `save_spatialdata` (default true) and `budget`. Relative paths resolve against the configuration. Reader options are restricted per platform.

Native entrypoints exist for `visium`, `visium_hd`, `xenium`, `cosmx`, `merscope` (MERFISH), and `stereoseq`, plus `generic_h5ad` and existing `spatialdata` Zarr inputs. HD defaults explicitly to binned mode; segmented-cell mode must be requested and spatial units must agree. Stereo-seq currently uses the upstream cellbin-table reader, not arbitrary bin files. Multiple tables require an explicit `table_key`.

The canonical `spatial.h5ad` validates unique observation/feature IDs, finite nonnegative measurements and aligned finite x/y[/z] coordinates. Original `gene_ids` become the default stable feature axis when provided; upstream display names remain in `var['reader_feature_name']`. Duplicate stable IDs fail rather than being renamed. CosMx uses `obsm['global']` by default, avoiding cross-FOV local-coordinate overlap. Coordinate calibration is declared provenance until independently checked; the importer does not infer physical units or transform values silently. The original SpatialData remains separately available with its image/label/shape/point transformations.

## Real qualified example: Visium Space Ranger 1.1.0

Existing local official V1 Adult Mouse Brain assets were read without modifying the source or copying the original 21 MB count matrix. `stage-visium` safely unpacked only the 9.2 MB spatial asset archive, rejecting traversal, links, non-spatial paths and oversized expansion before extraction. The count path remains an external original-file reference.

An upstream Visium regex interprets Windows backslashes in absolute count paths. The caller now passes the equivalent forward-slash path; no third-party source or measurements changed. First failed import remains in `runtime/visium_coronal_v1_imported`; successful retry is `runtime/visium_coronal_import_v2`.

Actual result: 2,702 spots × 32,285 genes, high/low-resolution images, spot shapes, table and saved SpatialData Zarr. Worker wall 9.95 s; sampled peak RSS 632,565,760 bytes; output 169,482,700 bytes. Source `matrix` HDF5 attributes explicitly identify `spaceranger-1.1.0`.

`audit-10x-import` independently reads original 10x arrays and position CSV. `runtime/visium_coronal_import_v2/source_audit.json` proves complete original barcode order, exact original counts, stable feature IDs and x/y positions. It does not prove region labels, biological accuracy, segmentation, or compatibility with other export versions. Full-resolution TIFF was not requested; high/low-resolution archive images were retained.

## Real Xenium cell export: xenium-1.4.0.6

Existing official breast-preview Sample 2 assets were reused from `E:\Benchmarking\reference\visium\10x_xenium_preview_xenium`. The source `experiment.xenium` identifies `analysis_sw_version: xenium-1.4.0.6`, a prototype instrument, and a declared 0.2125 µm/pixel. The [official preview description](https://marketo-preview.10xgenomics.com/cn/products/xenium-in-situ/preview-dataset-human-breast) identifies Sample 2 reanalysis as XOA 1.4.0 and lists CC BY 4.0. This prototype/export qualification does not establish support for every current Xenium release.

`stage-xenium --archive ORIGINAL_ZIP --output NEW_DIRECTORY --dataset-id ID` stages six exact original members (266,583,668 bytes), requiring a new output and bounded expansion. It retains the entire cell matrix, cell metadata, `cells.zarr.zip` and cell/nucleus boundary parquet. Images and transcripts are deliberately excluded; raster labels are not loaded. No cells are subsampled. The generated configuration selects RNA (`gex_only: true`): all 288 Gene Expression features of the source's 541 total features, with controls excluded explicitly by the native reader.

The local 4 GiB estimate was blocked by available RAM before output creation. Identical declared limits were then used on gs150 through a detached typed platform job. `outputs/xenium_breast_linux_v1` imported all 142,272 cells; its independent `source_audit.json` passed exact original values, complete RNA feature order, cell IDs and centroids. That first output preserves the upstream warning: a table annotating unloaded `cell_labels` despite retaining cell polygons.

The metadata-only [annotation adapter](XENIUM_ADAPTATION.md) checks complete source cell IDs and links to the retained `cell_boundaries` instead. New output `outputs/xenium_breast_linux_v2` at source commit `a8c21af` completed with both polygon elements and an explicit adapter record: wall 21.89 s, sampled peak tree RSS 959,078,400 bytes, one enforced CPU, worker exit 0, no termination, 114,505,229 output bytes. Existing v1 was not overwritten. Configuration: `examples/platforms/xenium_breast_preview_sample2.json`.

Use `audit-xenium-import --source STAGED_DIRECTORY --imported OUTPUT/spatial.h5ad --spatialdata OUTPUT/spatialdata.zarr --output NEW_REPORT.json` for independent full count/axis/centroid auditing plus every retained cell/nucleus polygon vertex, source pixel transform and saved table/polygon link. Source segmentation correctness and physical calibration remain unverified even when preservation passes. Audit tests deliberately alter a count, coordinate, feature coverage, polygon vertex and transform to verify rejection.

The actual v2 `source_audit.json`, generated at audit code `cb81dfa`, passed all original RNA values, axes and centroids, plus every vertex/ID of 142,272 cell and 142,272 nucleus polygons, both source µm-to-global-pixel transforms and the persisted cell-table association. It also records **65 invalid source cell polygons and 57 invalid source nucleus polygons**, preserved without repair, filtering or score embellishment. The audit process terminated after writing the complete report; its log is `logs/xenium-breast-audit-v2.log`. Source geometry preservation is qualified for this cell-stage export; biological segmentation accuracy remains unknown.

## Still required

Visium HD, Stereo-seq, CosMx and MERFISH/MERSCOPE still need representative real-export qualification. Xenium image/molecule/raster loading, newer export versions and independent segmentation quality remain separate cases. Generic/synthetic tables are not substitutes. Platform reading does not itself qualify a dataset/reference pairing for a benchmark, establish donor independence, or authorize using annotation columns as method inputs.
