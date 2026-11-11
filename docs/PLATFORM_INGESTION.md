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

## Still required

Native adapters for the other five platform families need representative real-export validation and version-specific evidence. Generic/synthetic tables are not substitutes. Platform reading does not itself qualify a dataset/reference pairing for a benchmark, establish donor independence, or authorize using annotation columns as method inputs.
