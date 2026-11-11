# Xenium cell-polygon annotation adapter

Upstream spatialdata-io 0.7.1 creates a table referring to `cell_labels` even when raster loading is explicitly disabled and cell polygons are retained. A real Xenium `xenium-1.4.0.6` import exposed this missing association. Original count/ID/centroid auditing passed, but that alone does not make the saved table's spatial target valid.

`src/spatialmapkit/platforms.py::link_xenium_boundaries` changes only annotation metadata. When the original target is `cell_labels`, no such raster is present, and `cell_boundaries` is loaded, it verifies every explicit table cell ID equals its observation ID and verifies a complete unique ID set against the polygon index. Only then does the supported SpatialData API associate the table with `cell_boundaries` using `cell_id`. Different order is allowed; missing, duplicate or mismatched identities fail without guessing. The original annotation target and change are retained in `uns['spatialmapkit_annotation_adapter']` and `result.json`.

No upstream files, counts, centroid coordinates, boundary vertices, transforms, segmentation algorithms or model outputs are changed. Raster labels, if loaded, keep their native association. Without cell polygons, the original missing target is explicitly reported as retained rather than invented.

`tests/test_platforms.py` exercises reversed polygon order, full ID agreement, geometry preservation and rejection of equal-length mismatched IDs. The first real import `outputs/xenium_breast_linux_v1` remains unchanged, including its warning and independent passing original-file audit. The updated configuration targets a new `v2` output; source geometry and count preservation require their own evidence and are not inferred from this unit test.
