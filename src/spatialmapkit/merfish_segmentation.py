"""Import and audit Cellpose-derived MERFISH cell tables and polygon layers."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from shapely import wkb

from .errors import ContractError, ResourceLimit
from .matching import checked_ids
from .workflow import code_identity, write_json


def import_segmented_merfish(source, output, *, dataset_id, memory_mib=4096):
    source, output = Path(source).resolve(), Path(output).resolve()
    if not source.is_dir() or output.exists() or not output.parent.is_dir():
        raise ContractError("MERFISH source directory must exist and output must be new")
    if not isinstance(dataset_id, str) or not dataset_id.strip():
        raise ContractError("dataset_id is required")
    files = {"counts": source / "cell_by_gene.csv", "metadata": source / "cell_metadata.csv",
             "polygons": source / "cellpose_micron_space.parquet",
             "specification": source / "segmentation_specification.json"}
    if not all(path.is_file() for path in files.values()):
        raise ContractError("MERFISH Cellpose import requires count, metadata, polygon and specification files")
    estimated = sum(path.stat().st_size for path in files.values()) * 12
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("MERFISH segmentation import estimate exceeds memory_mib")
    expression = pd.read_csv(files["counts"])
    metadata = pd.read_csv(files["metadata"])
    polygons = pd.read_parquet(files["polygons"], columns=["ID", "EntityID", "ZIndex", "Geometry", "Type", "ZLevel"])
    if expression.columns[0] != "cell" or "EntityID" not in metadata:
        raise ContractError("MERFISH count/metadata source ID columns are unsupported")
    ids = checked_ids(expression["cell"].astype(str).tolist(), "MERFISH expression EntityIDs")
    metadata_ids = checked_ids(metadata["EntityID"].astype(str).tolist(), "MERFISH metadata EntityIDs")
    if ids != metadata_ids:
        raise ContractError("MERFISH count and cell metadata axes differ in order or coverage")
    geometry_ids = checked_ids(polygons["ID"].astype(str).tolist(), "MERFISH polygon IDs")
    entity_ids = polygons["EntityID"].astype(str)
    if set(entity_ids) != set(ids) or not set(polygons["Type"].dropna().astype(str)) <= {"cell"}:
        raise ContractError("MERFISH polygons must link only to the complete cell EntityID axis")
    if polygons.duplicated(["ID", "ZIndex"]).any():
        raise ContractError("MERFISH polygon ID/ZIndex pairs must be unique")
    geometries = [wkb.loads(value) for value in polygons["Geometry"]]
    if any(geometry.is_empty or geometry.geom_type not in {"Polygon", "MultiPolygon"} for geometry in geometries):
        raise ContractError("MERFISH source geometry must contain nonempty polygons")
    features = checked_ids(expression.columns[1:].astype(str).tolist(), "MERFISH genes")
    values = expression.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ContractError("MERFISH source counts must be finite and nonnegative")
    metadata = metadata.copy()
    metadata.index = pd.Index(ids, name="EntityID")
    coordinates = metadata[["center_x", "center_y"]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    if not np.isfinite(coordinates).all():
        raise ContractError("MERFISH source centroids must be finite")
    obs = metadata.copy()
    obs.index = pd.Index([f"{dataset_id}:{value}" for value in ids], name="cell_id")
    data = ad.AnnData(sparse.csr_matrix(values), obs=obs,
                      var=pd.DataFrame(index=pd.Index(features, name="gene_symbol")))
    data.obsm["spatial"] = coordinates
    specification = json.loads(files["specification"].read_text(encoding="utf-8"))
    versions = specification.get("installed_versions", {})
    data.uns["spatialmapkit_input"] = {
        "dataset_id": dataset_id, "platform": "merfish", "reader": "spatialmapkit_cellpose_entity_table",
        "export_version": "source_segmentation_specification", "spatial_unit": "cell",
        "coordinate_unit": "micrometer", "coordinate_system": "source_cell_centroid_micrometers",
        "source_coordinate_key": "spatial", "coordinate_calibration_status": "source_declared_not_independently_calibrated",
        "feature_id_source": "cell_by_gene.csv columns", "segmentation_provenance": "source_provided_cellpose_polygons",
        "segmentation_versions": versions, "source_EntityID_column": "EntityID",
        "source_polygon_ID_column": "ID", "source_z_layers": sorted(int(value) for value in polygons["ZIndex"].unique()),
        "code_version": code_identity()}
    output.mkdir()
    data.write_h5ad(output / "spatial.h5ad")
    # Keep the original cell IDs and each z-layer geometry; no merge or repair.
    polygons.to_parquet(output / "cell_boundaries.parquet", index=False)
    report = {"status": "completed", "platform": "merfish", "segmentation_method": "source Cellpose output",
        "cells": len(ids), "features": len(features), "polygon_rows": len(geometry_ids),
        "unique_polygon_ids": len(set(geometry_ids)), "unique_cell_entities_with_polygons": len(set(entity_ids)),
        "z_layers": sorted(int(value) for value in polygons["ZIndex"].unique()),
        "installed_versions": versions, "estimated_working_bytes": estimated,
        "geometry_scope": "source-provided multi-z cell polygons; no raster masks or images imported",
        "claim": "source RNA counts, centroids, metadata and linked Cellpose polygon layers preserved; not segmentation accuracy"}
    write_json(output / "result.json", report)
    return report


def audit_segmented_merfish(source, imported, boundaries, *, memory_mib=4096):
    source, imported_path, boundaries_path = Path(source).resolve(), Path(imported).resolve(), Path(boundaries).resolve()
    counts_path = source / "cell_by_gene.csv"
    metadata_path = source / "cell_metadata.csv"
    geometry_path = source / "cellpose_micron_space.parquet"
    estimated = (counts_path.stat().st_size + metadata_path.stat().st_size + geometry_path.stat().st_size) * 12
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("MERFISH segmentation audit estimate exceeds memory_mib")
    expression = pd.read_csv(counts_path)
    metadata = pd.read_csv(metadata_path)
    source_geometry = pd.read_parquet(geometry_path, columns=["ID", "EntityID", "ZIndex", "Geometry", "Type", "ZLevel"])
    observed_geometry = pd.read_parquet(boundaries_path)
    data = ad.read_h5ad(imported_path)
    try:
        ids = checked_ids(expression["cell"].astype(str).tolist(), "MERFISH source EntityIDs")
        expected_obs = [f"{data.uns['spatialmapkit_input']['dataset_id']}:{value}" for value in ids]
        if data.obs_names.tolist() != expected_obs or data.var_names.tolist() != expression.columns[1:].astype(str).tolist():
            raise ContractError("MERFISH imported cell or feature axes differ from source")
        if tuple(metadata["EntityID"].astype(str).tolist()) != ids:
            raise ContractError("MERFISH source metadata axis differs from expression IDs")
        coordinates = metadata[["center_x", "center_y"]].to_numpy(dtype=float)
        if not np.array_equal(coordinates, data.obsm.get("spatial")):
            raise ContractError("MERFISH imported centroids differ from source metadata")
        for start in range(0, len(ids), 256):
            expected = sparse.csr_matrix(expression.iloc[start:start + 256, 1:].apply(pd.to_numeric).to_numpy())
            actual = sparse.csr_matrix(data.X[start:start + 256])
            if (expected - actual).nnz:
                raise ContractError(f"MERFISH imported counts differ from source rows {start}:{start+256}")
        columns = ["ID", "EntityID", "ZIndex", "Geometry", "Type", "ZLevel"]
        if observed_geometry[columns].shape != source_geometry.shape:
            raise ContractError("MERFISH imported polygon table shape differs from source")
        for column in columns:
            if observed_geometry[column].tolist() != source_geometry[column].tolist():
                raise ContractError(f"MERFISH imported polygon column {column} differs from source")
        return {"status": "passed", "cells": len(ids), "features": data.n_vars,
            "exact_counts": True, "complete_ordered_cell_and_feature_axes": True,
            "exact_cell_metadata_and_centroids": True, "polygon_rows": len(source_geometry),
            "exact_polygon_ID_EntityID_ZIndex_WKB_and_type": True,
            "all_polygon_entities_linked_to_expression_cells": True,
            "estimated_working_bytes": estimated, "memory_mib": memory_mib,
            "claim": "source counts, IDs, centroids and multi-z Cellpose polygon associations preserved; no biological segmentation-accuracy claim"}
    finally:
        data.file.close()
