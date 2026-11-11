"""Original-file value/axis audit for 10x HDF5 imports; no file hashes."""
from pathlib import Path
import json

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids


def audit_xenium_import(source_directory, imported_path, *, memory_gib=2):
    """Independently compare every original RNA value/ID and centroid, not a sampled check."""
    source = Path(source_directory)
    report = audit_10x_import(source / "cell_feature_matrix.h5", imported_path, memory_gib=memory_gib)
    imported = ad.read_h5ad(imported_path)
    metadata = pd.read_parquet(source / "cells.parquet", columns=["cell_id", "x_centroid", "y_centroid"])
    ids = [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in metadata["cell_id"]]
    if ids != imported.obs_names.tolist():
        raise ContractError("original Xenium metadata cell order differs from imported identities")
    coordinates = metadata[["x_centroid", "y_centroid"]].to_numpy()
    if not np.array_equal(coordinates, imported.obsm["spatial"]):
        raise ContractError("Xenium imported coordinates differ from original cell centroids")
    with h5py.File(source / "cell_feature_matrix.h5", "r") as handle:
        features = handle["matrix/features"]
        ids = features["id"].asstr()[:]
        kinds = features["feature_type"].asstr()[:]
        expected = ids[kinds == "Gene Expression"].tolist()
    if imported.var_names.tolist() != expected:
        raise ContractError("Xenium RNA feature order/coverage differs from original gene-expression axis")
    specs = json.loads((source / "experiment.xenium").read_text(encoding="utf-8"))
    return dict(report, source_software_version=specs.get("analysis_sw_version"),
        coordinates_equal_original=True, all_original_rna_features_preserved=True,
        original_coordinate_unit="micrometer", pixel_size_micrometer_declared=specs.get("pixel_size"),
        calibration_status="source_declared_not_independently_calibrated")


def audit_10x_import(counts_path, imported_path, *, positions_path=None, memory_gib=2):
    imported = ad.read_h5ad(imported_path)
    with h5py.File(counts_path, "r") as handle:
        matrix = handle["matrix"]
        estimated = sum(matrix[key].size * matrix[key].dtype.itemsize for key in ("data", "indices", "indptr")) * 5
        if estimated > memory_gib * 1024**3:
            raise ResourceLimit("original-file audit exceeds declared memory budget")
        original = sparse.csc_matrix((matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
                                     shape=tuple(matrix["shape"][:])).T.tocsr()
        barcodes = matrix["barcodes"].asstr()[:].tolist()
        features = matrix["features"]["id"].asstr()[:].tolist()
        checked_ids(barcodes, "original barcodes")
        checked_ids(features, "original feature IDs")
        software = handle.attrs.get("software_version", "not_recorded")
        if isinstance(software, bytes):
            software = software.decode("utf-8")
    rows, columns = {v: i for i, v in enumerate(barcodes)}, {v: i for i, v in enumerate(features)}
    if imported.obs_names.tolist() != barcodes:
        raise ContractError("imported observation order/coverage differs from original filtered matrix")
    if any(v not in columns for v in imported.var_names):
        raise ContractError("imported features do not use original stable feature IDs")
    selected = original[:, [columns[v] for v in imported.var_names]]
    difference = selected - sparse.csr_matrix(imported.X)
    if difference.nnz and np.any(difference.data != 0):
        raise ContractError("imported measurement values differ from original counts")
    coordinate_match = None
    if positions_path is not None:
        positions = pd.read_csv(positions_path, header=None, index_col=0)
        if str(positions.index[0]) == "barcode":
            positions = pd.read_csv(positions_path, header=0, index_col=0)
            positions = positions[["in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]]
        coordinates = positions.loc[barcodes].iloc[:, [4, 3]].to_numpy(dtype=float)
        coordinate_match = np.array_equal(coordinates, imported.obsm["spatial"])
        if not coordinate_match:
            raise ContractError("imported x/y coordinates differ from original positions")
    return {"status": "passed", "source": str(Path(counts_path).resolve()),
        "imported": str(Path(imported_path).resolve()), "source_software_version": str(software),
        "observations": imported.n_obs, "features": imported.n_vars, "original_features": len(features),
        "all_original_observations_preserved": True, "exact_original_values": True,
        "original_feature_ids": True, "coordinates_equal_original": coordinate_match,
        "claim": "source-value/ID/coordinate preservation; not biological correctness or segmentation accuracy"}
