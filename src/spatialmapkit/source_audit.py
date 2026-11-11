"""Original-file value/axis audit for 10x HDF5 imports; no file hashes."""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids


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
