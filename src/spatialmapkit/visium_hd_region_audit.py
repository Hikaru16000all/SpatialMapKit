"""Independently compare an extracted region with original 10x counts and positions."""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pyarrow.dataset as ds

from .errors import ContractError
from .workflow import code_identity, write_json


def audit_region(source, imported, report):
    source, imported, report = map(Path, (source, imported, report))
    if report.exists() or not report.parent.is_dir():
        raise ContractError("audit report must be new with an existing parent")
    data = ad.read_h5ad(imported)
    if not data.obs_names.is_unique or not data.var_names.is_unique:
        raise ContractError("imported bin and feature IDs must be unique")
    data.X = data.X.tocsr()
    data.X.sort_indices()
    expected = {name: i for i, name in enumerate(data.obs_names)}
    found = set()
    with h5py.File(source / "filtered_feature_bc_matrix.h5", "r") as f:
        m = f["matrix"]
        if list(m["features/id"][:].astype(str)) != list(data.var_names):
            raise ContractError("imported feature order differs from source")
        pointers = m["indptr"][:]
        barcode_ds = m["barcodes"]
        for start in range(0, len(barcode_ds), 10000):
            end = min(start + 10000, len(barcode_ds))
            barcodes = barcode_ds[start:end].astype(str)
            selected = [(start + i, expected[name]) for i, name in enumerate(barcodes) if name in expected]
            if not selected:
                continue
            lo, hi = int(pointers[selected[0][0]]), int(pointers[selected[-1][0] + 1])
            source_indices, source_values = m["indices"][lo:hi], m["data"][lo:hi]
            for source_col, row in selected:
                if row in found:
                    raise ContractError("source contains duplicate selected barcode")
                found.add(row)
                first, last = int(pointers[source_col]) - lo, int(pointers[source_col + 1]) - lo
                order = np.argsort(source_indices[first:last])
                a, b = data.X.indptr[row:row + 2]
                if (not np.array_equal(source_indices[first:last][order], data.X.indices[a:b]) or
                        not np.array_equal(source_values[first:last][order], data.X.data[a:b])):
                    raise ContractError(f"count mismatch for imported bin {data.obs_names[row]}")
    if len(found) != data.n_obs:
        raise ContractError("some imported bins are absent from source counts")
    bounds = data.uns["spatialmapkit_input"]["region_xyxy_half_open"]
    x0, y0, x1, y1 = bounds
    query = ((ds.field("pxl_col_in_fullres") >= x0) & (ds.field("pxl_col_in_fullres") < x1) &
             (ds.field("pxl_row_in_fullres") >= y0) & (ds.field("pxl_row_in_fullres") < y1))
    positions = ds.dataset(source / "tissue_positions.parquet", format="parquet").to_table(filter=query, use_threads=False).to_pandas()
    if positions.barcode.duplicated().any():
        raise ContractError("duplicate source position barcode")
    positions = positions.set_index("barcode")
    if not set(data.obs_names) <= set(positions.index):
        raise ContractError("some imported bins are absent from source positions")
    coords = positions.loc[data.obs_names, ["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy()
    if not np.array_equal(coords, data.obsm["spatial"]):
        raise ContractError("source coordinates do not match imported coordinates")
    if not np.array_equal(coords - [x0, y0], data.obsm["region_pixels"]):
        raise ContractError("region-relative coordinates do not match source coordinates")
    result = {"code_version": code_identity(), "all_imported_counts_exact": True, "all_imported_ids_found": True,
              "feature_order_exact": True, "original_and_region_coordinates_exact": True,
              "audited_bins": data.n_obs, "audited_features": data.n_vars,
              "position_records_in_region": len(positions), "image_to_bin_registration_verified": False}
    write_json(report, result)
    return result
