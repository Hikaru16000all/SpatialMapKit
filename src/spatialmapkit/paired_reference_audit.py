"""Independent source-axis and sparse-value audit of paired 10x MTX exports."""
import gzip
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io, sparse
from threadpoolctl import threadpool_limits

from .errors import ContractError, ResourceLimit
from .workflow import code_identity, write_json


def audit_paired_reference(source, output, report, *, memory_mib=512):
    source, output, report = map(Path, (source, output, report))
    if type(memory_mib) is not int or memory_mib < 1 or report.exists() or not report.parent.is_dir():
        raise ContractError("audit needs positive memory and a new report path")
    protein_scaling_factor = None
    if source.is_dir():
        matrix_path = source / "matrix.mtx.gz"
        with gzip.open(matrix_path, "rt", encoding="utf-8") as stream:
            if stream.readline().strip().lower() != "%%matrixmarket matrix coordinate integer general":
                raise ContractError("unexpected source matrix format")
            line = next((x for x in stream if not x.startswith("%")), "")
            try:
                features, cells, entries = map(int, line.split())
            except ValueError as exc:
                raise ContractError("invalid source matrix dimensions") from exc
        barcodes = pd.read_csv(source / "barcodes.tsv.gz", sep="\t", header=None, dtype=str)[0].tolist()
        feature_table = pd.read_csv(source / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False)
        if feature_table.shape != (features, 3) or len(barcodes) != cells or len(set(barcodes)) != cells:
            raise ContractError("source feature or barcode axes are invalid")
        ids = feature_table[0].tolist()
        names = feature_table[1].tolist()
        kinds = feature_table[2].tolist()
        protein_type = "Antibody Capture"
    else:
        with h5py.File(source, "r") as handle:
            matrix_group = handle["matrix"]
            shape = tuple(int(value) for value in matrix_group["shape"][:])
            entries = int(matrix_group["data"].size)
            cells = shape[1]
            features = shape[0]
            barcodes = matrix_group["barcodes"].asstr()[:].tolist()
            feature_group = matrix_group["features"]
            ids = feature_group["id"].asstr()[:].tolist()
            names = feature_group["name"].asstr()[:].tolist()
            kinds = feature_group["feature_type"].asstr()[:].tolist()
            if "protein_scaling_factor" in handle.attrs:
                protein_scaling_factor = float(handle.attrs["protein_scaling_factor"])
            if shape != (len(ids), len(barcodes)) or len(ids) != len(names) or len(ids) != len(kinds):
                raise ContractError("source feature/barcode axes do not match the HDF5 matrix")
            protein_types = {kind for kind in kinds if kind in {"Antibody Capture", "Protein Expression"}}
            if len(protein_types) != 1:
                raise ContractError("paired HDF5 source must declare exactly one supported protein feature type")
            protein_type = next(iter(protein_types))
    estimate = entries * 64 + (features + cells) * 256 + 256 * 1024**2
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("paired source audit exceeds declared memory")
    if source.is_dir():
        with gzip.open(matrix_path, "rb") as stream:
            with threadpool_limits(limits=1):
                matrix = sparse.csr_matrix(io.mmread(stream).T)
    else:
        with h5py.File(source, "r") as handle:
            matrix_group = handle["matrix"]
            source_data = matrix_group["data"][:]
            source_indices = matrix_group["indices"][:]
            source_indptr = matrix_group["indptr"][:]
            if not np.isfinite(source_data).all() or (source_data < 0).any():
                raise ContractError("source matrix values must be finite and nonnegative")
            matrix = sparse.csc_matrix((source_data, source_indices, source_indptr),
                                       shape=(features, cells)).T.tocsr()
    if matrix.shape != (cells, features) or matrix.nnz != entries:
        raise ContractError("source matrix dimensions or entry count disagree")
    summary = {}
    for name, kind in (("rna", "Gene Expression"), ("protein", protein_type)):
        indices = np.flatnonzero(np.asarray(kinds, dtype=object) == kind)
        expected_ids = [ids[i] for i in indices]
        data = ad.read_h5ad(output / f"reference_{name}.h5ad")
        if (data.obs_names.tolist() != barcodes or data.var_names.tolist() != expected_ids or
                data.var["source_name"].tolist() != [names[i] for i in indices]):
            raise ContractError(f"{name} source IDs or feature names differ")
        difference = matrix[:, indices] - sparse.csr_matrix(data.X)
        if difference.nnz and np.any(difference.data != 0):
            raise ContractError(f"{name} values differ from source")
        summary[name] = {"cells": data.n_obs, "features": data.n_vars, "all_values_exact": True}
    result = {"code_version": code_identity(), "source": str(source.resolve()), "assays": summary,
              "all_barcodes_and_feature_axes_exact": True, "source_entries": entries,
              "protein_feature_type": protein_type,
              "protein_value_semantics": ("scaled_mean_protein_intensity" if protein_type == "Protein Expression"
                                          else "antibody_capture_counts"),
              "protein_scaling_factor": protein_scaling_factor,
              "estimated_working_bytes": estimate, "spatial_pairing_verified": False}
    write_json(report, result)
    return result
