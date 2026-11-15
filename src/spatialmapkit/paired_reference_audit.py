"""Independent source-axis and sparse-value audit of paired 10x MTX exports."""
import gzip
from pathlib import Path

import anndata as ad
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
    matrix_path = source / "matrix.mtx.gz"
    with gzip.open(matrix_path, "rt", encoding="utf-8") as stream:
        if stream.readline().strip().lower() != "%%matrixmarket matrix coordinate integer general":
            raise ContractError("unexpected source matrix format")
        line = next((x for x in stream if not x.startswith("%")), "")
        try:
            features, cells, entries = map(int, line.split())
        except ValueError as exc:
            raise ContractError("invalid source matrix dimensions") from exc
    estimate = entries * 64 + (features + cells) * 256 + 256 * 1024**2
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("paired source audit exceeds declared memory")
    barcodes = pd.read_csv(source / "barcodes.tsv.gz", sep="\t", header=None, dtype=str)[0].tolist()
    feature_table = pd.read_csv(source / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False)
    if feature_table.shape != (features, 3) or len(barcodes) != cells or len(set(barcodes)) != cells:
        raise ContractError("source feature or barcode axes are invalid")
    with gzip.open(matrix_path, "rb") as stream:
        with threadpool_limits(limits=1):
            matrix = sparse.csr_matrix(io.mmread(stream).T)
    if matrix.shape != (cells, features) or matrix.nnz != entries:
        raise ContractError("source matrix dimensions or entry count disagree")
    summary = {}
    for name, kind in (("rna", "Gene Expression"), ("protein", "Antibody Capture")):
        indices = np.flatnonzero(feature_table[2].to_numpy() == kind)
        expected_ids = feature_table.iloc[indices, 0].tolist()
        data = ad.read_h5ad(output / f"reference_{name}.h5ad")
        if (data.obs_names.tolist() != barcodes or data.var_names.tolist() != expected_ids or
                data.var["source_name"].tolist() != feature_table.iloc[indices, 1].tolist()):
            raise ContractError(f"{name} source IDs or feature names differ")
        difference = matrix[:, indices] - sparse.csr_matrix(data.X)
        if difference.nnz and np.any(difference.data != 0):
            raise ContractError(f"{name} values differ from source")
        summary[name] = {"cells": data.n_obs, "features": data.n_vars, "all_values_exact": True}
    result = {"code_version": code_identity(), "source": str(source.resolve()), "assays": summary,
              "all_barcodes_and_feature_axes_exact": True, "source_entries": entries,
              "estimated_working_bytes": estimate, "spatial_pairing_verified": False}
    write_json(report, result)
    return result
