"""Read original 10x paired RNA/antibody counts without replacing measured values."""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids


def read_paired_10x(path, *, memory_gib=2):
    """Return full RNA and antibody matrices sharing their original barcode order."""
    if not isinstance(memory_gib, (int, float)) or isinstance(memory_gib, bool) or not np.isfinite(memory_gib) or memory_gib <= 0:
        raise ContractError("memory_gib must be finite and positive")
    with h5py.File(Path(path), "r") as handle:
        matrix = handle["matrix"]
        shape = tuple(int(x) for x in matrix["shape"][:])
        estimate = int(matrix["data"].size) * 64 + sum(shape) * 256 + 256 * 1024**2
        if estimate > memory_gib * 1024**3:
            raise ResourceLimit("paired 10x input exceeds declared memory estimate")
        cells = checked_ids(matrix["barcodes"].asstr()[:].tolist(), "original barcodes")
        features = matrix["features"]
        ids = features["id"].asstr()[:].tolist()
        names = features["name"].asstr()[:].tolist()
        kinds = features["feature_type"].asstr()[:].tolist()
        if shape != (len(ids), len(cells)) or len(ids) != len(names) or len(ids) != len(kinds):
            raise ContractError("10x source matrix and axes disagree")
        data = matrix["data"][:]
        if not np.isfinite(data).all() or (data < 0).any():
            raise ContractError("10x source measurements must be finite and nonnegative")
        values = sparse.csc_matrix((data, matrix["indices"][:], matrix["indptr"][:]), shape=shape).T.tocsr()
    assays = {}
    for output, feature_type in (("rna", "Gene Expression"), ("protein", "Antibody Capture")):
        positions = [i for i, value in enumerate(kinds) if value == feature_type]
        feature_ids = checked_ids([ids[i] for i in positions], f"{output} feature IDs")
        assays[output] = ad.AnnData(values[:, positions].copy(), obs=pd.DataFrame(index=list(cells)),
            var=pd.DataFrame({"source_name": [names[i] for i in positions], "feature_type": feature_type}, index=list(feature_ids)))
    return assays, {"source": str(Path(path).resolve()), "cells": len(cells),
        "rna_features": assays["rna"].n_vars, "protein_features": assays["protein"].n_vars,
        "other_feature_types": sorted(set(kinds) - {"Gene Expression", "Antibody Capture"}),
        "estimated_working_bytes": estimate, "pairing": "same original 10x barcode axis",
        "claim": "original measured counts; no independent spatial or biological accuracy claim"}
