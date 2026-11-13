"""Independent, bounded comparison of MERSCOPE cell-table imports to CSVs."""
import csv
from itertools import zip_longest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError, ResourceLimit


def audit_merscope_cell_tables(source, imported_path, *, block_rows=2048, memory_mib=512):
    if any(not isinstance(x, int) or isinstance(x, bool) or x <= 0 for x in (block_rows, memory_mib)):
        raise ContractError("block_rows and memory_mib must be positive integers")
    source = Path(source)
    counts_path, metadata_path = source / "cell_by_gene.csv", source / "cell_metadata.csv"
    with counts_path.open(encoding="utf-8-sig", newline="") as stream:
        headers = next(csv.reader(stream))
    if not headers or headers[0] != "cell" or len(headers) != len(set(headers)):
        raise ContractError("MERSCOPE count columns require cell ID and unique feature names")
    features = headers[1:]
    genes = [x for x in features if "blank" not in x.lower()]
    blanks = [x for x in features if "blank" in x.lower()]
    estimated = block_rows * max(len(features), 1) * 32 + 128 * 1024**2
    if estimated > memory_mib * 1024**2:
        raise ResourceLimit("MERSCOPE audit block exceeds declared memory_mib")
    imported = ad.read_h5ad(imported_path, backed="r")
    try:
        ids = imported.obs_names
        if not ids.is_unique or ids.hasnans or imported.var_names.tolist() != genes:
            raise ContractError("MERSCOPE imported IDs or gene axis differ from source")
        if blanks:
            blank_values = imported.obsm.get("blank")
            if not isinstance(blank_values, pd.DataFrame) or blank_values.columns.tolist() != blanks:
                raise ContractError("MERSCOPE blank probes are missing or reordered")
        else:
            blank_values = None
        coords = np.asarray(imported.obsm.get("spatial"))
        if coords.shape != (len(ids), 2):
            raise ContractError("MERSCOPE spatial coordinates missing or malformed")
        count_chunks = pd.read_csv(counts_path, dtype={"cell": str}, chunksize=block_rows)
        metadata_chunks = pd.read_csv(metadata_path, dtype={"EntityID": str},
                                      usecols=["EntityID", "center_x", "center_y"], chunksize=block_rows)
        offset = 0
        for counts, metadata in zip_longest(count_chunks, metadata_chunks):
            if counts is None or metadata is None or len(counts) != len(metadata):
                raise ContractError("MERSCOPE source tables have different cell counts")
            stop = offset + len(counts)
            source_ids = counts["cell"].tolist()
            if source_ids != metadata["EntityID"].tolist() or source_ids != ids[offset:stop].tolist():
                raise ContractError("MERSCOPE source/import cell IDs or order differ")
            expected = counts[genes].to_numpy()
            actual = imported.X[offset:stop]
            if sparse.issparse(actual):
                actual = actual.toarray()
            if not np.array_equal(expected, np.asarray(actual)):
                raise ContractError("MERSCOPE gene counts differ from source")
            if blanks and not np.array_equal(counts[blanks].to_numpy(), blank_values.iloc[offset:stop].to_numpy()):
                raise ContractError("MERSCOPE blank probe counts differ from source")
            if not np.array_equal(metadata[["center_x", "center_y"]].to_numpy(), coords[offset:stop]):
                raise ContractError("MERSCOPE centroids differ from source")
            offset = stop
        if offset != len(ids):
            raise ContractError("MERSCOPE imported cell count differs from source")
        return {"status": "passed", "cells": offset, "genes": len(genes), "blank_probes": len(blanks),
                "exact_ordered_cell_and_gene_axes": True, "exact_gene_and_blank_counts": True,
                "exact_source_centroids": True, "estimated_block_bytes": estimated,
                "claim": "cell tables only; source export version, calibration, geometry and biological accuracy are not established"}
    finally:
        imported.file.close()
