"""ID-safe observed-data loading and paired measured-modality transfer."""
from pathlib import Path
import json

import anndata as ad
import h5py
import numpy as np
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .matching import checked_ids


def read_matrix(path):
    data = ad.read_h5ad(Path(path))
    checked_ids(data.obs_names.tolist(), "observations")
    checked_ids(data.var_names.tolist(), "features")
    payload = data.X.data if sparse.issparse(data.X) else np.asarray(data.X)
    if not np.isfinite(payload).all() or (payload < 0).any():
        raise ContractError("measured input must contain finite nonnegative values")
    return data


def matrix_shape(path):
    data = ad.read_h5ad(path, backed="r")
    try:
        return data.shape
    finally:
        data.file.close()


def matrix_storage(path):
    """Read only X metadata for a conservative in-memory sparse/dense representation bound."""
    shape = matrix_shape(path)
    with h5py.File(path, "r") as handle:
        matrix = handle["X"]
        encoding = matrix.attrs.get("encoding-type", "array")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        is_sparse = encoding in {"csr_matrix", "csc_matrix"}
        entries = int(matrix["data"].size) if is_sparse else int(shape[0]) * int(shape[1])
    # Include raw/count, float64 working, normalization and index copies.
    return {"shape": shape, "sparse": is_sparse, "stored_entries": entries,
            "working_bytes": entries * (64 if is_sparse else 32) + sum(shape) * 64}


def import_10x_reference(source, output, *, memory_gib=4, cells_csv=None):
    """Import the complete original Gene Expression axis from a 10x HDF5 matrix."""
    source, output = Path(source).resolve(), Path(output).resolve()
    if not source.is_file() or output.exists() or not output.parent.is_dir():
        raise ContractError("source must exist and output must be new with an existing parent")
    if not isinstance(memory_gib, (int, float)) or isinstance(memory_gib, bool) or not np.isfinite(memory_gib) or memory_gib <= 0:
        raise ContractError("memory_gib must be finite and positive")
    import pandas as pd
    from .workflow import write_json
    with h5py.File(source, "r") as handle:
        matrix = handle["matrix"]
        shape = tuple(int(value) for value in matrix["shape"][:])
        estimated = int(matrix["data"].size) * 64 + sum(shape) * 256 + 256 * 1024**2
        if estimated > memory_gib * 1024**3:
            raise ResourceLimit("10x reference exceeds declared memory estimate")
        cells = checked_ids(matrix["barcodes"].asstr()[:].tolist(), "10x barcodes")
        feature_group = matrix["features"]
        ids = feature_group["id"].asstr()[:].tolist()
        names = feature_group["name"].asstr()[:].tolist()
        kinds = feature_group["feature_type"].asstr()[:].tolist()
        if shape != (len(ids), len(cells)) or len(names) != len(ids) or len(kinds) != len(ids):
            raise ContractError("10x feature or barcode axes do not match matrix")
        positions = [i for i, kind in enumerate(kinds) if kind == "Gene Expression"]
        selected_ids = checked_ids([ids[i] for i in positions], "10x gene IDs")
        values = matrix["data"][:]
        if not np.isfinite(values).all() or (values < 0).any():
            raise ContractError("10x counts must be finite and nonnegative")
        original = sparse.csc_matrix((values, matrix["indices"][:], matrix["indptr"][:]), shape=shape).T.tocsr()[:, positions]
    obs = pd.DataFrame(index=list(cells))
    coordinates = None
    if cells_csv is not None:
        cells_csv = Path(cells_csv).resolve()
        if not cells_csv.is_file():
            raise ContractError("Xenium cells CSV must exist")
        metadata = pd.read_csv(cells_csv, compression="infer", usecols=["cell_id", "x_centroid", "y_centroid"])
        metadata_ids = checked_ids(metadata["cell_id"].astype(str).tolist(), "10x cell metadata IDs")
        if metadata_ids != cells:
            raise ContractError("Xenium cells CSV must match the complete ordered HDF5 barcode axis")
        coordinates = metadata[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float64)
        if not np.isfinite(coordinates).all():
            raise ContractError("Xenium cells CSV centroids must be finite")
        obs = metadata.drop(columns=["x_centroid", "y_centroid"])
        obs.index = list(cells)
    result = ad.AnnData(original, obs=obs,
        var=pd.DataFrame({"source_name": [names[i] for i in positions],
                          "feature_type": [kinds[i] for i in positions]}, index=list(selected_ids)))
    if coordinates is not None:
        result.obsm["spatial"] = coordinates
    output.mkdir()
    try:
        result.write_h5ad(output / "reference_rna.h5ad")
        written = ad.read_h5ad(output / "reference_rna.h5ad")
        if written.obs_names.tolist() != list(cells) or written.var_names.tolist() != list(selected_ids) or (written.X != original).nnz:
            raise ContractError("written reference differs from original source axis or values")
        report = {"status": "completed", "source": str(source), "cells": len(cells), "gene_features": len(selected_ids),
            "source_feature_types": sorted(set(kinds)), "excluded_non_gene_features": len(ids) - len(positions),
            "coordinates_imported": coordinates is not None,
            "original_counts_and_axes_roundtrip": True, "estimated_working_bytes": estimated,
            "claim": "full original Gene Expression reference; identity and sample correspondence not inferred"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__, "message": str(exc)})
        raise


def transfer_paired(result, modality, *, modality_name, paired_reference_ids=None):
    """Select measured rows by stable paired reference IDs, never by row position."""
    source_ids = checked_ids(paired_reference_ids if paired_reference_ids is not None
                             else modality.obs_names.tolist(), "paired reference IDs")
    if len(source_ids) != modality.n_obs:
        raise ContractError("paired identity axis length does not match modality")
    if modality_name not in {"rna", "atac", "protein"}:
        raise ContractError("supported measured modalities: rna, atac, protein")
    lookup = {name: i for i, name in enumerate(source_ids)}
    missing = [name for name in result.reference_ids if name not in lookup]
    if missing:
        raise ContractError(f"paired modality lacks {len(missing)} selected reference identities")
    selected = modality[[lookup[name] for name in result.reference_ids], :].copy()
    selected.obs["reference_id"] = list(result.reference_ids)
    selected.obs["spatial_id"] = list(result.spatial_ids)
    selected.obs_names = [f"assignment:{i}" for i in range(selected.n_obs)]
    spatial_units = list(dict.fromkeys(result.spatial_ids))
    if result.task == "spot_capacity" and isinstance(result.provenance.get("capacities"), dict):
        spatial_units = list(result.provenance["capacities"])
    selected.uns["spatialmapkit_transfer"] = {"modality": modality_name,
        "value_semantics": "selected_original_measurements", "generated_values": False,
        "task": result.task, "expected_spatial_ids": spatial_units}
    assignment_provenance = dict(result.provenance)
    if isinstance(assignment_provenance.get("native_score_manifest"), dict):
        # H5AD cannot serialize the manifest's list of structured instance records.
        assignment_provenance["native_score_manifest"] = json.dumps(
            assignment_provenance["native_score_manifest"], ensure_ascii=False, allow_nan=False)
    selected.uns["spatialmapkit_assignment"] = assignment_provenance
    if "feature_holdout" in result.provenance:
        selected.uns["spatialmapkit_transfer"]["feature_holdout"] = result.provenance["feature_holdout"]
    feature_split = modality.uns.get("spatialmapkit_feature_split")
    if isinstance(feature_split, dict):
        selected.uns["spatialmapkit_transfer"].update(
            feature_split_id=feature_split.get("split_id"),
            feature_split_role=feature_split.get("role"),
            matching_features=list(map(str, feature_split.get("matching_features", []))),
            heldout_features=list(map(str, feature_split.get("heldout_features", []))))
    return selected


def common_expression(spatial, reference):
    genes = [g for g in spatial.var_names if g in reference.var_names]
    if len(genes) < 2:
        raise ContractError("at least two explicitly shared features required")
    return spatial[:, genes].X, reference[:, genes].X, genes
