"""ID-safe observed-data loading and paired measured-modality transfer."""
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from .errors import ContractError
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
    selected.uns["spatialmapkit_transfer"] = {"modality": modality_name,
        "value_semantics": "selected_original_measurements", "generated_values": False,
        "task": result.task}
    return selected


def common_expression(spatial, reference):
    genes = [g for g in spatial.var_names if g in reference.var_names]
    if len(genes) < 2:
        raise ContractError("at least two explicitly shared features required")
    return spatial[:, genes].X, reference[:, genes].X, genes
