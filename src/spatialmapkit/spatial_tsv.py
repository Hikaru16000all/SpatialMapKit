"""Import feature-by-spatial-unit TSV matrices with source 10x positions."""
import tarfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError
from .matching import checked_ids

_POSITION_COLUMNS = [
    "barcode", "in_tissue", "array_row", "array_col",
    "pxl_row_in_fullres", "pxl_col_in_fullres",
]


def _source_axes(config):
    chunks = pd.read_csv(config["source"], sep="\t", compression="infer",
                         index_col=0, chunksize=1)
    try:
        first_row = next(chunks)
    except StopIteration as exc:
        raise ContractError("spatial TSV has no feature rows") from exc
    observation_ids = checked_ids(first_row.columns.astype(str).tolist(),
                                  "spatial TSV observation IDs")
    if not observation_ids:
        raise ContractError("spatial TSV must contain at least one observation column")
    with tarfile.open(config["coordinate_archive"], mode="r:*") as archive:
        matches = [member for member in archive.getmembers()
                   if member.name == config["coordinate_member"]]
        if len(matches) != 1 or not matches[0].isfile():
            raise ContractError("coordinate archive must contain exactly one declared regular-file member")
        stream = archive.extractfile(matches[0])
        if stream is None:
            raise ContractError("could not read declared coordinate archive member")
        positions = pd.read_csv(stream, header=None, names=_POSITION_COLUMNS,
                                dtype={"barcode": "string"})
    position_ids = checked_ids(positions["barcode"].astype(str).tolist(),
                               "position archive barcode IDs")
    if not set(observation_ids) <= set(position_ids):
        raise ContractError("every matrix observation must have an exact-ID position row")
    columns = config["coordinate_columns"]
    if any(column not in _POSITION_COLUMNS for column in columns):
        raise ContractError("coordinate columns must name fields in the declared 10x positions format")
    try:
        coordinates = positions.set_index("barcode").loc[list(observation_ids), columns].to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ContractError("source position coordinates must be numeric") from exc
    if coordinates.shape != (len(observation_ids), 2) or not np.isfinite(coordinates).all():
        raise ContractError("source positions must provide finite x,y values for every matrix observation")
    return observation_ids, positions, coordinates


def inspect_spatial_tsv(config):
    observation_ids, positions, coordinates = _source_axes(config)
    return {
        "matrix_orientation": "feature_by_observation",
        "observations": len(observation_ids),
        "position_rows": len(positions),
        "position_rows_without_expression": len(positions) - len(observation_ids),
        "coordinate_columns": list(config["coordinate_columns"]),
        "query_observation_ids_have_exact_position_match": True,
        "coordinate_values_finite": bool(np.isfinite(coordinates).all()),
    }


def import_spatial_tsv(config):
    observation_ids, positions, coordinates = _source_axes(config)
    feature_ids = []
    blocks = []
    source_rows = 0
    try:
        chunks = pd.read_csv(config["source"], sep="\t", compression="infer",
                             index_col=0, chunksize=128)
        for chunk in chunks:
            row_ids = checked_ids(chunk.index.astype(str).tolist(),
                                  "spatial TSV stable feature IDs")
            values = chunk.to_numpy()
            if not np.issubdtype(values.dtype, np.number) or not np.isfinite(values).all():
                raise ContractError("spatial TSV measurements must be finite numeric values")
            if (values < 0).any() or not np.equal(values, np.floor(values)).all():
                raise ContractError("spatial TSV counts must be nonnegative integers")
            feature_ids.extend(row_ids)
            blocks.append(sparse.csr_matrix(values))
            source_rows += len(row_ids)
    except (TypeError, ValueError) as exc:
        raise ContractError(f"could not parse numeric spatial TSV matrix: {exc}") from exc
    feature_ids = checked_ids(feature_ids, "spatial TSV stable feature IDs")
    if not feature_ids or not blocks:
        raise ContractError("spatial TSV must contain at least one feature row")
    feature_by_observation = sparse.vstack(blocks, format="csr")
    if feature_by_observation.shape != (len(feature_ids), len(observation_ids)):
        raise ContractError("spatial TSV dimensions do not match its ordered feature and observation axes")
    matrix = feature_by_observation.T.tocsr()
    table = ad.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=pd.Index(observation_ids, name="spatial_unit_id")),
        var=pd.DataFrame(index=pd.Index(feature_ids, name="feature_id")),
    )
    table.obsm["spatial"] = coordinates
    source_adapter = {
        "matrix_orientation": "feature_by_observation_transposed_to_observation_by_feature",
        "feature_id_column": "first matrix column; its header token is ignored as an observation ID",
        "source_feature_rows": source_rows,
        "source_observations": len(observation_ids),
        "position_archive": config["coordinate_archive"],
        "position_member": config["coordinate_member"],
        "position_rows": len(positions),
        "position_rows_without_expression": len(positions) - len(observation_ids),
        "coordinate_id_column": "barcode",
        "coordinate_columns": list(config["coordinate_columns"]),
        "coordinate_join": "exact_id_query_subset_of_source_positions",
        "matrix_counts_nonnegative_integer": True,
    }
    return table, source_adapter


def audit_spatial_tsv_roundtrip(config, imported):
    observation_ids, _, source_coordinates = _source_axes(config)
    if list(observation_ids) != imported.obs_names.tolist():
        raise ContractError("saved H5AD observation IDs/order differ from the spatial TSV")
    if not np.array_equal(source_coordinates, np.asarray(imported.obsm["spatial"], dtype=float)):
        raise ContractError("saved H5AD coordinates differ from exact-ID source position values")
    audited_features = 0
    chunks = pd.read_csv(config["source"], sep="\t", compression="infer",
                         index_col=0, chunksize=128)
    for chunk in chunks:
        start, stop = audited_features, audited_features + len(chunk)
        source_features = chunk.index.astype(str).tolist()
        if source_features != imported.var_names[start:stop].tolist():
            raise ContractError("saved H5AD feature IDs/order differ from the spatial TSV")
        source_values = chunk.to_numpy()
        imported_values = imported.X[:, start:stop].T.toarray()
        if not np.array_equal(source_values, imported_values):
            raise ContractError("saved H5AD matrix values differ from the spatial TSV")
        audited_features = stop
    if audited_features != imported.n_vars:
        raise ContractError("saved H5AD feature count differs from the spatial TSV")
    return {
        "status": "passed",
        "matrix_values_exact": True,
        "observation_ids_exact_and_ordered": True,
        "feature_ids_exact_and_ordered": True,
        "spatial_units": int(imported.n_obs),
        "features": int(imported.n_vars),
        "values_audited": int(imported.n_obs * imported.n_vars),
        "coordinate_ids_exact_and_ordered": True,
        "coordinate_values_exact": True,
        "truth_read": False,
    }
