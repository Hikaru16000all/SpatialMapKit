"""ID-keyed, provenance-preserving spot capacity inputs."""
import csv
from pathlib import Path

import anndata as ad
import numpy as np

from .errors import ContractError
from .matching import checked_ids


REQUIRED_COLUMNS = {
    "dataset_id", "slice_id", "split_id", "spot_id", "cell_count",
    "capacity_source", "mean_cell_numbers", "pipeline_version",
}


def load_capacity_csv(path, spatial_path, *, dataset_id, slice_id, split_id):
    """Load one frozen capacity partition and align it to the spatial H5AD IDs."""
    source = Path(path).resolve()
    spatial = ad.read_h5ad(spatial_path, backed="r")
    try:
        spot_ids = checked_ids(spatial.obs_names.tolist(), "spatial spot IDs")
    finally:
        spatial.file.close()

    with source.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or not REQUIRED_COLUMNS.issubset(reader.fieldnames):
            raise ContractError(f"capacity CSV requires columns: {sorted(REQUIRED_COLUMNS)}")
        selected = [row for row in reader if
            row["dataset_id"] == str(dataset_id) and row["slice_id"] == str(slice_id)
            and row["split_id"] == str(split_id)]
    if not selected:
        raise ContractError("capacity CSV has no rows for the declared dataset, slice and split")
    ids = [row["spot_id"] for row in selected]
    checked_ids(ids, "capacity spot IDs")
    if set(ids) != set(spot_ids):
        missing = sorted(set(spot_ids) - set(ids))[:5]
        extra = sorted(set(ids) - set(spot_ids))[:5]
        raise ContractError(f"capacity spot coverage differs from spatial input; missing={missing}, extra={extra}")

    provenance = {}
    for field in ("capacity_source", "mean_cell_numbers", "pipeline_version"):
        values = {row[field] for row in selected}
        if len(values) != 1 or "" in values:
            raise ContractError(f"capacity field {field} must be nonempty and constant within the split")
        provenance[field] = next(iter(values))
    if provenance["capacity_source"] == "benchmark_truth":
        raise ContractError("benchmark truth capacities are forbidden in production run inputs")
    try:
        counts = {row["spot_id"]: int(row["cell_count"]) for row in selected}
    except (TypeError, ValueError) as exc:
        raise ContractError("capacity cell_count values must be nonnegative integers") from exc
    if any(value < 0 for value in counts.values()):
        raise ContractError("capacity cell_count values must be nonnegative integers")
    return [counts[spot_id] for spot_id in spot_ids], {
        **provenance, "dataset_id": str(dataset_id), "slice_id": str(slice_id),
        "split_id": str(split_id), "path": str(source), "spot_count": len(spot_ids),
        "alignment": "exact spot_id set; reordered to spatial obs_names",
    }
