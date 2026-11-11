"""Explicit, auditable spatial region selection for separately declared tasks."""
from pathlib import Path

import anndata as ad
import numpy as np

from .errors import ContractError
from .matching import checked_ids
from .workflow import write_json


def select_rectangle(source, output, *, bounds, coordinate_system, reason):
    """Save every cell whose source x/y lies in the declared half-open rectangle."""
    source, output = Path(source).resolve(), Path(output).resolve()
    if output.exists() or not output.parent.is_dir():
        raise ContractError("region output must be new with an existing parent")
    if not isinstance(coordinate_system, str) or not coordinate_system.strip() or not isinstance(reason, str) or not reason.strip():
        raise ContractError("region coordinate system and selection reason must be explicit")
    values = np.asarray(bounds, dtype=float)
    if values.shape != (4,) or not np.isfinite(values).all() or values[0] >= values[2] or values[1] >= values[3]:
        raise ContractError("bounds must be finite xmin, ymin, xmax, ymax with positive area")
    data = ad.read_h5ad(source)
    checked_ids(data.obs_names.tolist(), "source spatial IDs")
    coordinates = np.asarray(data.obsm.get("spatial"), dtype=float)
    if coordinates.shape != (data.n_obs, 2) or not np.isfinite(coordinates).all():
        raise ContractError("region selection requires finite aligned two-dimensional spatial coordinates")
    provenance = data.uns.get("spatialmapkit_input", {})
    if provenance.get("coordinate_system") != coordinate_system:
        raise ContractError("declared region coordinate system differs from source provenance")
    x, y = coordinates[:, 0], coordinates[:, 1]
    mask = (x >= values[0]) & (x < values[2]) & (y >= values[1]) & (y < values[3])
    if not mask.any():
        raise ContractError("declared region contains no spatial observations")
    selected = data[mask].copy()
    selected.uns["spatialmapkit_region"] = {"source": str(source), "bounds": values.tolist(),
        "coordinate_system": coordinate_system, "reason": reason, "source_cells": data.n_obs,
        "selected_cells": selected.n_obs, "boundary_rule": "xmin <= x < xmax and ymin <= y < ymax",
        "selection": "all source cells in rectangle; no count cap or ranking", "full_slide": False}
    output.mkdir()
    selected.write_h5ad(output / "spatial.h5ad")
    report = dict(selected.uns["spatialmapkit_region"], status="completed",
        claim="explicit regional input only; not a full-slide mapping or independent truth")
    write_json(output / "region.json", report)
    return report
