"""Prepare a spatial H5AD on an explicitly source-linked reference feature axis."""
import json
from pathlib import Path
import shutil
from collections import Counter

import anndata as ad
import numpy as np
import psutil
from scipy import sparse

from .data import matrix_storage
from .errors import ContractError, ResourceLimit
from .matching import checked_ids
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_feature_link_config(config_path):
    path = Path(config_path).resolve(strict=True)
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid feature-link configuration: {exc}") from exc
    allowed = {"schema_version", "source", "reference", "output", "source_feature_column",
               "exclude_unsupported_cells", "exclude_ambiguous_features", "budget"}
    required = {"schema_version", "source", "reference", "output", "source_feature_column", "budget"}
    if (not isinstance(config, dict) or config.get("schema_version") != 1
            or not required <= set(config) or set(config) - allowed
            or not isinstance(config["budget"], dict)):
        raise ContractError("feature-link config requires schema_version, source, reference, output, source_feature_column and budget")
    for key in ("source", "reference", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"feature-link config {key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    for key in ("exclude_unsupported_cells", "exclude_ambiguous_features"):
        if key in config and not isinstance(config[key], bool):
            raise ContractError(f"{key} must be boolean")
    try:
        config["budget"] = Budget(**config["budget"]).__dict__
    except (TypeError, ValueError) as exc:
        raise ContractError(f"invalid feature-link resource budget: {exc}") from exc
    return config


def inspect_feature_link(config):
    source_path = Path(config["source"])
    reference_path = Path(config["reference"])
    output = Path(config["output"])
    if (not source_path.is_file() or not reference_path.is_file() or output.exists()
            or not output.parent.is_dir() or source_path.resolve() == reference_path.resolve()):
        raise ContractError("source/reference must exist, differ, and output must be new under an existing parent")
    storage = matrix_storage(source_path)
    budget = Budget(**config["budget"])
    resources = preflight(storage["working_bytes"], budget, output.parent)
    if shutil.disk_usage(output.parent).free < source_path.stat().st_size + budget.disk_gib * 1024**3:
        raise ResourceLimit("free disk must cover one source-sized output plus the declared reserve")
    source = ad.read_h5ad(source_path, backed="r")
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        if config["source_feature_column"] not in source.var:
            raise ContractError(f"source var lacks feature-link column {config['source_feature_column']!r}")
        source_ids = source.var[config["source_feature_column"]].tolist()
        if any(not isinstance(value, str) or not value.strip() for value in source_ids):
            raise ContractError("source feature-link values must be nonempty strings")
        reference_ids = set(checked_ids(reference.var_names.tolist(), "reference features"))
        counts = Counter(source_ids)
        if any(n > 1 for n in counts.values()) and not config.get("exclude_ambiguous_features", False):
            raise ContractError("source feature-link values are duplicated; aggregation or tie-breaking is not implicit")
        shared = sum(value in reference_ids and counts[value] == 1 for value in source_ids)
        if shared < 2:
            raise ContractError("fewer than two exact source-provided features match the reference")
        return {"status": "passed", "operation": "feature_link_prepare", "source_shape": list(source.shape),
            "reference_shape": list(reference.shape), "shared_features": shared,
            "unlinked_source_features": len(source_ids) - shared,
            "exclude_unsupported_cells": config.get("exclude_unsupported_cells", False),
            "truth_read": False, **resources,
            "claim": "feature-link preflight only; exact source metadata links, no alias inference or aggregation"}
    finally:
        source.file.close()
        reference.file.close()


def prepare_feature_linked_h5ad(source_path, reference_path, output_directory, *,
                                source_feature_column, memory_mib=4096,
                                disk_reserve_mib=1024, exclude_unsupported_cells=False, exclude_ambiguous_features=False):
    """Link exact source-provided feature names; never guess aliases or aggregate duplicates."""
    source_path = Path(source_path).resolve(strict=True)
    reference_path = Path(reference_path).resolve(strict=True)
    output = Path(output_directory).resolve()
    if (not source_path.is_file() or not reference_path.is_file() or output.exists()
            or not output.parent.is_dir() or source_path == reference_path):
        raise ContractError("source/reference must be distinct files and output must be a new directory")
    if (not isinstance(source_feature_column, str) or not source_feature_column.strip()
            or not isinstance(memory_mib, int) or isinstance(memory_mib, bool) or memory_mib < 1
            or not isinstance(disk_reserve_mib, int) or isinstance(disk_reserve_mib, bool) or disk_reserve_mib < 1
            or not isinstance(exclude_unsupported_cells, bool) or not isinstance(exclude_ambiguous_features, bool)):
        raise ContractError("feature column and positive memory/disk budgets are required")

    estimate = int(matrix_storage(source_path)["working_bytes"])
    if estimate > memory_mib * 1024**2:
        raise ResourceLimit("source matrix exceeds the declared feature-link preparation memory estimate")
    available = int(psutil.virtual_memory().available)
    if estimate > available * 0.8:
        raise ResourceLimit("source matrix estimate exceeds 80% of currently available memory")
    required_disk = int(source_path.stat().st_size) + disk_reserve_mib * 1024**2
    if shutil.disk_usage(output.parent).free < required_disk:
        raise ResourceLimit("insufficient free disk for projected H5AD and declared reserve")

    source = ad.read_h5ad(source_path)
    reference = ad.read_h5ad(reference_path, backed="r")
    try:
        source_ids = checked_ids(source.obs_names.tolist(), "source observations")
        source_feature_ids = checked_ids(source.var_names.tolist(), "source features")
        reference_ids = checked_ids(reference.var_names.tolist(), "reference features")
        if source_feature_column not in source.var:
            raise ContractError(f"source var lacks feature-link column {source_feature_column!r}")
        link_values = source.var[source_feature_column].tolist()
        if any(not isinstance(value, str) or not value.strip() for value in link_values):
            raise ContractError("source feature-link values must be nonempty strings")
        link_counts = Counter(link_values)
        if any(n > 1 for n in link_counts.values()) and not exclude_ambiguous_features:
            raise ContractError("source feature-link values are duplicated; aggregation or tie-breaking is not implicit")
        reference_set = set(reference_ids)
        positions = [i for i, value in enumerate(link_values) if value in reference_set and link_counts[value] == 1]
        linked_ids = [link_values[i] for i in positions]
        if len(linked_ids) < 2:
            raise ContractError("fewer than two exact source-provided features match the reference")
        linked = source[:, positions].copy()
        payload = linked.X.data if sparse.issparse(linked.X) else np.asarray(linked.X)
        if not np.isfinite(payload).all() or (payload < 0).any():
            raise ContractError("linked measured values must be finite and nonnegative")
        row_sums = np.asarray(linked.X.sum(axis=1)).reshape(-1)
        unsupported_positions = np.flatnonzero(row_sums == 0)
        unsupported_ids = [source_ids[i] for i in unsupported_positions]
        if exclude_unsupported_cells:
            keep = np.flatnonzero(row_sums > 0)
            if len(keep) == 0:
                raise ContractError("no cells have positive counts on the exact shared feature axis")
            selected = linked[keep].copy()
        else:
            keep = np.arange(len(source_ids))
            selected = linked

        original_linked_ids = [source_feature_ids[i] for i in positions]
        selected.var["spatialmapkit_source_feature_id"] = original_linked_ids
        selected.var["spatialmapkit_feature_link"] = source_feature_column
        selected.var_names = linked_ids
        selected.var_names.name = "feature_id"
        selected.uns["spatialmapkit_feature_link"] = {
            "schema_version": 1, "source": str(source_path), "reference": str(reference_path),
            "source_feature_column": source_feature_column, "link_semantics": "exact source value to reference var_name",
            "external_annotation_used": False, "duplicate_link_policy": "exclude_all_ambiguous" if exclude_ambiguous_features else "reject",
            "ambiguous_source_feature_ids": [source_feature_ids[i] for i, value in enumerate(link_values) if link_counts[value] > 1],
            "aggregation": False, "source_features": len(source_feature_ids),
            "reference_features": len(reference_ids), "linked_features": len(linked_ids),
            "unlinked_source_feature_ids": [source_feature_ids[i] for i, value in enumerate(link_values)
                if value not in reference_set], "unsupported_cell_ids": unsupported_ids,
            "unsupported_cells_excluded": exclude_unsupported_cells,
            "input_cells": len(source_ids), "output_cells": int(selected.n_obs),
            "code_identity": code_identity(),
            "claim": "exact feature-axis preparation only; no identity or mapping accuracy claim"}

        output.mkdir()
        h5ad_path = output / "spatial.h5ad"
        try:
            selected.write_h5ad(h5ad_path, compression="gzip")
            written = ad.read_h5ad(h5ad_path, backed="r")
            try:
                expected_obs = [source_ids[i] for i in keep]
                if (written.obs_names.tolist() != expected_obs or written.var_names.tolist() != linked_ids
                        or written.var["spatialmapkit_source_feature_id"].tolist() != original_linked_ids):
                    raise ContractError("written feature-linked H5AD axes differ from the declared projection")
                block_rows = max(1, min(256, written.n_obs))
                for start in range(0, written.n_obs, block_rows):
                    end = min(written.n_obs, start + block_rows)
                    left = selected.X[start:end, :]
                    right = written.X[start:end, :]
                    difference = sparse.csr_matrix(left) - sparse.csr_matrix(right)
                    if difference.nnz and np.any(difference.data != 0):
                        raise ContractError(f"written feature-linked H5AD changed measurements at rows {start}:{end}")
            finally:
                written.file.close()
            report = {
                "status": "prepared", "source": str(source_path), "reference": str(reference_path),
                "output": str(h5ad_path), "source_feature_column": source_feature_column,
                "source_cells": len(source_ids), "output_cells": int(selected.n_obs),
                "source_features": len(source_feature_ids), "reference_features": len(reference_ids),
                "linked_features": len(linked_ids), "unlinked_source_features": len(source_feature_ids) - len(linked_ids),
                "unsupported_cells": len(unsupported_ids), "unsupported_cells_excluded": exclude_unsupported_cells,
                "ambiguous_features_excluded": sum(link_counts[value] > 1 for value in link_values),
                "exact_source_feature_ids_retained": True, "exact_values_roundtrip": True,
                "estimated_working_bytes": estimate, "memory_mib": memory_mib,
                "disk_reserve_mib": disk_reserve_mib, "code_identity": code_identity(),
                "claim": "exact source-declared feature linking; no alias guessing, duplicate aggregation, or accuracy claim"}
            write_json(output / "result.json", report)
            return report
        except Exception as exc:
            write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__,
                "message": str(exc), "partial_outputs_are_not_success": True})
            raise
    finally:
        if source.isbacked:
            source.file.close()
        reference.file.close()
