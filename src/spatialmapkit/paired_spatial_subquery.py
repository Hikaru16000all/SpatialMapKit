"""Materialize a frozen spatial RNA query and a separate evaluator-only protein artifact."""
import json
from pathlib import Path

import numpy as np
from scipy import sparse

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_subquery_config(path):
    path = Path(path).resolve()
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid paired spatial subquery config: {exc}") from exc
    required = {"schema_version", "rna_source", "protein_source", "query_manifest",
                "protein_feature_ids", "output", "budget"}
    if not isinstance(config, dict) or set(config) != required or config.get("schema_version") != 1:
        raise ContractError("paired spatial subquery config requires schema 1, RNA/protein sources, frozen query manifest, protein feature IDs, output and budget")
    for key in ("rna_source", "protein_source", "query_manifest", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    ids = config["protein_feature_ids"]
    if (not isinstance(ids, list) or not ids or any(not isinstance(value, str) or not value for value in ids)
            or len(ids) != len(set(ids))):
        raise ContractError("protein_feature_ids must be a nonempty ordered unique list")
    if not isinstance(config["budget"], dict):
        raise ContractError("budget must be an object")
    Budget(**config["budget"])
    return config


def _read_manifest(path):
    try:
        manifest = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise ContractError(f"invalid frozen query manifest: {exc}") from exc
    if not isinstance(manifest, dict):
        raise ContractError("query manifest must be a JSON object")
    ids = manifest.get("query_ids")
    task = manifest.get("task")
    if (manifest.get("schema_version") != 1 or manifest.get("status") != "frozen_coordinate_only_split"
            or task not in {"cell_unique", "spot_capacity"} or not isinstance(ids, list) or not ids
            or any(not isinstance(value, str) or not value for value in ids)
            or len(ids) != len(set(ids)) or manifest.get("query_sample_size") != len(ids)):
        raise ContractError("query manifest must be a frozen coordinate-only cell_unique or spot_capacity split with unique query_ids")
    return manifest


def inspect_spatial_subquery(config):
    import anndata as ad
    from .data import matrix_storage
    from .matching import checked_ids

    rna_path, protein_path = Path(config["rna_source"]), Path(config["protein_source"])
    manifest_path, output = Path(config["query_manifest"]), Path(config["output"])
    if (not rna_path.is_file() or not protein_path.is_file() or not manifest_path.is_file()
            or output.exists() or not output.parent.is_dir()):
        raise ContractError("both source H5ADs and frozen manifest must exist; output must be new under an existing parent")
    manifest = _read_manifest(manifest_path)
    estimate = sum(matrix_storage(str(path))["working_bytes"] for path in (rna_path, protein_path)) * 2 + 512 * 1024**2
    resources = preflight(estimate, Budget(**config["budget"]), output.parent)
    rna = ad.read_h5ad(rna_path, backed="r")
    protein = ad.read_h5ad(protein_path, backed="r")
    try:
        rna_ids = checked_ids(rna.obs_names.tolist(), "spatial RNA observation IDs")
        protein_ids = checked_ids(protein.obs_names.tolist(), "spatial protein observation IDs")
        checked_ids(rna.var_names.tolist(), "spatial RNA feature IDs")
        protein_features = checked_ids(protein.var_names.tolist(), "spatial protein feature IDs")
        query_ids = manifest["query_ids"]
        rna_id_set, protein_id_set = set(rna_ids), set(protein_ids)
        missing_rna = [value for value in query_ids if value not in rna_id_set]
        missing_protein = [value for value in query_ids if value not in protein_id_set]
        if missing_rna or missing_protein:
            raise ContractError(f"frozen query IDs absent from spatial inputs: RNA={len(missing_rna)}, protein={len(missing_protein)}")
        protein_feature_set = set(protein_features)
        missing_features = [value for value in config["protein_feature_ids"] if value not in protein_feature_set]
        if missing_features:
            raise ContractError(f"spatial protein input lacks {len(missing_features)} declared target features")
        if "spatial" not in rna.obsm or "spatial" not in protein.obsm:
            raise ContractError("both sources must contain source spatial coordinates in obsm['spatial']")
        rna_lookup = {value: index for index, value in enumerate(rna_ids)}
        protein_lookup = {value: index for index, value in enumerate(protein_ids)}
        rna_positions = [rna_lookup[value] for value in query_ids]
        protein_positions = [protein_lookup[value] for value in query_ids]
        # Coordinates are small and are the only values read during preflight.
        rna_coordinates = np.asarray(rna.obsm["spatial"])[rna_positions]
        protein_coordinates = np.asarray(protein.obsm["spatial"])[protein_positions]
        if rna_coordinates.shape != protein_coordinates.shape or not np.array_equal(rna_coordinates, protein_coordinates):
            raise ContractError("frozen query RNA/protein coordinates are not exactly aligned")
        selected_feature_positions = [protein_features.index(value) for value in config["protein_feature_ids"]]
        return {"operation": "paired_spatial_subquery_prepare", "status": "passed",
            "task": manifest["task"],
            "query_unit": "cell" if manifest["task"] == "cell_unique" else "spot",
            "query_units": len(query_ids), "query_cells": len(query_ids),
            "source_rna_cells": len(rna_ids),
            "source_protein_cells": len(protein_ids), "rna_features": rna.n_vars,
            "evaluator_protein_features": len(selected_feature_positions),
            "paired_query_coordinate_axis_exact": True, "truth_read": False,
            "estimated_working_bytes": estimate,
            "claim": "preflight only; no assay values are copied or evaluated", **resources}
    finally:
        rna.file.close()
        protein.file.close()


def _exact(left, right):
    if not sparse.issparse(left) and hasattr(left, "to_memory"):
        left = left.to_memory()
    if not sparse.issparse(right) and hasattr(right, "to_memory"):
        right = right.to_memory()
    if sparse.issparse(left) or sparse.issparse(right):
        difference = sparse.csr_matrix(left) - sparse.csr_matrix(right)
        return difference.nnz == 0 or not np.any(difference.data != 0)
    return np.array_equal(np.asarray(left), np.asarray(right))


def _take_rows(source, positions):
    """Read backed rows in sorted order, then restore the frozen query order in memory."""
    order = np.argsort(np.asarray(positions), kind="stable")
    sorted_positions = np.asarray(positions, dtype=np.int64)[order]
    selected = source[sorted_positions, :].to_memory()
    return selected[np.argsort(order, kind="stable"), :].copy()


def prepare_spatial_subquery(config):
    import anndata as ad
    import pandas as pd
    from .matching import checked_ids

    inspection = inspect_spatial_subquery(config)
    manifest = _read_manifest(config["query_manifest"])
    query_ids = manifest["query_ids"]
    output = Path(config["output"])
    output.mkdir()
    rna = ad.read_h5ad(config["rna_source"], backed="r")
    protein = ad.read_h5ad(config["protein_source"], backed="r")
    try:
        rna_ids = checked_ids(rna.obs_names.tolist(), "spatial RNA observation IDs")
        protein_ids = checked_ids(protein.obs_names.tolist(), "spatial protein observation IDs")
        rna_lookup = {value: index for index, value in enumerate(rna_ids)}
        protein_lookup = {value: index for index, value in enumerate(protein_ids)}
        rna_positions = [rna_lookup[value] for value in query_ids]
        protein_positions = [protein_lookup[value] for value in query_ids]
        rna_view = _take_rows(rna, rna_positions)
        protein_features = protein.var_names.astype(str).tolist()
        selected_features = [protein_features.index(value) for value in config["protein_feature_ids"]]
        protein_view = _take_rows(protein, protein_positions)[:, selected_features].copy()
        coords = np.asarray(rna_view.obsm["spatial"]).copy()
        query = ad.AnnData(X=rna_view.X.copy(), obs=pd.DataFrame(index=query_ids),
            var=rna.var.copy(), obsm={"spatial": coords})
        evaluator = ad.AnnData(X=protein_view.X.copy(), obs=pd.DataFrame(index=query_ids),
            var=protein.var.iloc[selected_features].copy(), obsm={"spatial": coords.copy()})
        common_provenance = {"schema_version": 1, "query_manifest": str(Path(config["query_manifest"]).resolve()),
            "selection_status": manifest["status"], "selection_code_version": manifest.get("code_version"),
            "query_count": len(query_ids), "coordinates_from_source": True}
        query.uns["spatialmapkit_frozen_query"] = dict(common_provenance,
            role="mapping_input_rna_only", evaluator_truth_excluded=True)
        evaluator.uns["spatialmapkit_frozen_query"] = dict(common_provenance,
            role="evaluator_only_measured_protein", mapping_input_forbidden=True)
        rna_output = output / "query_rna.h5ad"
        protein_output = output / "evaluator_protein.h5ad"
        query.write_h5ad(rna_output)
        evaluator.write_h5ad(protein_output)
    finally:
        rna.file.close()
        protein.file.close()
    checked_rna = ad.read_h5ad(rna_output, backed="r")
    checked_protein = ad.read_h5ad(protein_output, backed="r")
    try:
        if checked_rna.obs_names.tolist() != query_ids or checked_protein.obs_names.tolist() != query_ids:
            raise ContractError("saved frozen query axes changed during H5AD roundtrip")
        source_rna = ad.read_h5ad(config["rna_source"], backed="r")
        source_protein = ad.read_h5ad(config["protein_source"], backed="r")
        try:
            source_rna_lookup = {value: index for index, value in enumerate(source_rna.obs_names)}
            rna_positions = [source_rna_lookup[value] for value in query_ids]
            protein_lookup = {value: index for index, value in enumerate(source_protein.obs_names)}
            protein_positions = [protein_lookup[value] for value in query_ids]
            feature_lookup = {str(value): index for index, value in enumerate(source_protein.var_names)}
            feature_positions = [feature_lookup[value] for value in config["protein_feature_ids"]]
            source_rna_selected = _take_rows(source_rna, rna_positions)
            source_protein_selected = _take_rows(source_protein, protein_positions)[:, feature_positions]
            if (not _exact(checked_rna.X, source_rna_selected.X)
                    or not _exact(checked_protein.X, source_protein_selected.X)
                    or not np.array_equal(checked_rna.obsm["spatial"], checked_protein.obsm["spatial"])):
                raise ContractError("saved frozen query values or coordinates differ from source H5ADs")
        finally:
            source_rna.file.close()
            source_protein.file.close()
    finally:
        checked_rna.file.close()
        checked_protein.file.close()
    result = {"status": "completed", "operation": "paired_spatial_subquery_prepare",
        "task": manifest["task"],
        "query_unit": "cell" if manifest["task"] == "cell_unique" else "spot",
        "query_units": len(query_ids), "query_cells": len(query_ids),
        "rna_features": int(query.n_vars),
        "evaluator_protein_features": int(evaluator.n_vars),
        "query_rna": str(rna_output), "evaluator_protein": str(protein_output),
        "query_ids_order_exact": True, "all_saved_values_and_coordinates_exact": True,
        "mapping_input_contains_protein_truth": False, "truth_read": False,
        "code_version": code_identity(),
        "claim": "frozen query materialization and source-value fidelity only; no mapping or evaluation"}
    write_json(output / "result.json", result)
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    return result
