"""One immutable run from a truth-free user configuration."""
from dataclasses import fields
from importlib.metadata import PackageNotFoundError, version
import json
import os
from pathlib import Path
import subprocess
import time
import zipfile

import anndata as ad
import numpy as np
from scipy import sparse

from . import __version__
from .data import common_expression, matrix_shape, matrix_storage, read_matrix, transfer_paired
from .errors import ContractError, InfeasibleMapping
from .matching import MappingResult, assign_cells, assign_spots, validate_capacity_source
from .methods import (checked_correlation_parameters, correlation_candidate_scores,
                      correlation_scores, require_candidate_rows, use_sparse_candidates)
from .resources import Budget, estimate_dense, preflight


def write_json(path, value):
    with Path(path).open("x", encoding="utf-8") as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def _persist_training_history(output, method_metadata):
    history = method_metadata.pop("training_history", None)
    if history is None:
        return
    write_json(output / "training_history.json", history)
    method_metadata["training_history_file"] = "training_history.json"
    method_metadata["training_epochs_completed"] = history["epochs_completed"]
    method_metadata["training_metrics"] = list(history["series"])


def _require_observed_profiles(spatial_matrix, reference_matrix, spatial_ids,
                               reference_ids, required_spatial):
    """Reject required mapping rows without any measurement on the match axis."""
    def measured_rows(matrix):
        if sparse.issparse(matrix):
            cleaned = matrix.tocsr(copy=True)
            cleaned.eliminate_zeros()
            return np.asarray(cleaned.getnnz(axis=1)).reshape(-1) > 0
        return np.count_nonzero(np.asarray(matrix), axis=1) > 0

    spatial_measured = measured_rows(spatial_matrix)
    reference_measured = measured_rows(reference_matrix)
    required = np.asarray(required_spatial, dtype=bool)
    if required.shape != spatial_measured.shape or len(spatial_ids) != len(spatial_measured):
        raise ContractError("required spatial mask and IDs must align with method input rows")
    if len(reference_ids) != len(reference_measured):
        raise ContractError("reference IDs must align with method input rows")
    zero_spatial = np.flatnonzero(~spatial_measured & required)
    if len(zero_spatial):
        examples = [str(spatial_ids[index]) for index in zero_spatial[:10]]
        noun = "unit" if len(zero_spatial) == 1 else "units"
        verb = "has" if len(zero_spatial) == 1 else "have"
        raise InfeasibleMapping(
            f"{len(zero_spatial)} spatial {noun} requiring assignment {verb} no measured values "
            f"on the shared matching-feature axis; example IDs: {examples}")
    zero_reference = np.flatnonzero(~reference_measured)
    if len(zero_reference):
        examples = [str(reference_ids[index]) for index in zero_reference[:10]]
        noun = "cell" if len(zero_reference) == 1 else "cells"
        verb = "has" if len(zero_reference) == 1 else "have"
        raise InfeasibleMapping(
            f"{len(zero_reference)} reference {noun} {verb} no measured values on the shared "
            f"matching-feature axis; example IDs: {examples}")
    return {"shared_feature_count": int(spatial_matrix.shape[1]),
            "spatial_rows_requiring_assignment": int(required.sum()),
            "zero_capacity_spatial_rows_exempted": int((~required).sum()),
            "zero_spatial_rows_requiring_assignment": 0,
            "reference_rows": len(reference_ids), "zero_reference_rows": 0,
            "claim": "nonzero observed input coverage on the exact matching-feature axis; not biological validity"}


def load_config(path):
    config_path = Path(path).resolve()
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if not isinstance(config, dict):
        raise ContractError("configuration must be an object")
    allowed = {"schema_version", "task", "method", "spatial", "reference", "output",
               "budget", "capacities", "capacity_source", "capacity_file", "capacity_dataset_id",
               "capacity_slice_id", "capacity_split_id", "capacity_provenance",
               "paired_modalities", "method_parameters", "score_graph"}
    if set(config) - allowed:
        raise ContractError(f"unknown/method-forbidden configuration fields: {sorted(set(config) - allowed)}")
    if type(config.get("schema_version")) is not int or config["schema_version"] not in {1, 2}:
        raise ContractError("schema_version must be 1 or 2")
    if config.get("task") not in {"cell_unique", "spot_capacity"}:
        raise ContractError("unknown task")
    from .registry import METHODS
    if config.get("method") not in METHODS:
        raise ContractError("method not available; use methods to inspect validated routes")
    if config["task"] not in METHODS[config["method"]]["tasks"]:
        raise ContractError("method does not support this task")
    method_record = METHODS[config["method"]]
    if method_record["source"] != "project":
        package = method_record["source"]
        required_version = method_record["version"]
        try:
            installed_version = version(package)
        except PackageNotFoundError:
            installed_version = None
        if installed_version != required_version:
            lock = next(iter(method_record.get("environment_locks", {}).values()), None)
            lock_hint = f"; use the pinned environment in {lock}" if lock else ""
            actual = installed_version if installed_version is not None else "not installed"
            raise ContractError(
                f"method {config['method']!r} requires {package}=={required_version}, "
                f"but the active Python environment provides {actual}{lock_hint}")
    parameters = config.get("method_parameters", {})
    if not isinstance(parameters, dict):
        raise ContractError("method_parameters must be an object")
    if config["method"] == "tangram":
        from .tangram_adapter import checked_parameters
        checked_parameters(parameters)
        policy = parameters.get("flat_tie_policy", "reject")
        if config["schema_version"] == 1 and policy != "reject":
            raise ContractError("retaining Tangram tied rows requires schema_version 2")
        if config["schema_version"] == 2 and parameters.get("flat_tie_policy") != "retain":
            raise ContractError("schema_version 2 requires explicit Tangram flat_tie_policy retain")
    elif config["method"] == "scvi_latent":
        if config["schema_version"] != 1:
            raise ContractError("schema_version 2 is currently defined only for Tangram")
        from .scvi_adapter import checked_parameters
        checked_parameters(parameters)
    elif config["method"] in {"pearson", "cosine"}:
        if config["schema_version"] != 1:
            raise ContractError("schema_version 2 is currently defined only for Tangram")
        checked_correlation_parameters(parameters)
    else:
        if config["schema_version"] != 1:
            raise ContractError("schema_version 2 is currently defined only for Tangram")
        if parameters:
            raise ContractError("reference comparators accept no method_parameters")
    for key in ("spatial", "reference", "output"):
        if not isinstance(config.get(key), str) or not config[key]:
            raise ContractError(f"{key} path required")
        config[key] = str((config_path.parent / config[key]).resolve())
    if "capacity_file" in config:
        if not isinstance(config["capacity_file"], str) or not config["capacity_file"]:
            raise ContractError("capacity_file must be a nonempty path")
        config["capacity_file"] = str((config_path.parent / config["capacity_file"]).resolve())
    if config["method"] == "native_score_graph":
        if not isinstance(config.get("score_graph"), str) or not config["score_graph"]:
            raise ContractError("native score graph directory required")
        config["score_graph"] = str((config_path.parent / config["score_graph"]).resolve())
    elif "score_graph" in config:
        raise ContractError("score_graph only applies to native_score_graph method")
    capacity_file_keys = {"capacity_file", "capacity_dataset_id", "capacity_slice_id", "capacity_split_id"}
    if config["task"] == "cell_unique" and ("capacities" in config or "capacity_source" in config or
                                                capacity_file_keys.intersection(config) or
                                                "capacity_provenance" in config):
        raise ContractError("capacity inputs only apply to the spot task")
    if config["task"] == "spot_capacity":
        has_inline = "capacities" in config or "capacity_source" in config
        has_file = capacity_file_keys.intersection(config)
        resolved_capacity_file = "capacity_provenance" in config
        if has_inline and has_file and not resolved_capacity_file:
            raise ContractError("provide inline capacities or capacity_file selectors, not both")
        if has_file:
            if has_file != capacity_file_keys or config["capacity_file"] is None:
                raise ContractError("capacity_file requires dataset, slice and split selectors")
            from .capacity import load_capacity_csv
            config["capacities"], config["capacity_provenance"] = load_capacity_csv(
                config["capacity_file"], config["spatial"], dataset_id=config["capacity_dataset_id"],
                slice_id=config["capacity_slice_id"], split_id=config["capacity_split_id"])
            config["capacity_source"] = config["capacity_provenance"]["capacity_source"]
        elif resolved_capacity_file:
            raise ContractError("capacity_provenance is derived from capacity_file and cannot be supplied for inline capacities")
        elif not {"capacities", "capacity_source"}.issubset(config):
            raise ContractError("spot task requires inline capacities or a capacity_file with selectors")
        if "capacity_source" in config:
            validate_capacity_source(config["capacity_source"])
    if not isinstance(config.get("budget", {}), dict):
        raise ContractError("budget must be an object")
    if set(config.get("budget", {})) - {f.name for f in fields(Budget)}:
        raise ContractError("unknown budget field")
    Budget(**config.get("budget", {}))
    modalities = config.get("paired_modalities", {})
    if not isinstance(modalities, dict) or set(modalities) - {"rna", "atac", "protein"}:
        raise ContractError("paired_modalities must map rna/atac/protein to H5AD paths")
    config["paired_modalities"] = {name: str((config_path.parent / value).resolve())
                                    for name, value in modalities.items()}
    return config


def inspect_run(config):
    ns, gs = matrix_shape(config["spatial"])
    nr, gr = matrix_shape(config["reference"])
    from .matching import checked_ids
    spatial = ad.read_h5ad(config["spatial"], backed="r")
    try:
        spatial_ids = checked_ids(spatial.obs_names.tolist(), "spatial observations")
    finally:
        spatial.file.close()
    reference = ad.read_h5ad(config["reference"], backed="r")
    try:
        reference_ids = checked_ids(reference.obs_names.tolist(), "reference observations")
    finally:
        reference.file.close()
    paired_axes = {}
    for name, path in config.get("paired_modalities", {}).items():
        paired = ad.read_h5ad(path, backed="r")
        try:
            modality_ids = checked_ids(paired.obs_names.tolist(), f"paired {name} observations")
            modality_features = checked_ids(paired.var_names.tolist(), f"paired {name} features")
        finally:
            paired.file.close()
        modality_id_set = set(modality_ids)
        missing = [cell_id for cell_id in reference_ids if cell_id not in modality_id_set]
        if missing:
            raise ContractError(
                f"paired {name} modality lacks {len(missing)} reference identities; "
                f"example IDs: {missing[:10]}")
        paired_axes[name] = {"rows": len(modality_ids), "features": len(modality_features),
                             "reference_ids_covered": len(reference_ids),
                             "row_order_matches_reference": modality_ids == reference_ids}
    slots = None
    if config["task"] == "spot_capacity":
        capacities = np.asarray(config["capacities"])
        if capacities.shape != (ns,) or capacities.dtype.kind not in "iu" or (capacities < 0).any():
            raise ContractError("spot capacities must be aligned nonnegative integers")
        slots = sum(int(x) for x in capacities)
    candidate_count = nr
    sampled_instances = None
    if config["method"] == "native_score_graph":
        try:
            graph_metadata = json.loads((Path(config["score_graph"]) / "manifest.json").read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise ContractError("cannot read native score graph manifest") from exc
        sampled_instances = graph_metadata.get("sampled_reference_instances")
        if sampled_instances is not None:
            if config["task"] != "spot_capacity" or graph_metadata.get("method_id") != "CytoSPACE":
                raise ContractError("reference replacement instances are only supported for CytoSPACE spot-capacity mapping")
            candidate_count = len(sampled_instances) if isinstance(sampled_instances, list) else 0
    if (slots if slots is not None else ns) > candidate_count:
        raise ContractError("not enough distinct reference assignment instances for complete mapping")
    score_graph_preflight = {}
    if config["method"] == "native_score_graph":
        graph = Path(config["score_graph"])
        with zipfile.ZipFile(graph / "edges.npz") as archive:
            edge_bytes = sum(item.file_size for item in archive.infolist())
        from .score_io import score_graph_edge_row_counts
        edge_counts = score_graph_edge_row_counts(graph, ns)
        edge_count = int(edge_counts.sum())
        storage = [matrix_storage(config[key]) for key in ("spatial", "reference")]
        if config["task"] == "spot_capacity":
            expanded_edges = sum(int(count) * int(capacity)
                                 for count, capacity in zip(edge_counts, config["capacities"]))
        else:
            expanded_edges = edge_count
        # Account for loaded edge arrays, duplicate/order validation scratch,
        # expanded CSR data plus solver workspace, and a fixed process allowance.
        # The DBiT-Plus solver reached its 96-GiB process cap while expanding
        # 719 million assignment edges. Reserve 160 bytes per expanded edge
        # for the sparse solver's internal copies and graph workspace.
        estimated = (sum(item["working_bytes"] for item in storage)
                     + edge_bytes + edge_count * 32 + expanded_edges * 160
                     + (ns + candidate_count) * 512 + 2 * 1024**3)
        score_graph_preflight = {"score_graph_edge_count": edge_count,
                                 "expanded_assignment_edges": expanded_edges}
    elif (config["method"] in {"pearson", "cosine"}
            and use_sparse_candidates(config["method"], config.get("method_parameters", {}), ns, nr)):
        settings = checked_correlation_parameters(config.get("method_parameters", {}))
        storage = [matrix_storage(config[key]) for key in ("spatial", "reference")]
        required_rows = (ns if config["task"] == "cell_unique"
                         else int((np.asarray(config["capacities"]) > 0).sum()))
        assignment_rows = ns if slots is None else slots
        candidate_k = min(settings["max_candidate_k"], nr)
        if config["task"] == "spot_capacity" and candidate_k < int(np.asarray(config["capacities"]).max(initial=0)):
            raise ContractError("max_candidate_k must be at least the largest positive spot capacity")
        expanded_edges = assignment_rows * candidate_k
        initial_k = max(settings["candidate_k"],
            int(np.asarray(config["capacities"]).max(initial=0)) if config["task"] == "spot_capacity" else 1)
        score_graph_preflight = {"scoring_mode": "sparse_candidates",
            "candidate_rows": required_rows, "candidate_k_initial": min(initial_k, candidate_k),
            "candidate_k_max": candidate_k, "expanded_assignment_edges_at_max_k": expanded_edges}
        estimated = (sum(item["working_bytes"] for item in storage)
                     + settings["block_rows"] * nr * 8
                     + required_rows * candidate_k * 24
                     + expanded_edges * 160 + (ns + nr) * 512 + 512 * 1024**2)
    elif config["method"] == "cosine" or (config["method"] == "pearson"
            and all(matrix_storage(config[key])["sparse"] for key in ("spatial", "reference"))):
        storage = [matrix_storage(config[key]) for key in ("spatial", "reference")]
        estimated = sum(item["working_bytes"] for item in storage) + (slots if slots is not None else ns) * nr * 48 + 256 * 1024**2
        if config["method"] == "cosine" and any(item["sparse"] for item in storage):
            # Dense inputs converted to sparse can require extra index storage.
            estimated += sum(item["stored_entries"] * 32 for item in storage if not item["sparse"])
    else:
        estimated = estimate_dense(ns, nr, max(gs, gr), slots=slots)
    if config["method"] == "tangram":
        estimated += ns * nr * 48 + 1024**3
    elif config["method"] == "scvi_latent":
        parameters = config.get("method_parameters", {})
        n_features = max(gs, gr)
        n_hidden = int(parameters.get("n_hidden", 128))
        n_layers = int(parameters.get("n_layers", 1))
        n_latent = int(parameters.get("n_latent", 10))
        batch_size = min(int(parameters.get("batch_size", 128)), ns + nr)
        # Bound encoder and multi-head decoder feature projections plus Adam state.
        model_parameters = (4 * n_features * n_hidden
                            + max(0, n_layers - 1) * n_hidden**2
                            + n_hidden * n_latent + 2 * n_features)
        estimated += ((ns + nr) * n_features * 32 + ns * nr * 16
                      + model_parameters * 32
                      + batch_size * n_hidden * n_layers * 32
                      + 2 * 1024**3)
    # Bound original paired storage plus selected rows without assuming all assays are dense.
    for name, path in config.get("paired_modalities", {}).items():
        if name == "rna" and path == config["reference"]:
            # The mapping reference is already included in the base estimate.
            continue
        storage = matrix_storage(path)
        rows, columns = storage["shape"]
        selected = slots if slots is not None else ns
        estimated += storage["working_bytes"] + min(storage["stored_entries"], selected * columns) * 32
    output = Path(config["output"])
    if output.exists():
        raise ContractError("output already exists; use a new run directory")
    if not output.parent.is_dir():
        raise ContractError("create/select an existing output parent")
    resource = preflight(estimated, Budget(**config.get("budget", {})), output.parent)
    if config["method"] == "native_score_graph":
        # Validate native edge axes only after the conservative archive-size estimate
        # has passed the resource gate, since loading a compressed graph materializes it.
        with np.load(Path(config["score_graph"]) / "edges.npz", allow_pickle=False) as archive:
            if set(archive.files) != {"row_indices", "column_indices", "scores"}:
                raise ContractError("unexpected sparse edge fields")
            edge_rows = archive["row_indices"]
            edge_columns = archive["column_indices"]
            edge_scores = archive["scores"]
        if (edge_rows.ndim != 1 or edge_columns.shape != edge_rows.shape
                or edge_scores.shape != edge_rows.shape
                or edge_rows.dtype.kind not in "iu" or edge_columns.dtype.kind not in "iu"
                or (edge_rows < 0).any() or (edge_rows >= ns).any()
                or (edge_columns < 0).any() or (edge_columns >= candidate_count).any()
                or not np.isfinite(edge_scores).all()):
            raise ContractError("sparse edge arrays do not match the frozen input axes or contain invalid scores")
    return dict(resource, spatial_shape=[ns, gs], reference_shape=[nr, gr],
                spatial_ids_checked=len(spatial_ids), reference_ids_checked=len(reference_ids),
                reference_assignment_instances=candidate_count,
                paired_modality_axes=paired_axes, **score_graph_preflight)


def code_identity():
    root = Path(__file__).resolve().parents[2]
    explicit_commit = os.environ.get("SPATIALMAPKIT_GIT_COMMIT")
    if explicit_commit is not None:
        dirty_value = os.environ.get("SPATIALMAPKIT_WORKTREE_DIRTY")
        if (len(explicit_commit) != 40
                or any(character not in "0123456789abcdef" for character in explicit_commit.lower())
                or dirty_value not in {"true", "false"}):
            raise RuntimeError("explicit SpatialMapKit code identity requires a 40-digit commit and WORKTREE_DIRTY=true|false")
        return {"package_version": __version__, "git_commit": explicit_commit.lower(),
                "worktree_dirty": dirty_value == "true",
                "dependencies": {name: version(name) for name in ("numpy", "scipy", "anndata", "psutil")}}
    try:
        commit = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"],
                                          stderr=subprocess.DEVNULL, text=True).strip()
        dirty = bool(subprocess.check_output(["git", "-C", str(root), "status", "--porcelain"], text=True).strip())
    except (subprocess.CalledProcessError, FileNotFoundError):
        commit, dirty = "unavailable", None
    return {"package_version": __version__, "git_commit": commit, "worktree_dirty": dirty,
            "dependencies": {name: version(name) for name in ("numpy", "scipy", "anndata", "psutil")}}


def execute(config):
    inspection = inspect_run(config)
    output = Path(config["output"])
    output.mkdir()
    started = time.monotonic()
    write_json(output / "run_config.json", dict(config, code_version=code_identity()))
    write_json(output / "preflight.json", inspection)
    try:
        spatial = read_matrix(config["spatial"])
        reference = read_matrix(config["reference"])
        spatial_split = spatial.uns.get("spatialmapkit_feature_split")
        reference_split = reference.uns.get("spatialmapkit_feature_split")
        feature_split = None
        if spatial_split is not None or reference_split is not None:
            if (not isinstance(spatial_split, dict) or not isinstance(reference_split, dict)
                    or spatial_split.get("split_id") != reference_split.get("split_id")
                    or not isinstance(spatial_split.get("split_id"), str) or not spatial_split.get("split_id")
                    or spatial_split.get("role") != "mapping_input_spatial_rna"
                    or reference_split.get("role") != "mapping_input_reference_rna"):
                raise ContractError("spatial/reference feature-split metadata must bind the matching input roles and split ID")
            matching_features = list(map(str, spatial_split.get("matching_features", [])))
            heldout_features = list(map(str, spatial_split.get("heldout_features", [])))
            reference_matching_features = list(map(str, reference_split.get("matching_features", [])))
            reference_heldout_features = list(map(str, reference_split.get("heldout_features", [])))
            feature_seed = spatial_split.get("feature_seed")
            if (not matching_features or not heldout_features
                    or isinstance(feature_seed, (bool, np.bool_))
                    or not isinstance(feature_seed, (int, np.integer))
                    or len(set(matching_features)) != len(matching_features)
                    or len(set(heldout_features)) != len(heldout_features)
                    or set(matching_features) & set(heldout_features)
                    or set(matching_features) != set(map(str, spatial.var_names))
                    or set(matching_features) != set(map(str, reference.var_names))
                    or reference_matching_features != matching_features
                    or reference_heldout_features != heldout_features):
                raise ContractError("feature-split inputs must contain exactly the declared disjoint matching features")
            feature_split = {"split_id": spatial_split["split_id"],
                "feature_seed": int(feature_seed),
                "matching_features": matching_features, "heldout_features": heldout_features}
        candidate_route = False
        if config["method"] == "native_score_graph":
            genes = []
        else:
            left, right, genes = common_expression(spatial, reference)
            if feature_split is not None and set(genes) != set(feature_split["matching_features"]):
                raise ContractError("method feature intersection differs from the frozen matching feature set")
            required_spatial = (np.ones(spatial.n_obs, dtype=bool)
                if config["task"] == "cell_unique" else np.asarray(config["capacities"]) > 0)
            input_profile_support = _require_observed_profiles(
                left, right, spatial.obs_names.tolist(), reference.obs_names.tolist(), required_spatial)
        if config["method"] in {"pearson", "cosine"}:
            required_assignments = (spatial.n_obs if config["task"] == "cell_unique"
                                    else sum(int(value) for value in config["capacities"]))
            require_candidate_rows(left, right, metric=config["method"],
                                   required_spatial=required_spatial,
                                   required_assignments=required_assignments)
        provenance = {"method": config["method"], "method_status": "reference_comparator",
                      "score_semantics": "similarity", "shared_features": genes,
                      "truth_read": False, "reference_pool_subsampled": False}
        if config["method"] != "native_score_graph":
            provenance["input_profile_support"] = input_profile_support
        if feature_split is not None:
            provenance["feature_split"] = feature_split
            if "rna" not in config.get("paired_modalities", {}):
                raise ContractError("frozen spot RNA feature-split inputs require the held-out paired RNA transfer source")
        feature_holdout = spatial.uns.get("spatialmapkit_feature_holdout")
        if feature_holdout is not None:
            if not isinstance(feature_holdout, dict):
                raise ContractError("mapping input feature holdout metadata is malformed")
            training_features = list(feature_holdout.get("training_feature_ids", ()))
            heldout_features = list(feature_holdout.get("heldout_feature_ids", ()))
            if (feature_holdout.get("operation") != "spatial_feature_holdout_prepare"
                    or feature_holdout.get("role") != "mapping_input_spatial_training_features"
                    or set(training_features).intersection(heldout_features)):
                raise ContractError("mapping input feature holdout metadata does not match its exact scoring feature axis")
            if config["method"] == "native_score_graph":
                spatial_features = list(map(str, spatial.var_names))
                reference_features = list(map(str, reference.var_names))
                if (training_features != genes and genes
                        or training_features != spatial_features
                        or training_features != reference_features):
                    raise ContractError("external method training features must exactly match both frozen mapping input axes")
                genes = training_features
                provenance["shared_features"] = genes
            elif training_features != genes:
                raise ContractError("mapping input feature holdout metadata does not match its exact scoring feature axis")
            provenance["feature_holdout"] = {
                "operation": str(feature_holdout["operation"]),
                "schema_version": int(feature_holdout["schema_version"]),
                "dataset_id": str(feature_holdout["dataset_id"]),
                "role": str(feature_holdout["role"]),
                "feature_seed": int(feature_holdout["feature_seed"]),
                "holdout_fraction": float(feature_holdout["holdout_fraction"]),
                "training_feature_ids": training_features,
                "heldout_feature_ids": heldout_features,
                "source_path": str(feature_holdout["source_path"]),
                "mapping_input_forbidden": bool(feature_holdout["mapping_input_forbidden"])}
        if config["method"] == "native_score_graph":
            from .score_io import read_score_graph
            from .sparse_matching import assign_sparse_cells, assign_sparse_spots
            row_edges, column_edges, edge_scores, graph_manifest = read_score_graph(
                config["score_graph"], spatial.obs_names.tolist(), reference.obs_names.tolist(),
                expected_feature_ids=genes if feature_holdout is not None else None,
                allow_feature_subset=feature_holdout is not None)
            provenance.update(native_score_manifest=graph_manifest, method_status="developer_interchange",
                              score_semantics=graph_manifest["score_semantics"])
            if config["task"] == "cell_unique":
                result = assign_sparse_cells(row_edges, column_edges, edge_scores,
                    spatial.obs_names.tolist(), reference.obs_names.tolist(), provenance=provenance)
            else:
                instance_ids = graph_manifest.get("reference_instance_ids")
                source_ids = graph_manifest.get("reference_instance_source_ids")
                decoder_reference_ids = instance_ids if instance_ids is not None else reference.obs_names.tolist()
                capacity_provenance = config.get("capacity_provenance")
                if capacity_provenance:
                    provenance["capacity_input"] = capacity_provenance
                result = assign_sparse_spots(row_edges, column_edges, edge_scores,
                    spatial.obs_names.tolist(), decoder_reference_ids, config["capacities"],
                    capacity_source=config["capacity_source"], provenance=provenance)
                if instance_ids is not None:
                    source_by_instance = dict(zip(instance_ids, source_ids))
                    selected_instances = result.reference_ids
                    selected_sources = tuple(source_by_instance[item] for item in selected_instances)
                    result = MappingResult(result.spatial_ids, selected_sources, result.scores,
                        result.task,
                        dict(result.provenance,
                             reference_sampling="cytospace_with_replacement",
                             reference_replacement_count=len(selected_sources) - len(set(selected_sources))),
                        reference_instance_ids=selected_instances)
            graph_reference_ids = graph_manifest.get("reference_instance_ids", reference.obs_names.tolist())
            graph_source_ids = graph_manifest.get("reference_instance_source_ids", reference.obs_names.tolist())
            np.savez_compressed(output / "native_scores.npz", row_indices=row_edges,
                column_indices=column_edges, scores=edge_scores,
                spatial_ids=np.asarray(spatial.obs_names, dtype=str),
                reference_ids=np.asarray(graph_reference_ids, dtype=str),
                reference_source_ids=np.asarray(graph_source_ids, dtype=str))
        elif config["method"] == "tangram":
            from .tangram_adapter import native_scores
            scores, support, native_provenance = native_scores(spatial, reference, genes, config.get("method_parameters", {}))
            _persist_training_history(output, native_provenance)
            provenance.update(native_provenance)
        elif config["method"] == "scvi_latent":
            from .scvi_adapter import native_scores
            scores, support, native_provenance = native_scores(spatial, reference, genes,
                config.get("method_parameters", {}), artifact_dir=output / "scvi_artifacts")
            _persist_training_history(output, native_provenance)
            provenance.update(native_provenance)
        else:
            candidate_route = use_sparse_candidates(config["method"], config.get("method_parameters", {}),
                                                    spatial.n_obs, reference.n_obs)
            if candidate_route:
                settings = checked_correlation_parameters(config.get("method_parameters", {}))
                required = (np.ones(spatial.n_obs, dtype=bool) if config["task"] == "cell_unique"
                            else np.asarray(config["capacities"]) > 0)
                query_rows, candidate_columns, candidate_scores, candidate_meta = correlation_candidate_scores(
                    left, right, metric=config["method"], candidate_k=settings["max_candidate_k"],
                    block_rows=settings["block_rows"], required_spatial=required)
                from .sparse_matching import assign_sparse_cells, assign_sparse_spots
                start_k = settings["candidate_k"]
                if config["task"] == "spot_capacity":
                    start_k = max(start_k, int(np.asarray(config["capacities"]).max(initial=0)))
                result = None
                last_error = None
                expansion_steps = 0
                while True:
                    expansion_steps += 1
                    k = min(start_k, candidate_columns.shape[1])
                    edge_rows = np.repeat(query_rows, k)
                    edge_columns = candidate_columns[:, :k].ravel()
                    edge_scores = candidate_scores[:, :k].ravel()
                    try:
                        sparse_provenance = dict(provenance)
                        sparse_provenance.update(candidate_meta)
                        sparse_provenance.update(scoring_mode="sparse_candidates", candidate_k=k,
                            candidate_k_max=int(candidate_columns.shape[1]),
                            candidate_global_optimum_guaranteed=False,
                            candidate_expansion_steps=expansion_steps)
                        if config["task"] == "cell_unique":
                            result = assign_sparse_cells(edge_rows, edge_columns, edge_scores,
                                spatial.obs_names.tolist(), reference.obs_names.tolist(), provenance=sparse_provenance)
                        else:
                            capacity_provenance = config.get("capacity_provenance")
                            if capacity_provenance:
                                sparse_provenance["capacity_input"] = capacity_provenance
                            result = assign_sparse_spots(edge_rows, edge_columns, edge_scores,
                                spatial.obs_names.tolist(), reference.obs_names.tolist(), config["capacities"],
                                capacity_source=config["capacity_source"], provenance=sparse_provenance)
                        break
                    except InfeasibleMapping as exc:
                        last_error = exc
                        if k >= candidate_columns.shape[1]:
                            raise InfeasibleMapping(
                                f"sparse candidate graph remained infeasible at {k} candidates per query; "
                                "increase max_candidate_k or inspect candidate support") from last_error
                        start_k = min(candidate_columns.shape[1], max(k + 1, k * 2))
                np.savez_compressed(output / "candidate_scores.npz", row_indices=edge_rows,
                    column_indices=edge_columns, scores=edge_scores,
                    spatial_ids=np.asarray(spatial.obs_names, dtype=str),
                    reference_ids=np.asarray(reference.obs_names, dtype=str),
                    scoring_mode=np.asarray("sparse_candidates"), candidate_k=np.asarray(k))
                provenance.update(result.provenance)
                candidate_route = True
                scores = support = None
            else:
                scores, support = correlation_scores(left, right, metric=config["method"])
        if config["method"] != "native_score_graph" and not candidate_route:
            args = (scores, support, spatial.obs_names.tolist(), reference.obs_names.tolist())
            if config["method"] == "tangram":
                # Keep native positive-probability support distinct from any
                # legacy decoding restriction, including on failed matching.
                np.savez_compressed(output / "native_scores.npz", scores=scores, support=support,
                                    native_support=scores > 0,
                                    spatial_ids=np.asarray(spatial.obs_names, dtype=str),
                                    reference_ids=np.asarray(reference.obs_names, dtype=str))
            if config["task"] == "cell_unique":
                result = assign_cells(*args, provenance=provenance)
            else:
                capacity_provenance = config.get("capacity_provenance")
                if capacity_provenance:
                    provenance["capacity_input"] = capacity_provenance
                result = assign_spots(*args, config["capacities"], capacity_source=config["capacity_source"],
                                      provenance=provenance)
            # Native scores and explicit support remain available for audit.
            if config["method"] != "tangram":
                np.savez_compressed(output / "native_scores.npz", scores=scores, support=support,
                                    spatial_ids=np.asarray(spatial.obs_names, dtype=str),
                                    reference_ids=np.asarray(reference.obs_names, dtype=str))
        write_json(output / "mapping.json", result.as_dict())
        reconstruction = transfer_paired(result, reference, modality_name="rna")
        if "spatial" in spatial.obsm:
            by_id = {name: i for i, name in enumerate(spatial.obs_names)}
            reconstruction.obsm["spatial"] = np.asarray(spatial.obsm["spatial"])[[by_id[s] for s in result.spatial_ids]]
        reconstruction.write_h5ad(output / "selected_reference_rna.h5ad")
        for name, path in config.get("paired_modalities", {}).items():
            same_reference_rna = name == "rna" and path == config["reference"]
            paired = reference if same_reference_rna else read_matrix(path)
            if feature_split is not None and name == "rna":
                paired_split = paired.uns.get("spatialmapkit_feature_split")
                if (not isinstance(paired_split, dict)
                        or paired_split.get("split_id") != feature_split["split_id"]
                        or paired_split.get("role") != "paired_reference_rna_transfer_only"
                        or set(map(str, paired.var_names)) != set(feature_split["heldout_features"])
                        or list(map(str, paired_split.get("heldout_features", []))) != feature_split["heldout_features"]
                        or list(map(str, paired_split.get("matching_features", []))) != feature_split["matching_features"]):
                    raise ContractError("paired RNA must match the frozen split and contain only post-assignment held-out features")
            transferred = (reconstruction if same_reference_rna
                           else transfer_paired(result, paired, modality_name=name))
            if not same_reference_rna and "spatial" in reconstruction.obsm:
                transferred.obsm["spatial"] = reconstruction.obsm["spatial"].copy()
            transferred.write_h5ad(output / f"transferred_{name}.h5ad")
        report = {"status": "completed", "task": result.task, "assignments": len(result.reference_ids),
                  "unique_reference_count": len(set(result.reference_ids)), "truth_read": False,
                  "elapsed_seconds": time.monotonic() - started,
                  "reference_replacement_count": (result.provenance.get("reference_replacement_count", 0)),
                  "claim": "complete assignment-instance mapping and original measured-value transfer; accuracy not evaluated"}
        write_json(output / "result.json", report)
        return report
    except Exception as exc:
        write_json(output / "failure.json", {"status": "failed", "error_type": type(exc).__name__,
                   "message": str(exc), "partial_outputs_are_not_success": True})
        raise
