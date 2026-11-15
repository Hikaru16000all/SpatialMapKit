"""Run pinned upstream SWOT and export native transport scores as a score graph.

Reads only the supplied truth-free spatial and reference H5ADs. It never reads
the independent capacity or evaluation files.
"""
import argparse
import importlib.metadata
import json
import platform
import resource
import subprocess
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

SWOT_COMMIT = "cb364d2e3716bea606b79ff2ea54f0a07a3db477"
OVERHEAD_BYTES = 1_073_741_824
PARAMETERS = {
    "api": "SWOTscsm.compute_transportplan",
    "knn_scale_method": "MinMaxScaler", "save_dis": True, "Spa_cost": True,
    "knn_metric_d12": "correlation", "n_neighbors_cell": 5,
    "n_neighbors_spot": 5, "n_neighbors_pos": 5,
    "cluster": "cell_types", "cluster_method": "Leiden",
    "resolu_cluster": 0.2, "verbose": False,
    "ps_bandwidth": 0.1, "sp_bandwidth": 0.1,
    "save_sw": True, "roh_indiff": 10, "roh_outsam": 10,
    "cost2": None, "alpha": 0.1, "lamda": 10.0, "ent_reg": 0.1,
    "initdis_method": "minus", "save_swusot": True, "use_gpu": False,
    "swot_internal_numItermax": 5,
}


def read_inputs(spatial_path, reference_path):
    spatial = ad.read_h5ad(spatial_path)
    reference = ad.read_h5ad(reference_path)
    for label, data in (("spatial", spatial), ("reference", reference)):
        if not data.obs_names.is_unique or not data.var_names.is_unique:
            raise ValueError(f"{label} observation and feature IDs must be unique")
        if data.n_obs == 0 or data.n_vars == 0:
            raise ValueError(f"{label} H5AD must be nonempty")
    if "spatial" not in spatial.obsm:
        raise ValueError("spatial H5AD requires obsm['spatial'] coordinates")
    if "cell_types" not in reference.obs or reference.obs["cell_types"].isna().any():
        raise ValueError("reference H5AD requires nonmissing cell_types annotation")
    reference_features = set(reference.var_names.astype(str))
    shared = [f for f in spatial.var_names.astype(str) if f in reference_features]
    if len(shared) < 2:
        raise ValueError("SWOT requires at least two exact shared feature IDs")
    coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
    if coordinates.shape != (spatial.n_obs, 2) or not np.isfinite(coordinates).all():
        raise ValueError("coordinates must be finite n_obs × 2 values")
    n_spots, n_cells, n_features = spatial.n_obs, reference.n_obs, len(shared)
    expression_bytes = 8 * n_features * (n_spots + n_cells)
    pairwise_entries = n_cells*n_cells + n_spots*n_spots + 2*n_cells*n_spots
    estimated = 6*expression_bytes + 32*pairwise_entries*8 + OVERHEAD_BYTES
    return spatial, reference, shared, coordinates, {
        "spatial_units": int(n_spots), "reference_cells": int(n_cells),
        "shared_features": int(n_features),
        "shared_feature_order": "spatial H5AD order; exact ID intersection",
        "reference_celltype_count": int(reference.obs["cell_types"].nunique()),
        "estimated_working_bytes": int(estimated), "estimate_not_measured": True,
    }


def dense_values(data, features):
    value = data[:, features].X
    result = value.toarray() if sparse.issparse(value) else np.asarray(value)
    result = np.asarray(result, dtype=np.float64)
    if not np.isfinite(result).all() or (result < 0).any():
        raise ValueError("expression inputs must be finite nonnegative values")
    return result


def git_identity():
    repo = Path(__file__).resolve().parents[2]
    commit = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                            check=True, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "-C", str(repo), "status", "--porcelain"],
                                check=True, capture_output=True, text=True).stdout.strip())
    return commit, dirty


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)+"\n",
                    encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--memory-gib", type=float, default=16)
    parser.add_argument("--inspect", action="store_true",
                        help="validate inputs and estimate memory without running SWOT")
    args = parser.parse_args()
    if args.memory_gib <= 0:
        parser.error("--memory-gib must be positive")
    if args.output_root.exists():
        raise SystemExit(f"refusing to overwrite existing output: {args.output_root}")
    if not args.spatial.is_file() or not args.reference.is_file():
        raise SystemExit("both spatial and reference H5AD inputs must exist")
    spatial, reference, features, xy, preflight = read_inputs(args.spatial, args.reference)
    preflight["memory_budget_bytes"] = int(args.memory_gib * 1024**3)
    if preflight["estimated_working_bytes"] > preflight["memory_budget_bytes"]:
        raise SystemExit("preflight estimate exceeds declared memory budget")
    print(json.dumps(preflight, indent=2))
    if args.inspect:
        return

    args.output_root.mkdir(parents=True)
    upstream = args.output_root / "upstream"
    upstream.mkdir()
    started = time.perf_counter()
    spatial_ids = spatial.obs_names.astype(str).tolist()
    reference_ids = reference.obs_names.astype(str).tolist()
    sc_exp = pd.DataFrame(dense_values(reference, features).T,
                          index=features, columns=reference_ids)
    st_exp = pd.DataFrame(dense_values(spatial, features).T,
                          index=features, columns=spatial_ids)
    sc_meta = pd.DataFrame({"cell_types": reference.obs["cell_types"].astype(str).to_numpy()},
                           index=reference_ids)
    st_xy = pd.DataFrame(xy, index=spatial_ids, columns=["X", "Y"])

    from SWOT.swot import SWOTscsm
    model = SWOTscsm(sc_exp=sc_exp, sc_meta=sc_meta, st_exp=st_exp, st_xy=st_xy,
                     file_path=str(upstream)+"/", use_gpu=False)
    plan = model.compute_transportplan(
        knn_scale_method=PARAMETERS["knn_scale_method"], save_dis=PARAMETERS["save_dis"],
        Spa_cost=PARAMETERS["Spa_cost"], knn_metric_d12=PARAMETERS["knn_metric_d12"],
        n_neighbors_cell=PARAMETERS["n_neighbors_cell"],
        n_neighbors_spot=PARAMETERS["n_neighbors_spot"],
        n_neighbors_pos=PARAMETERS["n_neighbors_pos"], cluster=PARAMETERS["cluster"],
        cluster_method=PARAMETERS["cluster_method"], resolu_cluster=PARAMETERS["resolu_cluster"],
        verbose=PARAMETERS["verbose"], ps_bandwidth=PARAMETERS["ps_bandwidth"],
        sp_bandwidth=PARAMETERS["sp_bandwidth"], save_sw=PARAMETERS["save_sw"],
        roh_indiff=PARAMETERS["roh_indiff"], roh_outsam=PARAMETERS["roh_outsam"],
        cost2=PARAMETERS["cost2"], alpha=PARAMETERS["alpha"], lamda=PARAMETERS["lamda"],
        ent_reg=PARAMETERS["ent_reg"], initdis_method=PARAMETERS["initdis_method"],
        save_swusot=PARAMETERS["save_swusot"])
    if list(plan.index.astype(str)) != reference_ids or list(plan.columns.astype(str)) != spatial_ids:
        raise ValueError("native SWOT transport ID axes differ from the complete input axes")
    cell_by_spot = np.asarray(plan.to_numpy(), dtype=np.float64)
    if cell_by_spot.shape != (len(reference_ids), len(spatial_ids)):
        raise ValueError("native SWOT transport matrix has unexpected shape")
    if not np.isfinite(cell_by_spot).all() or (cell_by_spot < 0).any():
        raise ValueError("native SWOT transport matrix contains nonfinite or negative values")
    graph_scores = cell_by_spot.T
    rows, cols = np.nonzero(graph_scores > 0)
    scores = graph_scores[rows, cols]
    if not scores.size:
        raise ValueError("native SWOT transport matrix has no positive supported edges")

    graph = args.output_root / "score_graph"
    graph.mkdir()
    np.savez_compressed(graph/"edges.npz", row_indices=rows.astype(np.int64),
                        column_indices=cols.astype(np.int64), scores=scores.astype(np.float64))
    adapter_commit, adapter_dirty = git_identity()
    packages = {name: importlib.metadata.version(name)
                for name in ("SWOT", "numpy", "pandas", "scipy", "torch", "POT")}
    adaptation = ("Transpose SWOT's native reference-cell-by-spot transport plan into "
        "spatial-by-reference orientation; omit exactly-zero values as unsupported; retain "
        "every positive native score without thresholding or renormalization; apply the "
        "separately declared SpatialMapKit fixed-capacity decoder. SWOT receives reference "
        "cell_types and spatial coordinates as native inputs.")
    write_json(graph/"manifest.json", {
        "schema_version": 1, "method_id": "SWOTscsm", "source_version": SWOT_COMMIT,
        "score_semantics": "transport", "orientation": "spatial_by_reference",
        "spatial_ids": spatial_ids, "reference_ids": reference_ids, "feature_ids": features,
        "adaptation": adaptation, "truth_input_used": False,
        "candidate_policy": "explicit_native_support",
        "environment": {"python": platform.python_version(), "packages": packages,
            "spatialmapkit_adapter_commit": adapter_commit,
            "spatialmapkit_adapter_worktree_dirty": adapter_dirty},
        "method_parameters": dict(PARAMETERS), "model_assets": {},
    })
    result = {
        "status": "completed", "method_id": "SWOTscsm", "source_version": SWOT_COMMIT,
        "adapter_commit": adapter_commit, "adapter_worktree_dirty": adapter_dirty,
        "spatial_units": len(spatial_ids), "reference_cells": len(reference_ids),
        "shared_features": len(features), "transport_shape_reference_by_spatial": list(cell_by_spot.shape),
        "positive_native_edges": int(scores.size),
        "zero_native_entries_omitted_as_unsupported": int(cell_by_spot.size-scores.size),
        "positive_score_min": float(scores.min()), "positive_score_max": float(scores.max()),
        "truth_input_used": False, "wall_seconds": float(time.perf_counter()-started),
        "process_peak_rss_bytes": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024),
        "preflight": preflight, "score_graph": str(graph),
        "claim": "native SWOT scores exported for downstream fixed-capacity assignment; no biological accuracy claim",
    }
    write_json(args.output_root/"producer_result.json", result)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
