"""Run pinned CelLink UOT and export its native transport as a score graph.

This is an adapted RNA-to-RNA application of CelLink 0.1.5. The project-side
exact spot-capacity decoder is a separate transformation of its native soft
transport. Run the producer in a separately licensed, resource-supervised
environment; no evaluator truth is read here.
"""
from importlib.metadata import version
import argparse
import importlib
import json
from pathlib import Path
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from spatialmapkit.score_io import write_score_graph


CELINK_VERSION = "0.1.5"


def load_celink():
    if version("cellink-luo") != CELINK_VERSION:
        raise RuntimeError(f"this producer requires cellink-luo=={CELINK_VERSION}")
    utilities = importlib.import_module("cellink.utils")
    shim_used = not hasattr(utilities, "cosine_distance")
    if shim_used:
        def unused_cosine_distance(*_args, **_kwargs):
            raise RuntimeError("the pinned corr route must not call the missing cosine_distance symbol")
        utilities.cosine_distance = unused_cosine_distance
    module = importlib.import_module("cellink.model")
    return module, shim_used


def restore_transport_axes(transport, target_order, reference_order, n_target, n_reference):
    transport = np.asarray(transport)
    target_order = np.asarray(target_order, dtype=np.int64)
    reference_order = np.asarray(reference_order, dtype=np.int64)
    if transport.shape != (n_target, n_reference):
        raise ValueError("native CelLink transport has unexpected dimensions")
    if (target_order.shape != (n_target,) or reference_order.shape != (n_reference,)
            or not np.array_equal(np.sort(target_order), np.arange(n_target))
            or not np.array_equal(np.sort(reference_order), np.arange(n_reference))):
        raise ValueError("CelLink partitions do not cover each frozen axis exactly once")
    restored = np.empty_like(transport)
    restored[np.ix_(target_order, reference_order)] = transport
    return restored


def validate_transport(transport):
    values = np.asarray(transport)
    if values.ndim != 2 or not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("native CelLink transport must be a finite nonnegative matrix")
    row_mass = values.sum(axis=1)
    if (row_mass <= 0).any():
        raise ValueError("native CelLink transport contains a target without positive support")
    return {"target_row_mass_min": float(row_mass.min()),
            "target_row_mass_max": float(row_mass.max()),
            "target_row_mass_zero_count": int(np.count_nonzero(row_mass == 0))}


def estimate_working_bytes(target, reference, n_shared):
    pairs = int(target.n_obs) * int(reference.n_obs)
    method_bytes = 8 * (
        int(reference.n_obs) * int(reference.n_vars)
        + int(target.n_obs) * int(target.n_vars)
        + 3 * pairs
        + int(target.n_obs) * int(reference.n_vars)
        + int(target.n_obs) * n_shared
        + int(reference.n_obs) * n_shared
    )
    # The common score-graph writer materializes two int64 axes and one float64
    # score for every positive transport edge. Use complete support as the
    # pre-run upper bound; never truncate the native graph to fit a budget.
    graph_arrays = 24 * pairs
    return method_bytes + graph_arrays + 2 * 1024**3


def export_score_graph(graph_dir, transport, spatial_ids, reference_ids, features,
                       environment, parameters):
    values = np.asarray(transport)
    rows, columns = np.nonzero(values > 0)
    write_score_graph(graph_dir, row_indices=rows, column_indices=columns,
        scores=values[rows, columns], spatial_ids=spatial_ids,
        reference_ids=reference_ids, method_id="CelLink",
        source_version="cellink-luo==0.1.5", score_semantics="transport",
        adaptation=("RNA-to-RNA application of native CelLink reciprocal UOT; CP10K/log1p "
            "normalization uses only frozen mapping features; all positive native transport "
            "edges are retained; SpatialMapKit exact capacity decoding is separate."),
        environment=environment, method_parameters=parameters, feature_ids=features)
    return int(len(rows))


def run(spatial_path, reference_path, output_dir, max_working_bytes):
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(output_dir)
    if max_working_bytes <= 0:
        raise ValueError("max_working_bytes must be positive")
    import scanpy as sc
    celink_model, shim_used = load_celink()
    spatial = ad.read_h5ad(spatial_path)
    reference = ad.read_h5ad(reference_path)
    if not spatial.obs_names.is_unique or not reference.obs_names.is_unique:
        raise ValueError("CelLink inputs require unique frozen cell IDs")
    if not spatial.var_names.is_unique or not reference.var_names.is_unique:
        raise ValueError("CelLink inputs require unique frozen feature IDs")
    if "spatial" not in spatial.obsm:
        raise ValueError("spatial input lacks its registered coordinate axis")
    coordinates = np.asarray(spatial.obsm["spatial"], dtype=np.float64)
    if coordinates.shape != (spatial.n_obs, 2) or not np.isfinite(coordinates).all():
        raise ValueError("spatial coordinate axis must be finite n_obs × 2")
    reference_features = set(reference.var_names.astype(str))
    features = [str(feature) for feature in spatial.var_names if str(feature) in reference_features]
    if len(features) < 2:
        raise ValueError("fewer than two exact shared mapping features")
    estimated_bytes = estimate_working_bytes(spatial, reference, len(features))
    if estimated_bytes > max_working_bytes:
        raise MemoryError(f"conservative complete-support estimate {estimated_bytes} exceeds declared cap")

    # Strip annotations so the pinned method uses its native no-cell-type UOT
    # branch. Normalize only the frozen mapping feature axes; held-out features
    # are absent from both producer inputs.
    full_target = ad.AnnData(spatial.X.copy(),
        obs=pd.DataFrame(index=spatial.obs_names.copy()),
        var=pd.DataFrame(index=spatial.var_names.astype(str)),
        obsm={"spatial": coordinates.copy()})
    full_reference = ad.AnnData(reference.X.copy(),
        obs=pd.DataFrame(index=reference.obs_names.copy()),
        var=pd.DataFrame(index=reference.var_names.astype(str)))
    sc.pp.normalize_total(full_target, target_sum=10000)
    sc.pp.log1p(full_target)
    sc.pp.normalize_total(full_reference, target_sum=10000)
    sc.pp.log1p(full_reference)
    shared_target = full_target[:, features].copy()
    shared_reference = full_reference[:, features].copy()
    if hasattr(shared_target.X, "toarray"):
        shared_target.X = shared_target.X.toarray()
    if hasattr(shared_reference.X, "toarray"):
        shared_reference.X = shared_reference.X.toarray()

    started = time.monotonic()
    parameters = {"wt1": 0.3, "wt2": 0.3, "n_neighbors": 10, "lambd": 0.005,
        "matching_ratio": 1, "reg": 0.005, "reg_m1": [20, 0.1],
        "reg_m2": [0.1, 20], "numItermax": 1000, "metric": "corr",
        "iterative": True, "sparse": False, "BOT": True, "partition_seed": 100}
    with threadpool_limits(limits=1):
        model = celink_model.Cellink(full_target, full_reference, shared_target,
            shared_reference, partition=True)
        model.split_into_batches([shared_target, shared_reference],
            maximum_batch_size=max(spatial.n_obs, reference.n_obs), seed=100, verbose=True)
        model.alignment(**{key: value for key, value in parameters.items()
                           if key != "partition_seed"}, verbose=True)
    if len(model.partition1) != 1 or len(model.partition2) != 1:
        raise ValueError("CelLink produced multiple partitions; global score graph is undefined")
    transport = restore_transport_axes(model.cell_correspondence_partition1[0],
        model.partition1[0], model.partition2[0], spatial.n_obs, reference.n_obs)
    support = validate_transport(transport)
    output_dir.mkdir(parents=True)
    graph_dir = output_dir / "score_graph"
    environment = {"python": sys.version.split()[0], "scanpy": sc.__version__,
            "anndata": ad.__version__, "cellink_luo": CELINK_VERSION,
            "source_import_compatibility_shim": "fail-fast unused cosine_distance" if shim_used else "none"}
    edge_count = export_score_graph(graph_dir, transport,
        spatial.obs_names.astype(str).tolist(), reference.obs_names.astype(str).tolist(),
        features, environment, parameters)
    report = {"status": "PASS", "method": "CelLink", "method_version": CELINK_VERSION,
        "adapted": True, "adaptation_label": "经改编",
        "mapping_output_type": "native_soft_transport_score_graph",
        "truth_input_used": False, "target_count": int(spatial.n_obs),
        "reference_count": int(reference.n_obs), "feature_count": len(features),
        "transport_shape": list(transport.shape), "native_support": support,
        "supported_edge_count": edge_count,
        "estimated_complete_support_working_bytes": int(estimated_bytes),
        "declared_working_bytes": int(max_working_bytes),
        "elapsed_seconds": time.monotonic() - started,
        "project_decoder": "exact spot-capacity decoder; changes native soft/unbalanced semantics"}
    (output_dir / "producer_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--max-working-gib", type=float, required=True)
    args = parser.parse_args()
    if not np.isfinite(args.max_working_gib) or args.max_working_gib <= 0:
        parser.error("--max-working-gib must be finite and positive")
    print(json.dumps(run(args.spatial, args.reference, args.output,
        int(args.max_working_gib * 1024**3)), ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
