"""Produce a full native TangramRefinement score graph for SpatialMapKit.

Example (run inside the pinned producer environment):
    python tangramrefinement_external.py SPATIAL.h5ad REFERENCE.h5ad SCORE_GRAPH \
        --source-root /path/to/extracted/upstream/source \
        --source-commit 5e9eae39cace605d0563563c6df1a49c11651abf \
        --celltype-col cell_subclass \
        --reference-annotations REFERENCE_WITH_LABELS.h5ad

The producer is separate from decoding: it runs the pinned combi variant in
``mode='cells'`` and exports every positive native cell-to-spot probability.
It requires a reference annotation column because the benchmarked combi preset
uses the native cell-island loss. The annotation is not evaluator truth.

Run from the pinned TangramRefinement environment. The parent process
supervises the worker against declared process-tree RSS, wall-time, disk and
output limits. The native graph is never truncated to fit a budget.
"""
import argparse
from importlib.metadata import version
import json
import os
import platform
from pathlib import Path
import psutil
import shutil
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

PROJECT_SRC = Path(__file__).resolve().parents[2] / "src"
if str(PROJECT_SRC) not in sys.path:
    sys.path.insert(0, str(PROJECT_SRC))

from spatialmapkit.data import read_matrix
from spatialmapkit.errors import ResourceLimit
from spatialmapkit.resources import Budget, preflight
from spatialmapkit.score_io import write_score_graph


SOURCE_COMMIT = "5e9eae39cace605d0563563c6df1a49c11651abf"
# The upstream implementation promotes a non-None density_prior to lambda_d=1
# when lambda_d is omitted. Record that effective value explicitly.
REFINEMENT_PARAMETERS = {
    "mode": "cells", "num_epochs": 1000, "random_state": 50, "lambda_d": 1.0,
    "learning_rate": 0.72, "lambda_g1": 0.99, "lambda_g2": 0.0,
    "lambda_neighborhood_g1": 0.96, "lambda_ct_islands": 0.17,
    "lambda_getis_ord": 0.71, "lambda_r": 2.95e-10,
    "lambda_l2": 1.0e-19, "density_prior": "rna_count_based",
    "device": "cpu",
}


def inspect(spatial_path, reference_path, celltype_col, output, budget,
            reference_annotations=None, allow_worker_artifacts=False):
    spatial_path, reference_path = Path(spatial_path).resolve(), Path(reference_path).resolve()
    annotation_path = Path(reference_annotations).resolve() if reference_annotations else None
    output = Path(output).resolve()
    if (not spatial_path.is_file() or not reference_path.is_file() or output.exists()
            or not output.parent.is_dir()
            or (not allow_worker_artifacts and (
                output.with_name(output.name + ".worker.log").exists()
                or output.with_name(output.name + ".supervisor.json").exists()))):
        raise ValueError("inputs must exist and the new graph path must be under an existing directory")
    spatial_meta = ad.read_h5ad(spatial_path, backed="r")
    reference_meta = ad.read_h5ad(reference_path, backed="r")
    annotation_meta = ad.read_h5ad(annotation_path, backed="r") if annotation_path else None
    try:
        if (not spatial_meta.obs_names.is_unique or not reference_meta.obs_names.is_unique
                or not spatial_meta.var_names.is_unique or not reference_meta.var_names.is_unique):
            raise ValueError("the frozen cell and feature axes must be unique")
        if "spatial" not in spatial_meta.obsm:
            raise ValueError("spatial input requires obsm['spatial'] for native neighborhood losses")
        coords = np.asarray(spatial_meta.obsm["spatial"], dtype=np.float64)
        if coords.shape != (spatial_meta.n_obs, 2) or not np.isfinite(coords).all():
            raise ValueError("spatial coordinates must be finite n_obs by 2")
        if annotation_meta is not None:
            if not annotation_meta.obs_names.is_unique or celltype_col not in annotation_meta.obs:
                raise ValueError("reference annotation source requires unique IDs and the declared label column")
            if (len(annotation_meta.obs_names) != reference_meta.n_obs
                    or set(annotation_meta.obs_names) != set(reference_meta.obs_names)):
                raise ValueError("reference annotation source must cover the complete reference ID axis")
            labels = annotation_meta.obs[celltype_col].reindex(reference_meta.obs_names)
            annotation_source = str(annotation_path)
        else:
            if celltype_col not in reference_meta.obs:
                raise ValueError("reference input lacks the required annotation; provide --reference-annotations")
            labels = reference_meta.obs[celltype_col]
            annotation_source = str(reference_path)
        if labels.isna().any() or (labels.astype(str).str.strip() == "").any():
            raise ValueError("reference cell-type annotation must be complete")
        ref_features = set(reference_meta.var_names.astype(str))
        features = [str(g) for g in spatial_meta.var_names if str(g) in ref_features]
        if len(features) < 2:
            raise ValueError("fewer than two exact shared feature IDs")
        holdout = spatial_meta.uns.get("spatialmapkit_feature_holdout")
        frozen_features = None
        if holdout is not None:
            frozen_features = list(holdout.get("training_feature_ids", ()))
            if features != frozen_features:
                raise ValueError("shared method features must exactly match the frozen feature-split axis")
        n_spatial, n_reference, n_features = spatial_meta.n_obs, reference_meta.n_obs, len(features)
        # Covers dense expression conversion, optimizer state, the dense native
        # score matrix, full-support edge arrays and compression workspace.
        pairs = int(n_spatial) * int(n_reference)
        estimate = (48 * pairs + 24 * (int(n_spatial) + int(n_reference)) * n_features
                    + 2 * 1024**3)
        output_upper_bound = 24 * pairs
        if output_upper_bound > budget.max_output_gib * 1024**3:
            raise ResourceLimit("complete-support score graph exceeds the declared output budget")
        resources = preflight(estimate, budget, output.parent)
        if resources["free_disk_bytes"] < output_upper_bound + budget.disk_gib * 1024**3:
            raise ResourceLimit("free disk must cover the complete-support graph plus the declared reserve")
        if estimate > resources["available_memory_bytes"] * 0.5:
            raise ResourceLimit("estimate must leave at least half of current available memory free")
        return {"spatial_ids": spatial_meta.obs_names.astype(str).tolist(),
                "reference_ids": reference_meta.obs_names.astype(str).tolist(),
                "spatial_input": str(spatial_path), "reference_input": str(reference_path),
                "reference_annotation_input": str(annotation_path) if annotation_path else None,
                "features": features, "n_spatial": int(n_spatial),
                "n_reference": int(n_reference), "celltype_col": celltype_col,
                "annotation_source": annotation_source,
                "frozen_features": frozen_features,
                "estimated_working_bytes": estimate, "estimate_not_measured": True,
                "estimated_output_upper_bound_bytes": int(output_upper_bound),
                "truth_input_used": False, **resources}
    finally:
        spatial_meta.file.close()
        reference_meta.file.close()
        if annotation_meta is not None:
            annotation_meta.file.close()


def _load_refined_tangram(source_root, source_commit):
    root_path = Path(source_root).resolve()
    root = str(root_path)
    result = subprocess.run(["git", "-C", root, "rev-parse", "--show-toplevel"],
        capture_output=True, text=True)
    if result.returncode == 0 and Path(result.stdout.strip()).resolve() == root_path:
        commit = subprocess.run(["git", "-C", root, "rev-parse", "HEAD"],
            check=True, capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", root, "status", "--porcelain"],
            check=True, capture_output=True, text=True).stdout.strip()
        if commit != SOURCE_COMMIT or dirty:
            raise RuntimeError("TangramRefinement source is not the clean pinned upstream commit")
        source_evidence = "clean_git_commit_verified"
    else:
        if source_commit != SOURCE_COMMIT:
            raise RuntimeError("non-Git source archives require an explicit declaration of the pinned commit")
        source_evidence = "pinned_commit_declared_for_archive_not_git_verified"
    if root not in sys.path:
        sys.path.insert(0, root)
    for name in list(sys.modules):
        if name == "refined_tangram" or name.startswith("refined_tangram."):
            del sys.modules[name]
    import refined_tangram as tg
    return tg, source_evidence


def produce(spatial_path, reference_path, output, inspection, source_root, source_commit,
            reference_annotations=None):
    import torch

    if version("refined-tangram") != "0.1.0":
        raise RuntimeError("expected the pinned refined_tangram==0.1.0 source package")
    spatial = read_matrix(str(spatial_path))
    reference = read_matrix(str(reference_path))
    features = inspection["features"]
    if reference_annotations:
        annotation_data = ad.read_h5ad(reference_annotations, backed="r")
        try:
            labels = annotation_data.obs[inspection["celltype_col"]].reindex(reference.obs_names).astype(str)
        finally:
            annotation_data.file.close()
    else:
        labels = reference.obs[inspection["celltype_col"]].astype(str)
    # Strip all nonessential metadata. Only the reference's declared training
    # annotation and the spatial coordinate axis enter the native model.
    ref = ad.AnnData(reference[:, features].X.copy(),
        obs=pd.DataFrame({"cell_subclass": labels.to_numpy()}, index=reference.obs_names.copy()),
        var=pd.DataFrame(index=features))
    query = ad.AnnData(spatial[:, features].X.copy(),
        obs=pd.DataFrame(index=spatial.obs_names.copy()), var=pd.DataFrame(index=features),
        obsm={"spatial": np.asarray(spatial.obsm["spatial"], dtype=np.float64).copy()})
    if not sparse.issparse(ref.X):
        ref.X = sparse.csr_matrix(np.asarray(ref.X))
    if not sparse.issparse(query.X):
        query.X = sparse.csr_matrix(np.asarray(query.X))
    tg, source_evidence = _load_refined_tangram(source_root, source_commit)
    tg.pp_adatas(ref, query, genes=None, gene_to_lowercase=False)
    training_genes = list(ref.uns["training_genes"])
    if len(training_genes) < 2:
        raise ValueError("native preprocessing retained fewer than two training genes")
    if (inspection["frozen_features"] is not None
            and not set(training_genes).issubset(inspection["frozen_features"])):
        raise ValueError("native preprocessing selected features outside the frozen mapping axis")
    np.random.seed(50)
    torch.manual_seed(50)
    mapped = tg.map_cells_to_space(ref, query, verbose=True, **REFINEMENT_PARAMETERS)
    if (mapped.obs_names.astype(str).tolist() != inspection["reference_ids"]
            or mapped.var_names.astype(str).tolist() != inspection["spatial_ids"]):
        raise ValueError("native result axes do not exactly match the frozen input axes")
    scores = np.asarray(mapped.X, dtype=np.float64).T
    if scores.shape != (inspection["n_spatial"], inspection["n_reference"]):
        raise ValueError("native score matrix has an unexpected shape")
    if not np.isfinite(scores).all() or (scores < 0).any():
        raise ValueError("native probability matrix contains invalid values")
    rows, columns = np.nonzero(scores > 0)
    write_score_graph(output, row_indices=rows, column_indices=columns,
        scores=scores[rows, columns], spatial_ids=inspection["spatial_ids"],
        reference_ids=inspection["reference_ids"], method_id="TangramRefinement-combi",
        source_version=f"refined_tangram==0.1.0@{SOURCE_COMMIT}",
        score_semantics="probability",
        adaptation=("Native mode=cells combi probabilities transposed to spatial-by-reference; "
            "every positive edge retained. Reference cell-type annotations drive the native "
            "cell-island loss; evaluator truth and capacity are not read. Exact capacity "
            "decoding remains a separate SpatialMapKit operation."),
        environment={"python": platform.python_version(), "torch": str(torch.__version__),
            "anndata": version("anndata"), "refined-tangram": version("refined-tangram"),
            "spatialmapkit": version("spatialmapkit")},
        method_parameters={**REFINEMENT_PARAMETERS, "training_features": training_genes,
            "celltype_column": inspection["celltype_col"],
            "celltype_source": inspection["annotation_source"],
            "spatial_input": inspection["spatial_input"],
            "reference_expression_input": inspection["reference_input"],
            "upstream_source_root": str(Path(source_root).resolve()),
            "source_evidence": source_evidence,
            "feature_matching": "exact shared IDs in spatial input order",
            "score_shape_spatial_by_reference": list(scores.shape)},
        feature_ids=training_genes)


def supervise(args, inspection, budget):
    output = Path(args.output).resolve()
    log_path = output.with_name(output.name + ".worker.log")
    status_path = output.with_name(output.name + ".supervisor.json")
    command = [sys.executable, str(Path(__file__).resolve()), args.spatial,
        args.reference, str(output), "--source-root", args.source_root,
        "--source-commit", args.source_commit,
        *( ["--reference-annotations", args.reference_annotations] if args.reference_annotations else [] ),
        "--celltype-col", args.celltype_col, "--threads", str(budget.threads),
        "--memory-gib", str(budget.memory_gib), "--disk-gib", str(budget.disk_gib),
        "--timeout-seconds", str(budget.timeout_seconds),
        "--max-output-gib", str(budget.max_output_gib), "--worker"]
    env = os.environ.copy()
    task_cache = Path("/data/linzishu/spatialmapkit/cache/tangramrefinement").resolve()
    (task_cache / "tmp").mkdir(parents=True, exist_ok=True)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["XDG_CACHE_HOME"] = str(task_cache / "xdg")
    env["TMPDIR"] = str(task_cache / "tmp")
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[name] = str(budget.threads)
    started = time.monotonic()
    peak_rss, reason, exit_code = 0, "completed", None
    with log_path.open("wb") as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
        root = psutil.Process(process.pid)
        while process.poll() is None:
            rss = 0
            try:
                tree = [root, *root.children(recursive=True)]
                rss = sum(proc.memory_info().rss for proc in tree if proc.is_running())
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
            peak_rss = max(peak_rss, rss)
            output_bytes = sum(p.stat().st_size for p in output.rglob("*") if p.is_file()) if output.exists() else 0
            if rss > budget.memory_gib * 1024**3:
                reason = "process-tree RSS exceeded declared memory budget"
            elif time.monotonic() - started > budget.timeout_seconds:
                reason = "worker exceeded declared wall-time budget"
            elif output_bytes > budget.max_output_gib * 1024**3:
                reason = "worker outputs exceeded declared output budget"
            elif shutil.disk_usage(output.parent).free < budget.disk_gib * 1024**3:
                reason = "free disk fell below declared reserve"
            if reason != "completed":
                for proc in ([root, *root.children(recursive=True)] if root.is_running() else []):
                    try:
                        proc.kill()
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                break
            time.sleep(0.5)
        exit_code = process.wait()
    preflight_summary = {key: value for key, value in inspection.items()
        if key not in {"spatial_ids", "reference_ids", "features", "frozen_features"}}
    preflight_summary.update(spatial_cells=inspection["n_spatial"],
        reference_cells=inspection["n_reference"], feature_count=len(inspection["features"]))
    record = {"worker_exit_code": exit_code, "sampled_peak_tree_rss_bytes": peak_rss,
        "sample_interval_seconds": 0.5, "wall_seconds": time.monotonic() - started,
        "termination_reason": reason, "worker_log": str(log_path),
        "output_bytes": (sum(p.stat().st_size for p in output.rglob("*") if p.is_file())
            if output.exists() else 0), "budget": budget.__dict__,
        "producer_source": {"script": str(Path(__file__).resolve()),
            "upstream_source_root": str(Path(args.source_root).resolve()),
            "upstream_commit": args.source_commit}, "preflight": preflight_summary}
    status_path.write_text(json.dumps(record, indent=2), encoding="utf-8")
    if reason != "completed" or exit_code != 0:
        raise RuntimeError(f"TangramRefinement worker did not complete: {reason}; see {log_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spatial")
    parser.add_argument("reference")
    parser.add_argument("output")
    parser.add_argument("--source-root", required=True)
    parser.add_argument("--source-commit", required=True,
        help="upstream commit represented by source-root; ZIP archives are caller-declared")
    parser.add_argument("--celltype-col", required=True)
    parser.add_argument("--reference-annotations", default=None,
        help="optional H5AD providing reference labels, aligned by exact reference cell IDs")
    parser.add_argument("--memory-gib", type=float, default=32)
    parser.add_argument("--disk-gib", type=float, default=4)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--timeout-seconds", type=int, default=86400)
    parser.add_argument("--max-output-gib", type=float, default=20)
    parser.add_argument("--preflight-only", action="store_true",
        help="print the truth-free resource and axis preflight without starting the worker")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.source_commit != SOURCE_COMMIT:
        parser.error(f"this adapter is pinned to upstream commit {SOURCE_COMMIT}")
    budget = Budget(args.memory_gib, args.disk_gib, args.threads,
                    args.timeout_seconds, args.max_output_gib)
    inspection = inspect(args.spatial, args.reference, args.celltype_col,
                         args.output, budget, args.reference_annotations,
                         allow_worker_artifacts=args.worker)
    if args.preflight_only:
        summary = {key: value for key, value in inspection.items()
                   if key not in {"spatial_ids", "reference_ids", "features", "frozen_features"}}
        summary.update(spatial_cells=inspection["n_spatial"],
            reference_cells=inspection["n_reference"], feature_count=len(inspection["features"]))
        print(json.dumps(summary, ensure_ascii=False, indent=2))
        return
    if args.worker:
        import torch
        torch.set_num_threads(budget.threads)
        from threadpoolctl import threadpool_limits
        with threadpool_limits(limits=budget.threads):
            produce(args.spatial, args.reference, args.output, inspection,
                    args.source_root, args.source_commit, args.reference_annotations)
    else:
        supervise(args, inspection, budget)


if __name__ == "__main__":
    main()
