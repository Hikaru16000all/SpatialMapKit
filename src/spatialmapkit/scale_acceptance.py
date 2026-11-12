"""Reproducible decoder/IO scale acceptance, explicitly not biological accuracy."""
from pathlib import Path
import time

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .errors import ContractError
from .score_io import write_score_graph
from .workflow import write_json, load_config


def prepare_native_method_scale_case(directory, output_directory, *, n_spatial=10000,
                                     n_reference=100000, features=50, seed=20261112,
                                     methods=("pearson", "cosine"), memory_gib=64,
                                     disk_gib=20, threads=1, timeout_seconds=3600,
                                     max_output_gib=12):
    """Prepare a synthetic planted-identity benchmark for native comparator scale.

    The method run manifest is truth-free. The planted identity map is referenced
    only from the separate evaluator manifest and is not supplied to mapping workers.
    """
    from .resources import Budget

    if (not isinstance(n_spatial, int) or isinstance(n_spatial, bool)
            or not isinstance(n_reference, int) or isinstance(n_reference, bool)
            or not isinstance(features, int) or isinstance(features, bool)
            or not 1 <= n_spatial <= n_reference or features < 2):
        raise ContractError("invalid native comparator scale dimensions")
    if not isinstance(seed, int) or isinstance(seed, bool):
        raise ContractError("scale seed must be an integer")
    selected_methods = tuple(methods)
    if (not selected_methods or len(set(selected_methods)) != len(selected_methods)
            or any(method not in {"pearson", "cosine"} for method in selected_methods)):
        raise ContractError("native scale methods must be unique Pearson/Cosine comparators")
    case_budget = Budget(memory_gib=memory_gib, disk_gib=disk_gib, threads=threads,
                         timeout_seconds=timeout_seconds, max_output_gib=max_output_gib)
    prepared = Path(directory).resolve()
    outputs = Path(output_directory).resolve()
    if prepared.exists() or outputs.exists() or not prepared.parent.is_dir() or not outputs.parent.is_dir():
        raise ContractError("native scale input and output paths must be new under existing parents")
    if prepared == outputs or prepared in outputs.parents or outputs in prepared.parents:
        raise ContractError("native scale input and output directories must be separate")

    prepared.mkdir()
    outputs.mkdir()
    rng = np.random.default_rng(seed)
    values = rng.poisson(2, size=(n_reference, features)).astype(np.float32)
    refs = [f"reference:{index}" for index in range(n_reference)]
    spatial_ids = [f"spatial:{index}" for index in range(n_spatial)]
    var = pd.DataFrame(index=[f"feature:{index}" for index in range(features)])
    reference = ad.AnnData(sparse.csr_matrix(values), obs=pd.DataFrame(index=refs), var=var)
    reference.write_h5ad(prepared / "reference.h5ad")
    planted = rng.permutation(n_reference)[:n_spatial]
    spatial = reference[planted].copy()
    spatial.obs_names = spatial_ids
    spatial.write_h5ad(prepared / "spatial.h5ad")
    del values, reference, spatial

    truth_path = prepared / "synthetic_identity_truth.json"
    write_json(truth_path, {spatial_id: refs[int(reference_index)]
                            for spatial_id, reference_index in zip(spatial_ids, planted)})
    cases = []
    for method in selected_methods:
        config_path = prepared / f"mapping_{method}.json"
        config = {"schema_version": 1, "task": "cell_unique", "method": method,
            "spatial": "spatial.h5ad", "reference": "reference.h5ad",
            "output": str(outputs / "campaign" / method),
            "budget": case_budget.__dict__}
        write_json(config_path, config)
        cases.append({"case_id": method, "dataset_id": "synthetic_native_scale_planted_identity_v1",
                      "config": config_path.name})
    run_total_timeout = timeout_seconds * len(selected_methods) + 600
    run_manifest_path = prepared / "run_manifest.json"
    write_json(run_manifest_path, {"schema_version": 1, "total_timeout_seconds": run_total_timeout,
                                   "cases": cases})
    evaluation_cases = [{"case_id": method, "dataset_id": "synthetic_native_scale_planted_identity_v1",
        "run_directory": str(outputs / "campaign" / method), "identity_truth": str(truth_path)}
        for method in selected_methods]
    evaluator_manifest_path = prepared / "evaluator_manifest.json"
    write_json(evaluator_manifest_path, {"schema_version": 1, "cases": evaluation_cases})
    run_operation_budget = {"memory_gib": memory_gib + 1, "disk_gib": disk_gib, "threads": threads,
        "timeout_seconds": run_total_timeout + 60,
        "max_output_gib": max_output_gib * len(selected_methods) + 1}
    write_json(prepared / "run_operation.json", {"schema_version": 1,
        "manifest": "run_manifest.json", "output": str(outputs / "campaign"),
        "budget": run_operation_budget})
    write_json(prepared / "evaluation_operation.json", {"schema_version": 1,
        "manifest": "evaluator_manifest.json", "output": str(outputs / "evaluation"),
        "budget": {"memory_gib": max(1.0, memory_gib), "disk_gib": min(disk_gib, 1),
                   "threads": threads, "timeout_seconds": 3600, "max_output_gib": 1}})
    return {"status": "prepared", "case": "synthetic_native_comparator_scale_v1",
        "spatial_cells": n_spatial, "reference_cells": n_reference, "features": features,
        "methods": list(selected_methods), "seed": seed, "synthetic_only": True,
        "biological_accuracy_claim": False, "truth_read_by_mapping": False,
        "prepared_directory": str(prepared), "output_directory": str(outputs),
        "run_manifest": str(run_manifest_path), "evaluator_manifest": str(evaluator_manifest_path),
        "run_operation_config": str(prepared / "run_operation.json"),
        "evaluation_operation_config": str(prepared / "evaluation_operation.json"),
        "claim": "seeded Poisson reference profiles with spatial query rows copied from distinct planted reference IDs; separate evaluator-only synthetic identity truth"}


def run_scale_case(directory, *, n_spatial=10000, n_reference=100000, candidates=32, features=50):
    if not 1 <= n_spatial <= n_reference or not 1 <= candidates <= n_reference or features < 2:
        raise ContractError("invalid decoder scale dimensions")
    root = Path(directory).resolve()
    if root.exists():
        raise ContractError("scale case destination already exists")
    root.mkdir(parents=True)
    started = time.monotonic()
    rng = np.random.default_rng(20261111)
    refs = [f"reference:{i}" for i in range(n_reference)]
    spatial_ids = [f"spatial:{i}" for i in range(n_spatial)]
    # Deterministic bounded expression; no biological dataset is downloaded.
    values = rng.poisson(2, size=(n_reference, features)).astype(np.float32)
    reference = ad.AnnData(sparse.csr_matrix(values), obs=pd.DataFrame(index=refs),
        var=pd.DataFrame(index=[f"feature:{i}" for i in range(features)]))
    reference.write_h5ad(root / "reference.h5ad")
    del values
    planted = rng.permutation(n_reference)[:n_spatial]
    spatial = reference[planted].copy()
    spatial.obs_names = spatial_ids
    spatial.write_h5ad(root / "spatial.h5ad")
    rows = np.repeat(np.arange(n_spatial), candidates)
    columns = ((planted[:, None] + np.arange(candidates)[None, :]) % n_reference).ravel()
    scores = rng.uniform(0.1, 0.9, size=len(rows))
    scores[::candidates] = 10.0
    write_score_graph(root / "score_graph", row_indices=rows, column_indices=columns, scores=scores,
        spatial_ids=spatial_ids, reference_ids=refs, method_id="synthetic_decoder_scale_case",
        source_version="v1", score_semantics="similarity",
        adaptation="synthetic planted feasible graph; decoder/IO scale only, no native method performance claim")
    config = {"schema_version": 1, "task": "cell_unique", "method": "native_score_graph",
        "spatial": "spatial.h5ad", "reference": "reference.h5ad", "score_graph": "score_graph",
        "output": "run", "budget": {"memory_gib": 4, "disk_gib": 0.1, "threads": 1, "timeout_seconds": 180}}
    write_json(root / "mapping.json", config)
    from .runner import run_bounded
    result = run_bounded(root / "mapping.json", load_config(root / "mapping.json"))
    import json
    mapping = json.loads((root / "run/mapping.json").read_text(encoding="utf-8"))
    expected = [refs[i] for i in planted]
    actual = [item["reference_id"] for item in mapping["assignments"]]
    if actual != expected:
        raise ContractError("decoder did not recover the known unique optimum on the constructed graph")
    report = {"case": "synthetic_decoder_and_io_scale_v1", "spatial_cells": n_spatial,
        "reference_cells": n_reference, "supported_edges": len(rows), "features": features,
        "elapsed_seconds_including_generation": time.monotonic() - started,
        "known_optimum_recovered": True, "biological_accuracy_claim": False,
        "native_method_scalability_claim": False,
        "resource_usage": json.loads((root / "run/resource_usage.json").read_text(encoding="utf-8")),
        "workflow": result}
    write_json(root / "acceptance.json", report)
    return report
