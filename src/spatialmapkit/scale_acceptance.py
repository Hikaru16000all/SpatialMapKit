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
