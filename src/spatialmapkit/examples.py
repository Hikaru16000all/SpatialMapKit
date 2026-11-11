"""Tiny reproducible product example, not a biological benchmark dataset."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .errors import ContractError
from .workflow import write_json


def create_example(directory):
    root = Path(directory).resolve()
    if root.exists():
        raise ContractError("example destination already exists")
    root.mkdir(parents=True)
    rng = np.random.default_rng(71)
    counts = rng.poisson(5, size=(12, 20)).astype(np.float32)
    refs = [f"ref:{i}" for i in range(12)]
    positions = [4, 1, 9, 2, 6, 0]
    reference = ad.AnnData(counts, obs=pd.DataFrame(index=refs),
                          var=pd.DataFrame(index=[f"gene:{i}" for i in range(20)]))
    spatial = reference[positions].copy()
    spatial.obs_names = [f"cell:{i}" for i in range(6)]
    spatial.obsm["spatial"] = np.array([[i % 3, i // 3] for i in range(6)], dtype=float)
    reference.write_h5ad(root / "reference_rna.h5ad")
    spatial.write_h5ad(root / "spatial.h5ad")
    for modality, n_features in (("atac", 15), ("protein", 5)):
        values = rng.poisson(3, size=(12, n_features)).astype(np.float32)
        order = rng.permutation(12)
        data = ad.AnnData(values[order], obs=pd.DataFrame(index=[refs[i] for i in order]),
                          var=pd.DataFrame(index=[f"{modality}:{i}" for i in range(n_features)]))
        data.write_h5ad(root / f"reference_{modality}.h5ad")
    config = {"schema_version": 1, "task": "cell_unique", "method": "pearson",
        "spatial": "spatial.h5ad", "reference": "reference_rna.h5ad", "output": "run_pearson",
        "paired_modalities": {"atac": "reference_atac.h5ad", "protein": "reference_protein.h5ad"},
        "budget": {"memory_gib": 4, "disk_gib": 0.01, "threads": 1, "timeout_seconds": 120}}
    write_json(root / "mapping.json", config)
    config.update(method="tangram", method_parameters={"num_epochs": 20, "seed": 0}, output="run_tangram")
    write_json(root / "mapping_tangram.json", config)
    write_json(root / "identity_truth.json", {f"cell:{i}": refs[j] for i, j in enumerate(positions)})
    write_json(root / "dataset.json", {"dataset_id": "synthetic_paired_demo_v1", "seed": 71,
        "biological_data": False, "purpose": "installation and identity-safe workflow demonstration",
        "not_evidence_of_biological_accuracy": True})
    return {"example": str(root), "config": str(root / "mapping.json"), "status": "created"}
