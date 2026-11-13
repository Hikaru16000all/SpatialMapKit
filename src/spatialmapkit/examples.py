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
    native_config = dict(config, method="native_score_graph", score_graph="score_graph",
        output="run_native_score_graph")
    write_json(root / "mapping_native_score_graph.json", native_config)
    config.update(method="tangram", method_parameters={"num_epochs": 20, "seed": 0}, output="run_tangram")
    write_json(root / "mapping_tangram.json", config)
    tied_config = dict(config, schema_version=2, output="run_tangram_v2",
                       method_parameters={"num_epochs": 20, "seed": 0, "flat_tie_policy": "retain"})
    write_json(root / "mapping_tangram_v2.json", tied_config)
    write_json(root / "identity_truth.json", {f"cell:{i}": refs[j] for i, j in enumerate(positions)})
    write_json(root / "dataset.json", {"dataset_id": "synthetic_paired_demo_v1", "seed": 71,
        "biological_data": False, "purpose": "installation and identity-safe workflow demonstration",
        "not_evidence_of_biological_accuracy": True})
    return {"example": str(root), "config": str(root / "mapping.json"), "status": "created"}


def create_spot_example(directory):
    """Create a tiny synthetic spot-capacity fixture, not a biological example."""
    from scipy import sparse

    root = Path(directory).resolve()
    if root.exists():
        raise ContractError("example destination already exists")
    root.mkdir(parents=True)
    rng = np.random.default_rng(72)
    reference_counts = rng.poisson(5, size=(8, 12)).astype(np.float32)
    reference_ids = [f"ref:{i}" for i in range(8)]
    gene_ids = [f"gene:{i}" for i in range(12)]
    reference = ad.AnnData(sparse.csr_matrix(reference_counts),
        obs=pd.DataFrame(index=reference_ids), var=pd.DataFrame(index=gene_ids))
    spatial_counts = np.vstack((reference_counts[[1, 4]].sum(axis=0),
                                np.zeros(12), reference_counts[[6]].sum(axis=0)))
    spatial = ad.AnnData(sparse.csr_matrix(spatial_counts),
        obs=pd.DataFrame(index=["spot:0", "spot:1", "spot:2"]),
        var=pd.DataFrame(index=gene_ids))
    spatial.obsm["spatial"] = np.array([[0, 0], [1, 0], [2, 0]], dtype=float)
    atac_order = rng.permutation(len(reference_ids))
    atac = ad.AnnData(sparse.csr_matrix(
        rng.poisson(3, size=(8, 7)).astype(np.float32)[atac_order]),
        obs=pd.DataFrame(index=[reference_ids[i] for i in atac_order]),
        var=pd.DataFrame(index=[f"peak:{i}" for i in range(7)]))
    reference.write_h5ad(root / "reference_rna.h5ad")
    spatial.write_h5ad(root / "spatial.h5ad")
    atac.write_h5ad(root / "reference_atac.h5ad")
    config = {"schema_version": 1, "task": "spot_capacity", "method": "cosine",
        "spatial": "spatial.h5ad", "reference": "reference_rna.h5ad",
        "paired_modalities": {"atac": "reference_atac.h5ad"},
        "capacities": [2, 0, 1], "capacity_source": "user", "output": "run_cosine",
        "budget": {"memory_gib": 2, "disk_gib": 0.01, "threads": 1, "timeout_seconds": 120}}
    write_json(root / "mapping.json", config)
    write_json(root / "dataset.json", {"dataset_id": "synthetic_spot_capacity_demo_v1",
        "seed": 72, "biological_data": False,
        "purpose": "spot-capacity contract and paired-measurement transfer demonstration",
        "capacity_source": "constructed fixture values; not an observed biological estimate",
        "not_evidence_of_biological_accuracy": True})
    return {"example": str(root), "config": str(root / "mapping.json"), "status": "created"}


def create_reconstruction_example(directory):
    """Constructed 2 µm grid and known mask for executable native aggregation QA."""
    from scipy import sparse
    root = Path(directory).resolve()
    if root.exists():
        raise ContractError("reconstruction example destination already exists")
    root.mkdir(parents=True)
    rows, columns = np.indices((4, 6))
    labels = (rows // 2) * 3 + columns // 2 + 1
    labels[0, 0] = 0
    labels[3, 5] = 0
    rng = np.random.default_rng(71)
    bins = ad.AnnData(sparse.csr_matrix(rng.poisson(3, size=(24, 12)).astype(np.int32)),
        obs=pd.DataFrame({"array_row": rows.ravel(), "array_col": columns.ravel(), "known_label": labels.ravel()},
                         index=[f"bin:{i}" for i in range(24)]),
        var=pd.DataFrame(index=[f"gene:{i}" for i in range(12)]))
    bins.obsm["spatial"] = np.column_stack((columns.ravel(), rows.ravel())).astype(float) * 4
    bins.write_h5ad(root / "bins.h5ad")
    mask = sparse.lil_matrix((16, 24), dtype=np.int32)
    for i in range(4):
        for j in range(6):
            mask[i * 4, j * 4] = labels[i, j]
    sparse.save_npz(root / "labels.npz", mask.tocsr())
    config = {"schema_version": 1, "source_platform": "visium_hd", "source": "bins.h5ad", "output": "reconstructed",
        "dataset_id": "synthetic_bin_grid_v1", "bin_size_um": 2, "pixel_size_um": 0.5,
        "labels_npz": "labels.npz", "labels_source": "constructed sparse-mask example, not biological segmentation",
        "destripe": False, "expand_distance_bins": 0,
        "budget": {"memory_gib": 4, "disk_gib": 0.01, "threads": 1, "timeout_seconds": 120}}
    write_json(root / "reconstruct.json", config)
    write_json(root / "dataset.json", {"dataset_id": "synthetic_bin_grid_v1", "biological_data": False,
        "purpose": "native mask insertion, coordinate orientation, aggregation and background accounting"})
    return {"status": "created", "config": str(root / "reconstruct.json"), "example": str(root)}
