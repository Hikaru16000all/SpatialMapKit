"""Experimental RNA-count latent bridge, not a native scVI mapping algorithm."""
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial.distance import cdist

from .errors import ContractError


def checked_parameters(parameters):
    params = {"max_epochs": 200, "seed": 0, "batch_size": 128,
              "n_latent": 10, "accelerator": "cpu", "n_hidden": 128,
              "n_layers": 1, "gene_likelihood": "zinb"}
    if set(parameters) - set(params):
        raise ContractError("scvi_latent received an unsupported method parameter")
    params.update(parameters)
    for key, lower, upper in (("max_epochs", 1, 100000), ("seed", 0, 2**32 - 1),
                               ("batch_size", 4, 65536), ("n_latent", 2, 256),
                               ("n_hidden", 8, 4096), ("n_layers", 1, 8)):
        value = params[key]
        if not isinstance(value, int) or isinstance(value, bool) or not lower <= value <= upper:
            raise ContractError(f"{key} must be an integer in [{lower}, {upper}]")
    if not isinstance(params["accelerator"], str) or params["accelerator"] not in {"auto", "cpu", "gpu"}:
        raise ContractError("accelerator must be auto, cpu or gpu")
    gene_likelihood = params["gene_likelihood"]
    if not isinstance(gene_likelihood, str) or gene_likelihood not in {"zinb", "nb", "poisson"}:
        raise ContractError("gene_likelihood must be zinb, nb or poisson for count input")
    return params


def _training_history(model):
    history = getattr(model, "history", None)
    if not isinstance(history, dict):
        raise ContractError("scvi-tools did not expose its training history")
    series = {}
    for metric, frame in history.items():
        values = np.asarray(frame, dtype=np.float64)
        if values.ndim == 2:
            if values.shape[1] != 1:
                continue
            values = values[:, 0]
        if values.ndim != 1 or values.size == 0:
            continue
        series[str(metric)] = [float(value) if np.isfinite(value) else None for value in values]
    if not series:
        raise ContractError("scvi-tools returned no scalar training metrics")
    epochs = max(len(values) for values in series.values())
    return {"epochs_completed": epochs, "series": series}


def count_matrix(data, genes):
    matrix = sparse.csr_matrix(data[:, genes].X, copy=True)
    values = matrix.data
    if (not np.isfinite(values).all() or (values < 0).any()
            or not np.equal(values, np.floor(values)).all()):
        raise ContractError("scvi_latent requires original nonnegative integer RNA counts; no rounding")
    if data.n_obs < 2 or np.any(np.asarray(matrix.sum(axis=1)).ravel() <= 0):
        raise ContractError("scvi_latent requires at least two positive-count cells per domain")
    return matrix


def native_scores(spatial, reference, genes, parameters, *, artifact_dir):
    params = checked_parameters(parameters)
    ref_counts, target_counts = count_matrix(reference, genes), count_matrix(spatial, genes)
    if version("scvi-tools") != "1.2.1":
        raise ContractError("scvi_latent requires pinned scvi-tools==1.2.1")
    import scvi
    import torch

    has_cuda = torch.cuda.is_available()
    if params["accelerator"] == "gpu" and not has_cuda:
        raise ContractError("accelerator=gpu requires a CUDA-enabled PyTorch runtime and visible GPU")
    use_gpu = params["accelerator"] == "gpu" or (params["accelerator"] == "auto" and has_cuda)
    accelerator = "gpu" if use_gpu else "cpu"
    root = Path(artifact_dir)
    root.mkdir()
    scvi.settings.seed = params["seed"]
    # Synthetic internal IDs avoid cross-domain collisions; no input annotations are copied.
    nr, ns = reference.n_obs, spatial.n_obs
    combined = ad.AnnData(sparse.vstack([ref_counts, target_counts], format="csr"),
        obs=pd.DataFrame({"domain": ["reference"] * nr + ["spatial"] * ns},
                         index=[f"internal:{i}" for i in range(nr + ns)]),
        var=pd.DataFrame(index=genes))
    scvi.model.SCVI.setup_anndata(combined, batch_key="domain")
    model = scvi.model.SCVI(combined, n_latent=params["n_latent"], n_hidden=params["n_hidden"],
                           n_layers=params["n_layers"], gene_likelihood=params["gene_likelihood"])
    if use_gpu:
        torch.cuda.reset_peak_memory_stats()
    model.train(max_epochs=params["max_epochs"], accelerator=accelerator, devices=1,
        train_size=1.0, validation_size=0.0, batch_size=params["batch_size"],
        early_stopping=False, enable_checkpointing=False, logger=False,
        enable_progress_bar=False, default_root_dir=str(root))
    training_history = _training_history(model)
    gpu_name = None
    gpu_peak_bytes = 0
    if use_gpu:
        torch.cuda.synchronize()
        gpu_name = torch.cuda.get_device_name(0)
        gpu_peak_bytes = int(torch.cuda.max_memory_allocated())
    latent = np.asarray(model.get_latent_representation(give_mean=True,
                                                       batch_size=params["batch_size"]))
    if latent.shape != (nr + ns, params["n_latent"]) or not np.isfinite(latent).all():
        raise ContractError("native scVI latent output invalid; no rectification applied")
    # Preserve the actual trained model and axes; no normalized/imputed counts are transferred.
    model.save(str(root / "model"), overwrite=False, save_anndata=False)
    np.savez_compressed(root / "latent.npz", reference=latent[:nr], spatial=latent[nr:],
        reference_ids=np.asarray(reference.obs_names, dtype=str),
        spatial_ids=np.asarray(spatial.obs_names, dtype=str), features=np.asarray(genes, dtype=str))
    scores = -cdist(latent[nr:], latent[:nr], metric="sqeuclidean")
    if not np.isfinite(scores).all():
        raise ContractError("latent distances nonfinite; no rectification applied")
    support = np.broadcast_to((np.ptp(scores, axis=1) > 0)[:, None], scores.shape).copy()
    return scores, support, {"method": "scvi_latent", "method_status": "experimental_adapter",
        "native_version": "1.2.1", "torch_version": str(torch.__version__), "parameters": params,
        "accelerator_used": accelerator, "gpu_name": gpu_name,
        "gpu_peak_memory_bytes": gpu_peak_bytes,
        "score_semantics": "project_negative_squared_euclidean_of_native_posterior_mean",
        "training_history": training_history,
        "training_features": list(genes), "training_domains": ["reference", "spatial"],
        "preprocessing": "shared nonnegative integer RNA values; domain batch covariate; no HVG selection or downsampling",
        "count_provenance": "source must independently establish count semantics; integer values alone do not prove raw counts",
        "native_mapping_scores": False, "native_objective_preserved": True,
        "unsupported_policy": "flat target rows excluded; no candidate pruning",
        "adaptation": "经改编: joint scVI RNA-count representation, project distance scores, exact unique decoder",
        "scope": "RNA-anchored matching; paired measured ATAC/protein transfer only; not ATAC/protein-input integration",
        "license": "BSD-3-Clause", "model_artifacts": "scvi_artifacts/model; scvi_artifacts/latent.npz"}
