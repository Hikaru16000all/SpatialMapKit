"""Pinned native Tangram training; independent unique decoding is disclosed."""
from importlib.metadata import version

import anndata as ad
import numpy as np
import pandas as pd

from .errors import ContractError


def checked_parameters(parameters):
    params = {"num_epochs": 1000, "seed": 0, "learning_rate": 0.1,
              "flat_tie_policy": "reject", "accelerator": "cpu",
              "density_prior": "rna_count_based", "lambda_d": 1.0}
    if set(parameters) - set(params):
        raise ContractError("Tangram adapter received an unsupported method parameter")
    params.update(parameters)
    if (not isinstance(params["num_epochs"], int) or isinstance(params["num_epochs"], bool)
            or not 1 <= params["num_epochs"] <= 100000):
        raise ContractError("num_epochs must be an integer in [1, 100000]")
    if not isinstance(params["seed"], int) or isinstance(params["seed"], bool) or not 0 <= params["seed"] < 2**32:
        raise ContractError("seed must be a nonnegative 32-bit integer")
    rate = params["learning_rate"]
    if not isinstance(rate, (int, float)) or isinstance(rate, bool) or not np.isfinite(rate) or rate <= 0:
        raise ContractError("learning_rate must be finite and positive")
    if not isinstance(params["flat_tie_policy"], str) or params["flat_tie_policy"] not in {"reject", "retain"}:
        raise ContractError("flat_tie_policy must be reject or retain")
    if not isinstance(params["accelerator"], str) or params["accelerator"] not in {"auto", "cpu", "gpu"}:
        raise ContractError("accelerator must be auto, cpu or gpu")
    density_prior = params["density_prior"]
    if density_prior is not None and (
            not isinstance(density_prior, str) or density_prior not in {"rna_count_based", "uniform"}):
        raise ContractError("density_prior must be rna_count_based, uniform or null")
    density_weight = params["lambda_d"]
    if (not isinstance(density_weight, (int, float)) or isinstance(density_weight, bool)
            or not np.isfinite(density_weight) or density_weight < 0):
        raise ContractError("lambda_d must be finite and nonnegative")
    if density_prior is None and density_weight != 0:
        raise ContractError("lambda_d must be 0 when density_prior is null")
    if density_prior is not None and density_weight <= 0:
        raise ContractError("Tangram 1.0.4 resets lambda_d=0 to 1 when a density prior is supplied")
    return params


def _native_probability_support(values, spatial_ids):
    """Preserve positive native probabilities and disclose fully tied rows."""
    support = values > 0
    flat = np.ptp(values, axis=1) == 0
    return support, [str(spatial_ids[index]) for index in np.flatnonzero(flat & support.any(axis=1))]


def _decoder_probability_support(values, native_support, policy):
    support = native_support.copy()
    if policy == "reject":
        support[np.ptp(values, axis=1) == 0, :] = False
    return support


def _native_training_history(native):
    history = native.uns.get("training_history")
    if not isinstance(history, dict) or "total_loss" not in history:
        raise ContractError("pinned Tangram did not return its native training history")
    series = {}
    lengths = set()
    for metric, values in history.items():
        if not isinstance(values, (list, tuple, np.ndarray)):
            raise ContractError("Tangram training history contains a non-series metric")
        parsed = []
        for value in values:
            text = str(value).strip()
            if text.startswith("tensor("):
                text = text[len("tensor("):].split(",", 1)[0].rstrip(") ")
            try:
                number = float(text)
            except ValueError as exc:
                raise ContractError("Tangram training history contains a non-numeric loss") from exc
            if not np.isfinite(number):
                raise ContractError("Tangram training history contains a non-finite loss")
            parsed.append(number)
        lengths.add(len(parsed))
        series[str(metric)] = parsed
    if len(lengths) != 1 or not lengths or next(iter(lengths)) == 0:
        raise ContractError("Tangram training history metrics have inconsistent epoch counts")
    return {"epochs_completed": next(iter(lengths)), "series": series}


def native_scores(spatial, reference, genes, parameters):
    if version("tangram-sc") != "1.0.4":
        raise ContractError("Tangram requires pinned tangram-sc==1.0.4; use its isolated environment")
    import tangram as tg
    import torch

    params = checked_parameters(parameters)
    has_cuda = torch.cuda.is_available()
    if params["accelerator"] == "gpu" and not has_cuda:
        raise ContractError("accelerator=gpu requires a CUDA-enabled PyTorch runtime and visible GPU")
    use_gpu = params["accelerator"] == "gpu" or (params["accelerator"] == "auto" and has_cuda)
    device = "cuda" if use_gpu else "cpu"
    # Construct fresh inputs with no target labels, reference annotations or hidden metadata.
    ref = ad.AnnData(reference[:, genes].X.copy(), obs=pd.DataFrame(index=reference.obs_names.copy()),
                     var=pd.DataFrame(index=genes))
    target = ad.AnnData(spatial[:, genes].X.copy(), obs=pd.DataFrame(index=spatial.obs_names.copy()),
                        var=pd.DataFrame(index=genes))
    tg.pp_adatas(ref, target, genes=genes, gene_to_lowercase=False)
    if len(ref.uns["training_genes"]) < 2:
        raise ContractError("Tangram retains fewer than two nonzero shared training features")
    # Tangram 1.0.4 constructs these lists from sets, so their order varies
    # across processes. Restore the frozen input-axis order before native scoring.
    training = set(ref.uns["training_genes"])
    training_genes = [gene for gene in genes if gene in training]
    overlap = set(ref.uns["overlap_genes"])
    overlap_genes = [gene for gene in genes if gene in overlap]
    ref.uns["training_genes"] = training_genes
    target.uns["training_genes"] = training_genes
    ref.uns["overlap_genes"] = overlap_genes
    target.uns["overlap_genes"] = overlap_genes
    # Tangram 1.0.4 checks `if random_state`; its valid seed 0 therefore skips
    # both its NumPy initialization seed and its Torch training seed.
    np.random.seed(params["seed"])
    torch.manual_seed(params["seed"])
    if use_gpu:
        torch.cuda.reset_peak_memory_stats()
    native = tg.map_cells_to_space(ref, target, mode="cells", device=device,
        num_epochs=params["num_epochs"], random_state=params["seed"],
        learning_rate=params["learning_rate"], density_prior=params["density_prior"],
        lambda_d=params["lambda_d"], verbose=False)
    training_history = _native_training_history(native)
    gpu_name = None
    gpu_peak_bytes = 0
    if use_gpu:
        torch.cuda.synchronize()
        gpu_name = torch.cuda.get_device_name(0)
        gpu_peak_bytes = int(torch.cuda.max_memory_allocated())
    if native.obs_names.tolist() != reference.obs_names.tolist() or native.var_names.tolist() != spatial.obs_names.tolist():
        raise ContractError("native Tangram score IDs differ from frozen input axes")
    values = np.asarray(native.X).T.copy()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ContractError("native Tangram output is nonfinite or negative; no rectification applied")
    native_support, flat_ids = _native_probability_support(values, spatial.obs_names)
    support = _decoder_probability_support(values, native_support, params["flat_tie_policy"])
    return values, support, {"method": "tangram", "method_status": "experimental_adapter",
        "native_version": "1.0.4", "torch_version": str(torch.__version__),
        "accelerator_requested": params["accelerator"], "accelerator_used": device,
        "gpu_name": gpu_name, "gpu_peak_memory_bytes": gpu_peak_bytes,
        "score_semantics": "native_reference_to_spatial_probability_transposed",
        "native_orientation": "reference_by_spatial", "native_objective_preserved": True,
        "training_history": training_history,
        "parameters": params, "training_features": list(ref.uns["training_genes"]),
        "native_density_prior": params["density_prior"], "lambda_d": params["lambda_d"],
        "preprocessing": "native zero-gene filtering; case preserved; no added normalization",
        "unsupported_policy": ("native zero probabilities and flat rows excluded by legacy decoder policy"
                               if params["flat_tie_policy"] == "reject" else
                               "native zero probabilities excluded; positive tied rows retained"),
        "flat_positive_score_spatial_ids": flat_ids,
        "flat_score_interpretation": ("no native reference preference; legacy decoder rejects tied rows"
                                      if params["flat_tie_policy"] == "reject" else
                                      "no native reference preference; unique decoder selects among tied edges"),
        "adaptation": "经改编: transpose native output and apply independent global unique decoder",
        "license": "BSD-3-Clause"}
