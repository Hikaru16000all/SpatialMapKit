"""Evaluator-only, ID-aligned measured-modality recovery with bounded dense blocks."""
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse

from .errors import ContractError, ResourceLimit
from .evaluation import feature_metrics
from .matching import checked_ids


def evaluate_modality(predicted_path, observed_path, *, evidence, block_features=64, memory_mib=512):
    if evidence not in {"paired_measured_modality", "heldout_features", "generated_auxiliary"}:
        raise ContractError("declare paired_measured_modality, heldout_features or generated_auxiliary evidence")
    for name, value in (("block_features", block_features), ("memory_mib", memory_mib)):
        if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
            raise ContractError(f"{name} must be a positive integer")
    predicted = ad.read_h5ad(predicted_path, backed="r")
    try:
        observed = ad.read_h5ad(observed_path, backed="r")
        try:
            pred_ids = checked_ids(predicted.obs["spatial_id"].tolist() if "spatial_id" in predicted.obs
                                   else predicted.obs_names.tolist(), "predicted spatial IDs")
            truth_ids = checked_ids(observed.obs_names.tolist(), "observed spatial IDs")
            features = checked_ids(predicted.var_names.tolist(), "predicted features")
            truth_features = checked_ids(observed.var_names.tolist(), "observed features")
            if not pred_ids or not features or set(pred_ids) != set(truth_ids) or set(features) != set(truth_features):
                raise ContractError("modality evaluation requires complete identical cell/feature ID sets; no silent intersection")
            rows = {value: i for i, value in enumerate(truth_ids)}
            columns = {value: i for i, value in enumerate(truth_features)}
            row_order = [rows[value] for value in pred_ids]
            col_order = [columns[value] for value in features]
            # Backed sparse selection can read a complete sparse row span before column selection.
            # Bound that worst case too, rather than accounting only for the final dense block.
            row_span_bytes = len(pred_ids) * len(features) * 32
            block_bytes = len(pred_ids) * min(block_features, len(features)) * 64
            estimated = row_span_bytes + block_bytes + 64 * 1024**2
            if estimated > memory_mib * 1024**2:
                raise ResourceLimit("modality evaluator estimate exceeds declared memory_mib; explicitly revise budget")
            observed_rows = observed.X[row_order, :]
            transfer = predicted.uns.get("spatialmapkit_transfer", {})
            if evidence == "paired_measured_modality" and (not transfer or bool(transfer.get("generated_values", True))
                    or transfer.get("value_semantics") != "selected_original_measurements"):
                raise ContractError("paired measured evaluation requires disclosed original-value transfer provenance")
            pearson, spearman, mse = [], [], []
            for start in range(0, len(features), block_features):
                stop = min(start + block_features, len(features))
                x = predicted[:, start:stop].X
                y = observed_rows[:, col_order[start:stop]]
                x = np.asarray(x.toarray() if sparse.issparse(x) else x, dtype=float)
                y = np.asarray(y.toarray() if sparse.issparse(y) else y, dtype=float)
                if np.any(x < 0) or np.any(y < 0):
                    raise ContractError("measured-modality evaluation requires nonnegative input values")
                metrics = feature_metrics(x, y)
                pearson.extend(metrics["pearson"])
                spearman.extend(metrics["spearman"])
                errors = np.mean((x - y) ** 2, axis=0)
                if not np.isfinite(errors).all():
                    raise ContractError("modality error overflow; no clipping or replacement")
                mse.extend(errors.tolist())
            valid = [value for value in pearson if value is not None]
            return {"metric": "modality_feature_recovery", "evidence": evidence,
                "predicted": str(Path(predicted_path).resolve()), "observed": str(Path(observed_path).resolve()),
                "spatial_ids": list(pred_ids), "feature_ids": list(features), "cells": len(pred_ids),
                "pearson": pearson, "spearman": spearman, "feature_mse": mse,
                "valid": len(valid), "total": len(features), "undefined": len(features) - len(valid),
                "mean_pearson": float(np.mean(valid)) if valid else None, "mse": float(np.mean(mse)),
                "alignment": "complete stable cell and feature IDs; observed order explicitly aligned",
                "prediction_value_semantics": transfer.get("value_semantics", "external_prediction"),
                "prediction_generated_values_declared": bool(transfer["generated_values"]) if "generated_values" in transfer else None,
                "provenance_verified_against_reference": False,
                "memory_mib": memory_mib, "estimated_working_bytes": estimated, "block_features": block_features,
                "claim": "feature recovery on declared evidence; not reference identity accuracy or independent biological replication"}
        finally:
            observed.file.close()
    finally:
        predicted.file.close()
