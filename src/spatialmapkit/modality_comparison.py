"""Compare existing independent modality evaluations on exactly shared axes."""
import json
from pathlib import Path
import numpy as np

from .errors import ContractError
from .workflow import code_identity, write_json


def compare_modality_reports(reports, output):
    if not isinstance(reports, dict) or len(reports) < 2 or any(not isinstance(k, str) or not k.strip() for k in reports):
        raise ContractError("at least two named evaluation reports are required")
    output = Path(output)
    if output.exists() or not output.parent.is_dir():
        raise ContractError("comparison output must be new under an existing parent")
    payload = {name: json.loads(Path(path).read_text(encoding="utf-8")) for name, path in reports.items()}
    first = next(iter(payload.values()))
    for report in payload.values():
        if (report.get("metric") != "modality_feature_recovery" or
                any(report.get(k) != first.get(k) for k in ("observed", "evidence", "scored_spatial_ids", "feature_ids"))):
            raise ContractError("reports must use the same observed truth, evidence and ordered scored axes")
    features = first["feature_ids"]
    spatial_ids = first["scored_spatial_ids"]
    if (not features or len(set(features)) != len(features) or not spatial_ids or
            len(set(spatial_ids)) != len(spatial_ids) or
            any(report.get("scored_spatial_units") != len(spatial_ids) for report in payload.values())):
        raise ContractError("comparison axes must be nonempty, unique and consistent with reported coverage")
    methods = {name: {"report": str(Path(reports[name]).resolve()),
                      "scored_spatial_units": report.get("scored_spatial_units"),
                      "coverage_of_predicted_units": report.get("coverage_of_predicted_units"),
                      "mse": report.get("mse")} for name, report in payload.items()}
    metrics = {}
    for key in ("pearson", "auroc", "average_precision"):
        vectors = {name: report.get(key) for name, report in payload.items()}
        if any(not isinstance(v, list) or len(v) != len(features) for v in vectors.values()):
            raise ContractError(f"invalid {key} vector")
        common = [i for i in range(len(features)) if all(v[i] is not None for v in vectors.values())]
        if any(not np.isfinite(v[i]) for v in vectors.values() for i in common):
            raise ContractError(f"nonfinite {key} metric")
        metrics[key] = {"common_defined_features": len(common), "total_features": len(features),
                        "undefined_per_method": {name: sum(x is None for x in v) for name, v in vectors.items()},
                        "common_mean_per_method": {name: float(np.mean([v[i] for i in common])) if common else None
                                                   for name, v in vectors.items()}}
    result = {"metric": "common_domain_modality_comparison", "code_version": code_identity(), "observed": first["observed"],
              "evidence": first["evidence"], "common_spatial_units": len(first["scored_spatial_ids"]),
              "methods": methods, "metrics": metrics, "composite_ranking": None,
              "claim": "descriptive comparison on identical measured axes; no identity or generalization claim"}
    write_json(output, result)
    return result
