"""Capabilities distinguish implemented routes from unvalidated candidates."""
from importlib.metadata import PackageNotFoundError, version

METHODS = {
    "scvi_latent": {"status": "experimental_adapter", "source": "scvi-tools", "version": "1.2.1",
                    "tasks": ["cell_unique"], "license": "BSD-3-Clause",
                    "adaptation": "joint raw-RNA scVI representation, project latent distance, exact unique decoding"},
    "native_score_graph": {"status": "developer_interchange", "source": "project", "version": "1", "tasks": ["cell_unique"]},
    "pearson": {"status": "reference_comparator", "source": "project", "version": "1", "tasks": ["cell_unique", "spot_capacity"]},
    "cosine": {"status": "reference_comparator", "source": "project", "version": "1", "tasks": ["cell_unique", "spot_capacity"]},
    "tangram": {"status": "experimental_adapter", "source": "tangram-sc", "version": "1.0.4",
                "tasks": ["cell_unique", "spot_capacity"], "license": "BSD-3-Clause",
                "adaptation": "native cells-mode scores followed by independent exact unique decoding"},
}

TASKS = {
    "cell_unique": {"status": "implemented_core", "unit": "one spatial cell to one observed reference cell",
        "capacity": "one distinct reference per spatial cell; unused references allowed",
        "production_truth_policy": "identity truth is evaluation-only and must not guide prediction",
        "direct_evaluation": "requires independent spatial-cell to reference-cell identity truth",
        "auxiliary_evaluation": ["held-out feature recovery", "regional agreement", "stability", "resource use"]},
    "spot_capacity": {"status": "implemented_core", "unit": "distinct reference cells assigned to each spatial spot",
        "capacity": "integer capacity per spot with explicit user, image, or independent-estimate provenance",
        "production_truth_policy": "hidden evaluation capacities and identities are forbidden as prediction inputs",
        "direct_evaluation": "requires independent spot composition or identity truth",
        "auxiliary_evaluation": ["held-out feature recovery", "regional agreement", "stability", "resource use"]},
}


def task_catalog():
    return {"tasks": [dict(record, id=name) for name, record in TASKS.items()],
            "recommendation_evidence": "task-specific cross-dataset validation pending; no universal best method"}


def method_catalog():
    items = []
    for name, record in METHODS.items():
        item = dict(record, id=name, recommended_best=False)
        if record["source"] != "project":
            try:
                installed = version(record["source"])
            except PackageNotFoundError:
                installed = None
            item.update(installed_version=installed, dependency_ready=installed == record["version"])
        items.append(item)
    return {"methods": items, "formal_recommendation_evidence": "pending cross-dataset validation"}
