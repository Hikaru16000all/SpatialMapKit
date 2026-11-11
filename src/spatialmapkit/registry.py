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
