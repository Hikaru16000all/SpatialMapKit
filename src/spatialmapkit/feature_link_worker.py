"""Worker entry point for supervised feature-link preparation."""
import json
from pathlib import Path
import sys

from .feature_link import prepare_feature_linked_h5ad


def main(config_path):
    config = json.loads(Path(config_path).read_text(encoding="utf-8"))
    budget = config["budget"]
    prepare_feature_linked_h5ad(config["source"], config["reference"], config["output"],
        source_feature_column=config["source_feature_column"],
        memory_mib=int(budget["memory_gib"] * 1024),
        disk_reserve_mib=max(1, int(budget["disk_gib"] * 1024)),
        exclude_unsupported_cells=config.get("exclude_unsupported_cells", False),
        exclude_ambiguous_features=config.get("exclude_ambiguous_features", False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1]))
