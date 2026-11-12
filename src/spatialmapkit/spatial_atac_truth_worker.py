"""Worker entry point for evaluator-only spatial ATAC truth preparation."""
import json
from pathlib import Path
import sys

from .spatial_atac_truth import prepare_spatial_atac_truth


def main(config_path):
    config = json.loads(Path(config_path).read_text(encoding="utf-8"))
    prepare_spatial_atac_truth(config)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1]))
