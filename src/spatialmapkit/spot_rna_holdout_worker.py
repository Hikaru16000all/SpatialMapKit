"""Worker entry point for bounded frozen spot RNA feature-split preparation."""
import sys

from .spot_rna_holdout import load_spot_rna_holdout_config, prepare_spot_rna_holdout


if __name__ == "__main__":
    prepare_spot_rna_holdout(load_spot_rna_holdout_config(sys.argv[1]))
