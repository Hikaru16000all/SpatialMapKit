import sys

from .paired_assay_holdout import execute_assay_holdout, load_assay_holdout_config


if __name__ == "__main__":
    execute_assay_holdout(load_assay_holdout_config(sys.argv[1]))
