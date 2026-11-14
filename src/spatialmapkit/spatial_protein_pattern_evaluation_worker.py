import sys

from .spatial_protein_pattern_evaluation import (
    evaluate_spatial_protein_pattern,
    load_pattern_evaluation_config,
)


if __name__ == "__main__":
    evaluate_spatial_protein_pattern(load_pattern_evaluation_config(sys.argv[1]))
