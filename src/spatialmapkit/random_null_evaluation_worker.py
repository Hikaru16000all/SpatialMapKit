import sys

from .random_null_evaluation import evaluate_random_null, load_random_null_config


if __name__ == "__main__":
    evaluate_random_null(load_random_null_config(sys.argv[1]))
