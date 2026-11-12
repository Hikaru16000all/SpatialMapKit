"""Worker for resource-supervised segmentation/Space Ranger spot overlap runs."""
import sys

from .spot_evaluation import execute_spot_evaluation, load_spot_evaluation_config


if __name__ == "__main__":
    execute_spot_evaluation(load_spot_evaluation_config(sys.argv[1]))
