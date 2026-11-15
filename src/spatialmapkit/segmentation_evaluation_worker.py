"""Resource-supervised independent instance-mask evaluation."""
import sys

from .segmentation_evaluation import execute_segmentation_evaluation, load_segmentation_evaluation_config


if __name__ == "__main__":
    execute_segmentation_evaluation(load_segmentation_evaluation_config(sys.argv[1]))
