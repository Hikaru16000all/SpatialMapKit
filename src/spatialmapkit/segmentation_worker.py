import sys

from .segmentation import execute_segmentation, load_segmentation_config

if __name__ == "__main__":
    execute_segmentation(load_segmentation_config(sys.argv[1]))
