"""Resource-supervised LabelMe annotation preparation."""
import sys

from .labelme_annotations import execute_labelme, load_labelme_config


if __name__ == "__main__":
    execute_labelme(load_labelme_config(sys.argv[1]))
