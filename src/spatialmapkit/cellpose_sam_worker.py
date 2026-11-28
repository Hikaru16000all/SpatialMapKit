import sys

from .cellpose_sam import execute_cellpose_sam, load_cellpose_sam_config

if __name__ == "__main__":
    execute_cellpose_sam(load_cellpose_sam_config(sys.argv[1]))
