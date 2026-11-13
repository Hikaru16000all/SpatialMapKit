import sys
from .grid_tsv_stage import execute_grid_tsv, load_grid_tsv_config

if __name__ == "__main__":
    execute_grid_tsv(load_grid_tsv_config(sys.argv[1]))
