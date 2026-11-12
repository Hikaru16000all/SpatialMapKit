import sys

from .gex_grid import execute_gex_grid, load_gex_grid_config


if __name__ == "__main__":
    execute_gex_grid(load_gex_grid_config(sys.argv[1]))
