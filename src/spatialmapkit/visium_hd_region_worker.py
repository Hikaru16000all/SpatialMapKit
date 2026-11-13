"""Run an explicit Visium HD region extraction under the supervisor."""
import sys
from .visium_hd_region import execute_region, load_region_config

if __name__ == "__main__":
    execute_region(load_region_config(sys.argv[1]))
