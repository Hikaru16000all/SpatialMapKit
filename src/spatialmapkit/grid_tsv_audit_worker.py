import sys
from .grid_tsv_audit import execute_grid_audit, load_grid_audit_config

if __name__ == "__main__":
    execute_grid_audit(load_grid_audit_config(sys.argv[1]))
