import sys
from .modality_comparison_operation import execute_comparison, load_comparison_config

if __name__ == "__main__":
    execute_comparison(load_comparison_config(sys.argv[1]))
