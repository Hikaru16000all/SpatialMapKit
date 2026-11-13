import sys
from .paired_reference import execute_paired_reference, load_paired_reference_config

if __name__ == "__main__":
    execute_paired_reference(load_paired_reference_config(sys.argv[1]))
