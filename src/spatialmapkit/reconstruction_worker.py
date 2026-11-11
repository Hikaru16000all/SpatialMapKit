import sys

from .reconstruction import execute_reconstruction, load_reconstruction_config

if __name__ == "__main__":
    execute_reconstruction(load_reconstruction_config(sys.argv[1]))
