import sys

from .morphology import execute_scaled_he, load_scaled_he_config


if __name__ == "__main__":
    execute_scaled_he(load_scaled_he_config(sys.argv[1]))
