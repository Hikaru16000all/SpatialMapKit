import sys

from .random_unique_control import load_random_control_config, prepare_random_control


if __name__ == "__main__":
    prepare_random_control(load_random_control_config(sys.argv[1]))
