import sys

from .snare_control import execute_control, load_control_config

if __name__ == "__main__":
    execute_control(load_control_config(sys.argv[1]))
