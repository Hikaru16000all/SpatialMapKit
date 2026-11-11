import sys

from .workflow import execute, load_config

if __name__ == "__main__":
    execute(load_config(sys.argv[1]))
