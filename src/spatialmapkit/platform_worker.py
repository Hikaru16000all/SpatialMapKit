import sys

from .platforms import execute_import, load_import_config

if __name__ == "__main__":
    execute_import(load_import_config(sys.argv[1]))
