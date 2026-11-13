"""Run fixed Slide-tags split under the resource supervisor."""
import sys
from .slidetags_split import execute_split, load_split_config

if __name__ == "__main__":
    execute_split(load_split_config(sys.argv[1]))
