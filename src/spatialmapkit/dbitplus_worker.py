"""Worker entry point for the bounded DBiTplus preparation operation."""
import sys

from .dbitplus import execute_dbitplus, load_dbitplus_config


if __name__ == "__main__":
    execute_dbitplus(load_dbitplus_config(sys.argv[1]))
