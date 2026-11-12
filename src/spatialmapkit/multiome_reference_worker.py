"""Worker entry point for bounded 10x RNA+ATAC reference preparation."""
import sys

from .multiome_reference import execute_multiome_reference, load_multiome_reference_config


if __name__ == "__main__":
    config = load_multiome_reference_config(sys.argv[1])
    execute_multiome_reference(config)
