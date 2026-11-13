import sys

from .paired_spatial_subquery import load_subquery_config, prepare_spatial_subquery


if __name__ == "__main__":
    prepare_spatial_subquery(load_subquery_config(sys.argv[1]))
