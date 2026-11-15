import sys
from .spatial_feature_holdout import load_feature_holdout_config, prepare_feature_holdout

if __name__ == "__main__":
    prepare_feature_holdout(load_feature_holdout_config(sys.argv[1]))
