"""CLI compatibility wrapper for the registered spot RNA holdout operation."""
from spatialmapkit.spot_rna_holdout import (
    load_spot_rna_holdout_config as load_config,
    prepare_spot_rna_holdout as prepare,
)

__all__ = ["load_config", "prepare"]


if __name__ == "__main__":
    from spatialmapkit.spot_rna_holdout import main

    main()
