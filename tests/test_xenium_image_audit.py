import numpy as np
import pytest
from spatialmapkit.errors import ContractError
from spatialmapkit.xenium_image_audit import compare_blocks


def test_exact_block_comparison_detects_changed_pixel_and_shape():
    source = np.arange(35, dtype=np.uint16).reshape(7, 5)
    target = source.copy()
    compare_blocks(source, target, block_rows=3)
    target[5, 3] += 1
    with pytest.raises(ContractError, match="rows 3:6"):
        compare_blocks(source, target, block_rows=3)
    with pytest.raises(ContractError, match="axes or dtype"):
        compare_blocks(source, source[:, :-1])
