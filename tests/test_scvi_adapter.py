from importlib.metadata import PackageNotFoundError, version
import json

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from spatialmapkit.errors import ContractError
from spatialmapkit.scvi_adapter import checked_parameters, count_matrix
from spatialmapkit.workflow import execute, load_config


def test_count_contract_and_parameter_rejections():
    for value in ({"max_epochs": 0}, {"n_latent": True}, {"seed": -1}, {"batch_size": 1}, {"device": "cuda"}):
        with pytest.raises(ContractError):
            checked_parameters(value)
    for values in ([[1, 0.5], [2, 3]], [[0, 0], [2, 3]], [[1, float("nan")], [2, 3]]):
        data = ad.AnnData(np.array(values), var=pd.DataFrame(index=["a", "b"]))
        with pytest.raises(ContractError):
            count_matrix(data, ["a", "b"])


def test_native_training_and_original_paired_transfer(tmp_path):
    try:
        installed = version("scvi-tools")
    except PackageNotFoundError:
        pytest.skip("pinned native environment not installed")
    if installed != "1.2.1":
        pytest.skip("requires scvi-tools==1.2.1")
    rng = np.random.default_rng(42)
    genes = [f"g{i}" for i in range(12)]
    reference = ad.AnnData(sparse.csr_matrix(rng.poisson(3, (32, 12)).astype(np.float32)),
        obs=pd.DataFrame(index=[f"r{i}" for i in range(32)]), var=pd.DataFrame(index=genes))
    spatial = reference[:8].copy()
    spatial.obs_names = [f"s{i}" for i in range(8)]
    spatial.obs["sealed_label"] = "not a model covariate"
    # Deliberately reversed paired axes prove the transferred values follow IDs.
    paired = ad.AnnData(np.arange(64).reshape(32, 2)[::-1].copy(),
        obs=pd.DataFrame(index=reference.obs_names[::-1]), var=pd.DataFrame(index=["p1", "p2"]))
    for name, data in (("reference", reference), ("spatial", spatial), ("protein", paired)):
        data.write_h5ad(tmp_path / f"{name}.h5ad")
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({"schema_version": 1, "task": "cell_unique", "method": "scvi_latent",
        "spatial": "spatial.h5ad", "reference": "reference.h5ad", "output": "run",
        "method_parameters": {"max_epochs": 2, "batch_size": 16, "n_latent": 3},
        "paired_modalities": {"protein": "protein.h5ad"},
        "budget": {"memory_gib": 6, "disk_gib": 0.001}}))
    result = execute(load_config(config_path))
    assert result["unique_reference_count"] == 8
    output = tmp_path / "run"
    transferred = ad.read_h5ad(output / "transferred_protein.h5ad")
    expected = paired[transferred.obs["reference_id"].tolist()].X
    np.testing.assert_array_equal(transferred.X, expected)
    assert not transferred.uns["spatialmapkit_transfer"]["generated_values"]
    mapping = json.loads((output / "mapping.json").read_text(encoding="utf-8"))
    assert mapping["provenance"]["native_mapping_scores"] is False
    assert type(mapping["provenance"]["torch_version"]) is str
    assert "经改编" in mapping["provenance"]["adaptation"]
    assert transferred.uns["spatialmapkit_assignment"]["torch_version"] == mapping["provenance"]["torch_version"]
    assert (output / "scvi_artifacts/model/model.pt").is_file()
    with np.load(output / "scvi_artifacts/latent.npz") as latent:
        assert latent["reference_ids"].tolist() == reference.obs_names.tolist()
        assert latent["spatial_ids"].tolist() == spatial.obs_names.tolist()
        assert latent["reference"].shape == (32, 3)
