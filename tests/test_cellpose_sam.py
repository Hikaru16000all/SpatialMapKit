import importlib
import json
import sys
import types
from io import BytesIO
from pathlib import Path

import numpy as np
import tifffile

from spatialmapkit.cellpose_sam import (
    CELLPOSE_MODEL_REVISION,
    execute_cellpose_sam,
    inspect_cellpose_sam,
    load_cellpose_sam_config,
)
from spatialmapkit.operations import OPERATIONS, declared_paths, operation_api


def _config(tmp_path):
    image_path = tmp_path / "dapi.ome.tif"
    tifffile.imwrite(image_path, np.arange(64, dtype=np.uint16).reshape(8, 8), ome=True,
                     metadata={"axes": "YX", "Channel": {"Name": "DAPI"},
                               "PhysicalSizeX": 0.5, "PhysicalSizeY": 0.5,
                               "PhysicalSizeXUnit": "µm", "PhysicalSizeYUnit": "µm"})
    config_path = tmp_path / "cellpose.json"
    config_path.write_text(json.dumps({
        "schema_version": 1, "image": "dapi.ome.tif", "output": "result",
        "dataset_id": "fixture", "channel_index": 0, "channel_name": "DAPI",
        "coordinate_system": "registered_fullres_pixels", "pixel_size_um": 0.5,
        "device": "cpu", "batch_size": 1,
        "budget": {"memory_gib": 2, "disk_gib": 0.1, "threads": 1,
                   "timeout_seconds": 30, "max_output_gib": 1}}), encoding="utf-8")
    return config_path


def test_cellpose_sam_registered_operation_inspects_ome_plane(tmp_path, monkeypatch):
    config_path = _config(tmp_path)
    config = load_cellpose_sam_config(config_path)
    module = importlib.import_module("spatialmapkit.cellpose_sam")
    monkeypatch.setattr(module, "version", lambda name: "4.2.1")
    report = inspect_cellpose_sam(config)
    assert report["image"]["shape_yx"] == [8, 8]
    assert report["image"]["channel_name"] == "DAPI"
    assert report["model_revision"] == CELLPOSE_MODEL_REVISION
    assert "cellpose_sam_segmentation" in OPERATIONS
    loader, inspector, worker = operation_api("cellpose_sam_segmentation")
    assert loader is load_cellpose_sam_config
    assert inspector is inspect_cellpose_sam
    assert worker == "spatialmapkit.cellpose_sam_worker"
    assert set(declared_paths("cellpose_sam_segmentation", config)) == {
        config["image"], config["output"]}


def test_cellpose_sam_inspector_explains_missing_optional_dependency(tmp_path, monkeypatch):
    from importlib.metadata import PackageNotFoundError
    from spatialmapkit.errors import ContractError
    config = load_cellpose_sam_config(_config(tmp_path))
    module = importlib.import_module("spatialmapkit.cellpose_sam")
    monkeypatch.setattr(module, "version", lambda name: (_ for _ in ()).throw(PackageNotFoundError(name)))
    try:
        inspect_cellpose_sam(config)
    except ContractError as exc:
        assert "optional cellpose-sam dependency" in str(exc)
    else:
        raise AssertionError("missing Cellpose dependency should fail with installation guidance")


def test_cellpose_sam_worker_saves_sparse_labels_with_pinned_model_provenance(
        tmp_path, monkeypatch):
    config = load_cellpose_sam_config(_config(tmp_path))
    module = importlib.import_module("spatialmapkit.cellpose_sam")
    monkeypatch.setattr(module, "version", lambda name: "4.2.1")

    class Response(BytesIO):
        headers = {"Content-Length": "7"}

        def __enter__(self):
            return self

        def __exit__(self, *_):
            self.close()

    monkeypatch.setattr(module.urllib.request, "urlopen", lambda *args, **kwargs: Response(b"weights"))
    masks = np.zeros((8, 8), dtype=np.int32)
    masks[2:4, 3:5] = 1

    class FakeModel:
        def __init__(self, *, gpu, pretrained_model, device):
            assert gpu is False
            assert device.type == "cpu"
            assert Path(pretrained_model).is_file()

        def eval(self, image, **kwargs):
            assert image.shape == masks.shape
            assert kwargs["bsize"] == 256
            return masks.copy(), None, None, None

    cellpose = types.ModuleType("cellpose")
    cellpose.models = types.SimpleNamespace(CellposeModel=FakeModel)
    monkeypatch.setitem(sys.modules, "cellpose", cellpose)

    result = execute_cellpose_sam(config)

    assert result["status"] == "completed"
    assert result["model_revision"] == CELLPOSE_MODEL_REVISION
    assert result["objects"] == 1
    from scipy import sparse
    saved = sparse.load_npz(Path(config["output"]) / "labels.npz")
    assert saved.shape == masks.shape
    assert saved.nnz == 4
    source = json.loads((Path(config["output"]) / "model_assets/model_source.json").read_text())
    assert source["revision"] == CELLPOSE_MODEL_REVISION
    assert source["downloaded_bytes"] == len(b"weights")
