import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from spatialmapkit.resources import Budget


PLUGIN_PATH = Path(__file__).resolve().parents[1] / "examples/method_plugin/tangramrefinement_external.py"
SPEC = importlib.util.spec_from_file_location("tangramrefinement_external", PLUGIN_PATH)
PLUGIN = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PLUGIN)


def _inputs(tmp_path):
    spatial = ad.AnnData(np.array([[1, 0], [0, 2]], dtype=np.float32),
        obs=pd.DataFrame(index=["s1", "s2"]), var=pd.DataFrame(index=["g1", "g2"]))
    spatial.obsm["spatial"] = np.array([[0, 0], [1, 1]], dtype=np.float64)
    reference = ad.AnnData(np.array([[1, 2], [3, 4], [5, 6]], dtype=np.float32),
        obs=pd.DataFrame(index=["r1", "r2", "r3"]), var=pd.DataFrame(index=["g1", "g2"]))
    labels = ad.AnnData(np.zeros((3, 1), dtype=np.float32),
        obs=pd.DataFrame({"celltype": ["B", "T", "M"]}, index=["r3", "r1", "r2"]),
        var=pd.DataFrame(index=["unused"]))
    for name, data in (("spatial.h5ad", spatial), ("reference.h5ad", reference),
                       ("labels.h5ad", labels)):
        data.write_h5ad(tmp_path / name)
    return tmp_path / "spatial.h5ad", tmp_path / "reference.h5ad", tmp_path / "labels.h5ad"


def test_preflight_accepts_separate_reference_labels_aligned_by_ids(tmp_path):
    spatial, reference, labels = _inputs(tmp_path)
    report = PLUGIN.inspect(spatial, reference, "celltype", tmp_path / "graph",
        Budget(memory_gib=4, disk_gib=0.001, threads=1, timeout_seconds=10,
               max_output_gib=1), labels)
    assert report["reference_ids"] == ["r1", "r2", "r3"]
    assert report["annotation_source"] == str(labels.resolve())


def test_preflight_rejects_incomplete_annotation_reference_axis(tmp_path):
    spatial, reference, labels = _inputs(tmp_path)
    annotations = ad.read_h5ad(labels)
    annotations = annotations[annotations.obs_names != "r2"].copy()
    annotations.write_h5ad(labels)
    with pytest.raises(ValueError, match="complete reference ID axis"):
        PLUGIN.inspect(spatial, reference, "celltype", tmp_path / "graph",
            Budget(memory_gib=4, disk_gib=0.001, threads=1, timeout_seconds=10,
                   max_output_gib=1), labels)
