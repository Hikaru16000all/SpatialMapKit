import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))

from examples.method_plugin.celloc_external import (
    estimate_working_bytes,
    effective_memory_limit_bytes,
    build_mapping_config,
    _attach_supervisor_record,
    export_score_graph,
    inspect_inputs,
    load_capacities,
    resolve_config_input_paths,
    validate_paired_rna_axes,
)
from spatialmapkit.errors import ResourceLimit
from spatialmapkit.matching import assign_spots
from spatialmapkit.resources import Budget
from spatialmapkit.score_io import read_score_graph


class CellocExternalTests(unittest.TestCase):
    def test_portable_config_resolves_relative_inputs_from_replaceable_root(self):
        with tempfile.TemporaryDirectory() as directory:
            config_path = Path(directory) / "examples" / "celloc.json"
            config_path.parent.mkdir()
            config = {
                "input_root": "../../dataset-root",
                "spatial": "inputs/spatial.h5ad",
                "reference": "inputs/reference.h5ad",
                "capacities": "inputs/capacity.csv",
                "paired_rna": "inputs/paired-rna.h5ad",
                "output": "/runs/celloc",
            }

            resolved = resolve_config_input_paths(config, config_path)

            root = (config_path.parent / "../../dataset-root").resolve()
            for key, filename in (("spatial", "spatial.h5ad"),
                                  ("reference", "reference.h5ad"),
                                  ("capacities", "capacity.csv"),
                                  ("paired_rna", "paired-rna.h5ad")):
                self.assertEqual(resolved[key], str((root / "inputs" / filename).resolve()))
            self.assertEqual(resolved["output"], config["output"])
            self.assertEqual(config["spatial"], "inputs/spatial.h5ad")

    def test_published_portable_example_uses_relative_dataset_inputs(self):
        path = ROOT / "examples/method_plugin/celloc_spot_capacity.example.json"
        config = json.loads(path.read_text(encoding="utf-8"))
        resolved = resolve_config_input_paths(config, path)
        root = Path(config["input_root"]).resolve()
        for key in ("spatial", "reference", "capacities", "paired_rna"):
            self.assertFalse(Path(config[key]).is_absolute())
            self.assertEqual(resolved[key], str((root / config[key]).resolve()))

    def test_supervisor_record_updates_existing_producer_report(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            report_path = Path(temporary_directory) / "producer_report.json"
            report_path.write_text('{"status":"completed"}\n', encoding="utf-8")
            record = {"worker_exit_code": 0, "wall_seconds": 1.0}

            result = _attach_supervisor_record(report_path, record)

            self.assertEqual(result["supervisor"], record)
            self.assertEqual(json.loads(report_path.read_text(encoding="utf-8")), result)

    def test_frozen_config_has_raised_producer_and_mapping_budgets(self):
        path = ROOT / "examples/benchmark/dbitplus_spot_rna_holdout_celloc_v1.json"
        config = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual(config["producer_budget"], {
            "memory_gib": 384, "disk_gib": 48, "threads": 24,
            "timeout_seconds": 172800, "max_output_gib": 32})
        self.assertEqual(config["mapping_budget"], {
            "memory_gib": 64, "disk_gib": 24, "threads": 4,
            "timeout_seconds": 172800, "max_output_gib": 24})

    def test_effective_memory_cap_preserves_quarter_available_memory(self):
        gib = 1024**3
        self.assertEqual(effective_memory_limit_bytes(384, 400 * gib), 300 * gib)
        self.assertEqual(effective_memory_limit_bytes(128, 400 * gib), 128 * gib)
        with self.assertRaises(ValueError):
            effective_memory_limit_bytes(384, 0)

    def test_capacities_are_reordered_to_the_exact_spatial_axis(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "capacities.csv"
            pd.DataFrame({"spot": ["s2", "s1"], "count": [0, 2]}).to_csv(path, index=False)
            np.testing.assert_array_equal(
                load_capacities(path, ["s1", "s2"], spot_id_column="spot", capacity_column="count"),
                [2, 0],
            )

    def test_capacities_reject_duplicate_missing_and_fractional_rows(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "capacities.csv"
            for ids, values in ((["s1", "s1"], [1, 1]), (["s1", "s3"], [1, 1]),
                                (["s1", "s2"], [1, 0.5])):
                pd.DataFrame({"spot": ids, "count": values}).to_csv(path, index=False)
                with self.subTest(ids=ids, values=values):
                    with self.assertRaises(ValueError):
                        load_capacities(path, ["s1", "s2"], spot_id_column="spot", capacity_column="count")

    def test_preflight_estimate_accounts_for_reference_distance_copies(self):
        result = estimate_working_bytes(2, 4, 3, 5, 7)
        expected = 5 * 4 * 4 * 8 + 4 * 4 * 2 * 8 + 3 * 6 * 3 * 8 + 12 + 2 * 1024**3
        self.assertEqual(result, expected)

    def test_paired_rna_may_contain_additional_features_but_must_cover_mapping_axis(self):
        paired_count = validate_paired_rna_axes(
            ["r1", "r2"], ["g1", "g2"], ["r1", "r2"], ["heldout", "g2", "g1"])
        self.assertEqual(paired_count, 3)
        with self.assertRaisesRegex(ValueError, "lacks 1 frozen mapping feature IDs"):
            validate_paired_rna_axes(
                ["r1", "r2"], ["g1", "g2"], ["r1", "r2"], ["heldout", "g1"])

    def test_input_preflight_checks_full_axes_capacity_provenance_and_memory_reserve(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            parent = root / "case"
            parent.mkdir()
            spatial = ad.AnnData(np.ones((2, 3)),
                obs=pd.DataFrame(index=["s1", "s2"]),
                var=pd.DataFrame(index=["g1", "g2", "g3"]))
            spatial.obsm["spatial"] = np.asarray([[0.0, 0.0], [1.0, 1.0]])
            reference = ad.AnnData(np.ones((4, 3)),
                obs=pd.DataFrame(index=["r1", "r2", "r3", "r4"]),
                var=pd.DataFrame(index=["g1", "g2", "g3"]))
            spatial_path, reference_path = root / "spatial.h5ad", root / "reference.h5ad"
            spatial.write_h5ad(spatial_path)
            reference.write_h5ad(reference_path)
            paired_path = root / "paired.h5ad"
            paired = ad.AnnData(np.ones((4, 4)),
                obs=pd.DataFrame(index=["r1", "r2", "r3", "r4"]),
                var=pd.DataFrame(index=["g3", "heldout", "g1", "g2"]))
            paired.write_h5ad(paired_path)
            capacity_path = root / "capacities.csv"
            pd.DataFrame({"spot": ["s2", "s1"], "count": [1, 2],
                "capacity_source": ["same_section_registered_mxif_cell_count"] * 2}).to_csv(
                    capacity_path, index=False)
            output = parent / "producer"
            budget = Budget(memory_gib=8, disk_gib=1, threads=1,
                timeout_seconds=60, max_output_gib=1)
            mocked_resources = {"available_memory_bytes": 16 * 1024**3,
                "free_disk_bytes": 8 * 1024**3}
            with patch("examples.method_plugin.celloc_external.preflight", return_value=mocked_resources):
                result = inspect_inputs(spatial_path, reference_path, capacity_path, output, budget,
                    spot_id_column="spot", capacity_column="count",
                    capacity_source="same_section_registered_mxif_cell_count", paired_rna_path=paired_path)
            self.assertEqual(result["capacity_sum"], 3)
            self.assertEqual(result["capacity_source"], "same_section_registered_mxif_cell_count")
            self.assertTrue(result["full_reference_axis"])
            self.assertTrue(result["paired_rna_axis_checked"])
            self.assertEqual(result["paired_rna_feature_count"], 4)
            self.assertTrue(result["mapping_features_present_in_paired_rna"])
            paired_missing = ad.AnnData(np.ones((4, 3)),
                obs=pd.DataFrame(index=["r1", "r2", "r3", "r4"]),
                var=pd.DataFrame(index=["g1", "g2", "heldout"]))
            paired_missing_path = root / "paired_missing.h5ad"
            paired_missing.write_h5ad(paired_missing_path)
            with self.assertRaisesRegex(ValueError, "lacks 1 frozen mapping feature IDs"):
                inspect_inputs(spatial_path, reference_path, capacity_path, parent / "missing", budget,
                    spot_id_column="spot", capacity_column="count",
                    capacity_source="same_section_registered_mxif_cell_count",
                    paired_rna_path=paired_missing_path)
            with patch("examples.method_plugin.celloc_external.preflight", side_effect=ResourceLimit("reserve")):
                with self.assertRaises(ResourceLimit):
                    inspect_inputs(spatial_path, reference_path, capacity_path, output, budget,
                        spot_id_column="spot", capacity_column="count",
                        capacity_source="same_section_registered_mxif_cell_count", paired_rna_path=paired_path)

    def test_mapping_config_keeps_frozen_capacity_and_paired_source_selectors(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paired = root / "paired.h5ad"
            paired.touch()
            config = build_mapping_config({
                "capacities": root / "capacity.csv", "paired_rna": paired,
                "capacity_dataset_id": "dataset", "capacity_slice_id": "slice",
                "capacity_split_id": "split", "spatial": root / "spatial.h5ad",
                "reference": root / "reference.h5ad", "output": root / "producer",
            }, root / "producer" / "score_graph")
            self.assertEqual(config["task"], "spot_capacity")
            self.assertEqual(config["capacity_split_id"], "split")
            self.assertEqual(config["paired_modalities"]["rna"], str(paired.resolve()))
            self.assertEqual(config["score_graph"], str((root / "producer" / "score_graph").resolve()))

    def test_native_transport_is_transposed_and_decodes_with_exact_capacities(self):
        native_reference_by_spot = np.asarray([
            [0.90, 0.10],
            [0.20, 0.80],
            [0.30, 0.70],
        ])
        with tempfile.TemporaryDirectory() as directory:
            graph = Path(directory) / "score_graph"
            summary = export_score_graph(graph, native_reference_by_spot,
                ["s1", "s2"], ["r1", "r2", "r3"], ["g1", "g2"],
                capacity_source="same_section_registered_mxif_cell_count", environment={"python": "test"},
                parameters={"task": "mapping"})
            rows, columns, values, manifest = read_score_graph(
                graph, ["s1", "s2"], ["r1", "r2", "r3"],
                expected_feature_ids=["g1", "g2"])
            self.assertEqual(summary["positive_support_edges"], 6)
            scores = np.zeros((2, 3), dtype=np.float64)
            support = np.zeros((2, 3), dtype=bool)
            scores[rows, columns] = values
            support[rows, columns] = True
            mapping = assign_spots(scores, support, ["s1", "s2"], ["r1", "r2", "r3"],
                np.asarray([1, 1]), capacity_source="same_section_registered_mxif_cell_count")
            self.assertEqual(mapping.spatial_ids, ("s1", "s2"))
            self.assertEqual(set(mapping.reference_ids), {"r1", "r2"})
            self.assertEqual(manifest["score_semantics"], "probability")
            self.assertIn("vendor snapshot", manifest["source_version"])
            self.assertIn("package/license snapshot", manifest["source_version"])
            self.assertIn("full frozen reference-cell axis", manifest["adaptation"])
            self.assertEqual(manifest["method_parameters"]["reference_pool_reduction"], False)

    def test_export_rejects_invalid_native_transport(self):
        with tempfile.TemporaryDirectory() as directory:
            for matrix in (np.asarray([[0.2, 0.2]]), np.asarray([[np.nan, 1.0]]),
                           np.asarray([[-0.1, 1.1]])):
                with self.subTest(matrix=matrix.tolist()):
                    with self.assertRaises(ValueError):
                        export_score_graph(Path(directory) / f"graph-{len(matrix)}-{matrix[0, 0]}",
                            matrix, ["s1", "s2"], ["r1"], ["g1"],
                            capacity_source="same_section_registered_mxif_cell_count", environment={}, parameters={})


if __name__ == "__main__":
    unittest.main()
