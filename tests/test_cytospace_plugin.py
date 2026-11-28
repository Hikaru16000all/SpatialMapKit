from pathlib import Path
import json
import sys
import tempfile
from types import SimpleNamespace
from unittest.mock import patch
import unittest

import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from examples.method_plugin.run_cytospace_score_graph import (
    capture_upstream,
    check_unique_duplicate_sampling,
    collapse_capacity_rows,
    h5ad_matrix_working_bytes,
    read_capacities,
    read_type_fractions,
    inspect_official_r_runtime,
    run_official_fraction_estimator,
    write_upstream_inputs,
    write_graph,
    write_mapping_config,
)
from spatialmapkit.score_io import read_score_graph


class CytoSpacePluginContractTests(unittest.TestCase):
    def test_unique_sampling_preflight_matches_native_fraction_apportionment(self):
        counts = check_unique_duplicate_sampling(
            5, ["A", "B", "C"], np.asarray([0.34, 0.33, 0.33]),
            {"A": 3, "B": 1, "C": 1})
        self.assertEqual(counts, {
            "A": {"requested_instances": 3, "available_reference_ids": 3,
                  "replacement_instances": 0},
            "B": {"requested_instances": 1, "available_reference_ids": 1,
                  "replacement_instances": 0},
            "C": {"requested_instances": 1, "available_reference_ids": 1,
                  "replacement_instances": 0},
        })

    def test_unique_sampling_preflight_allows_duplicate_sampling(self):
        allocations = check_unique_duplicate_sampling(
            10, ["A", "B"], np.asarray([0.8, 0.2]), {"A": 6, "B": 4})
        self.assertEqual(allocations["A"]["replacement_instances"], 2)
        self.assertEqual(allocations["B"]["replacement_instances"], 0)

    def test_unique_sampling_preflight_rejects_absent_reference_type(self):
        with self.assertRaisesRegex(ValueError, "no reference cells"):
            check_unique_duplicate_sampling(
                10, ["A", "B"], np.asarray([0.8, 0.2]), {"A": 10, "B": 0})

    def test_write_upstream_inputs_creates_destination_before_writing(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spatial = ad.AnnData(
                X=np.asarray([[1, 2], [3, 4]], dtype=np.int32),
                obs=pd.DataFrame(index=["spot-a", "spot-b"]),
                var=pd.DataFrame(index=["gene-a", "gene-b"]))
            spatial.obsm["spatial"] = np.asarray([[0.0, 0.0], [1.0, 1.0]])
            reference = ad.AnnData(
                X=np.asarray([[5, 6], [7, 8]], dtype=np.int32),
                obs=pd.DataFrame({"CellType": ["A", "B"]}, index=["cell-a", "cell-b"]),
                var=pd.DataFrame(index=["gene-a", "gene-b"]))
            input_dir = root / "upstream_inputs"

            spatial_ids, reference_ids = write_upstream_inputs(
                spatial, reference, ["gene-a", "gene-b"], np.asarray([1, 1]),
                "CellType", ["A", "B"], np.asarray([0.5, 0.5]), input_dir,
                downsample_off=False)

            self.assertEqual(spatial_ids, ["spot-a", "spot-b"])
            self.assertEqual(reference_ids, ["cell-a", "cell-b"])
            self.assertEqual({path.name for path in input_dir.iterdir()}, {
                "spatial_expression.tsv", "reference_expression.tsv",
                "reference_cell_types.tsv", "spot_capacities.tsv",
                "cell_type_fractions.tsv", "coordinates.tsv"})

    def test_write_upstream_inputs_can_prepare_official_estimator_inputs_first(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spatial = ad.AnnData(
                X=np.asarray([[1, 2], [3, 4]], dtype=np.int32),
                obs=pd.DataFrame(index=["spot-a", "spot-b"]),
                var=pd.DataFrame(index=["gene-a", "gene-b"]))
            spatial.obsm["spatial"] = np.asarray([[0.0, 0.0], [1.0, 1.0]])
            reference = ad.AnnData(
                X=np.asarray([[5, 6], [7, 8]], dtype=np.int32),
                obs=pd.DataFrame({"CellType": ["A", "B"]}, index=["cell-a", "cell-b"]),
                var=pd.DataFrame(index=["gene-a", "gene-b"]))
            input_dir = root / "upstream_inputs"

            write_upstream_inputs(
                spatial, reference, ["gene-a", "gene-b"], np.asarray([1, 1]),
                "CellType", None, None, input_dir, downsample_off=False)

            self.assertFalse((input_dir / "cell_type_fractions.tsv").exists())
            matrix = pd.read_csv(input_dir / "reference_expression.tsv", sep="\t", index_col=0)
            self.assertEqual(matrix.index.tolist(), ["gene-a", "gene-b"])
            self.assertEqual(matrix.columns.tolist(), ["cell-a", "cell-b"])
            labels = pd.read_csv(input_dir / "reference_cell_types.tsv", sep="\t", index_col=0)
            self.assertEqual(labels.loc["cell-a", "cell_type"], "A")

    def test_write_upstream_inputs_streams_sparse_reference_in_bounded_feature_blocks(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            features = [f"gene-{index:03d}" for index in range(65)]
            spatial_values = np.ones((2, len(features)), dtype=np.int32)
            reference_values = np.ones((3, len(features)), dtype=np.int32)
            spatial = ad.AnnData(
                X=sparse.csr_matrix(spatial_values),
                obs=pd.DataFrame(index=["spot-a", "spot-b"]),
                var=pd.DataFrame(index=features))
            spatial.obsm["spatial"] = np.asarray([[0.0, 0.0], [1.0, 1.0]])
            reference = ad.AnnData(
                X=sparse.csr_matrix(reference_values),
                obs=pd.DataFrame({"CellType": ["A", "B", "A"]},
                                 index=["cell-a", "cell-b", "cell-c"]),
                var=pd.DataFrame(index=features))
            input_dir = root / "upstream_inputs"
            dense_shapes = []
            original_toarray = sparse.csr_matrix.toarray

            def record_dense_shape(matrix, *args, **kwargs):
                dense_shapes.append(matrix.shape)
                return original_toarray(matrix, *args, **kwargs)

            with patch.object(sparse.csr_matrix, "toarray", new=record_dense_shape):
                write_upstream_inputs(
                    spatial, reference, features, np.asarray([1, 1]),
                    "CellType", None, None, input_dir, downsample_off=False)

            self.assertIn((64, 3), dense_shapes)
            self.assertLessEqual(max(rows for rows, _ in dense_shapes), 64)
            saved = pd.read_csv(input_dir / "reference_expression.tsv", sep="\t", index_col=0)
            self.assertEqual(saved.index.tolist(), features)
            self.assertEqual(saved.columns.tolist(), ["cell-a", "cell-b", "cell-c"])
            np.testing.assert_array_equal(saved.to_numpy(), reference_values.T)

    def test_official_fraction_estimator_uses_pinned_r_entry_and_declared_downsampling(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            estimator = root / "get_cellfracs_seuratv3.R"
            estimator.write_text("", encoding="utf-8")
            for name in ("reference_expression.tsv", "reference_cell_types.tsv",
                         "spatial_expression.tsv"):
                (root / name).write_text("", encoding="utf-8")

            def complete_estimator(command, **kwargs):
                if command[1] == "--version":
                    return SimpleNamespace(stdout="", stderr="Rscript version 4.4.1")
                if command[1] == "-e":
                    return SimpleNamespace(stdout="3.2.3\n", stderr="")
                (root / "spatialmapkit_Seurat_weights.txt").write_text(
                    "Index\tA\nFraction\t1.0\n", encoding="utf-8")
                return SimpleNamespace(stdout="", stderr="")

            with patch("examples.method_plugin.run_cytospace_score_graph.distribution",
                       return_value=SimpleNamespace(locate_file=lambda _: estimator)), \
                    patch("examples.method_plugin.run_cytospace_score_graph.shutil.which",
                          return_value="/env/bin/Rscript"), \
                    patch("examples.method_plugin.run_cytospace_score_graph.subprocess.run",
                          side_effect=complete_estimator) as run:
                output, runtime_version = run_official_fraction_estimator(
                    root, downsampling="balanced_10000", timeout_seconds=120)
                self.assertNotIn("--disable-fraction-downsampling", run.call_args.args[0])
                self.assertTrue(run.call_args.kwargs["check"])
                self.assertEqual(run.call_args.kwargs["timeout"], 120)
                self.assertIn("env", run.call_args.kwargs)
                self.assertEqual(run.call_args_list[1].args[0][1], "-e")
                self.assertEqual(output.name, "spatialmapkit_Seurat_weights.txt")
                self.assertEqual(runtime_version, "Rscript version 4.4.1")

                run.reset_mock()
                run_official_fraction_estimator(
                    root, downsampling="disabled", timeout_seconds=120)
                self.assertIn("--disable-fraction-downsampling", run.call_args.args[0])

    def test_official_r_runtime_rejects_non_v3_seurat_before_export(self):
        with patch("examples.method_plugin.run_cytospace_score_graph.subprocess.run",
                   side_effect=[
                       SimpleNamespace(stdout="Rscript 4.4.0", stderr=""),
                       SimpleNamespace(stdout="6.0.0\\n", stderr="")]):
            with self.assertRaisesRegex(ValueError, "requires Seurat 3.2.3"):
                inspect_official_r_runtime("/env/bin/Rscript")

    def test_h5ad_memory_preflight_reads_dense_and_sparse_metadata(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            obs = pd.DataFrame(index=["c1", "c2", "c3"])
            var = pd.DataFrame(index=["g1", "g2"])
            dense_path = root / "dense.h5ad"
            sparse_path = root / "sparse.h5ad"
            ad.AnnData(np.asarray([[1, 0], [0, 2], [3, 0]]), obs=obs, var=var).write_h5ad(dense_path)
            ad.AnnData(sparse.csr_matrix([[1, 0], [0, 2], [3, 0]]), obs=obs, var=var).write_h5ad(sparse_path)

            self.assertEqual(h5ad_matrix_working_bytes(dense_path), 6 * 64 + 5 * 128)
            self.assertEqual(h5ad_matrix_working_bytes(sparse_path), 3 * 128 + 5 * 128)

    def test_collapse_capacity_rows_preserves_exact_native_cost_order(self):
        costs = np.asarray([[0.2, -0.4], [0.2, -0.4], [1.0, 0.1]])
        locations = np.asarray([0, 0, 2])
        rows, columns, scores = collapse_capacity_rows(costs, locations, [2, 0, 1])

        self.assertEqual(rows.tolist(), [0, 0, 2, 2])
        self.assertEqual(columns.tolist(), [0, 1, 0, 1])
        np.testing.assert_array_equal(scores, [-0.2, 0.4, -1.0, -0.1])

    def test_graph_writer_maps_sampled_ids_and_retains_raw_native_costs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "score_graph"
            capacities = np.asarray([2, 0, 1])
            locations = np.asarray([0, 0, 2])
            costs = np.asarray([[0.2, -0.4], [0.2, -0.4], [1.0, 0.1]])
            rows, _, scores = collapse_capacity_rows(costs, locations, capacities)
            write_graph(root, rows=rows, scores=scores,
                spatial_ids=["s1", "s0", "s2"],
                reference_ids=["r1", "r2", "r3", "r4"],
                sampled_ids=["CELL_r3", "CELL_r1"], features=["g1", "g2"],
                native_costs=costs, location_repeat=locations, capacities=capacities,
                capacity_provenance={"capacity_source": "user", "dataset_id": "D1",
                                     "slice_id": "S1", "split_id": "train"},
                method_parameters={"score_semantics": "similarity", "capacity_source": "user"},
                environment={"packages": {"cytospace": "1.1.0"}})

            with np.load(root / "edges.npz", allow_pickle=False) as graph:
                self.assertEqual(graph["row_indices"].tolist(), [0, 0, 2, 2])
                self.assertEqual(graph["column_indices"].tolist(), [0, 1, 0, 1])
                np.testing.assert_array_equal(graph["scores"], [-0.2, 0.4, -1.0, -0.1])
            edge_rows, edge_columns, edge_scores, manifest = read_score_graph(
                root, ["s1", "s0", "s2"], ["r1", "r2", "r3", "r4"],
                expected_feature_ids=["g1", "g2"])
            self.assertEqual(edge_rows.tolist(), [0, 0, 2, 2])
            self.assertEqual(edge_columns.tolist(), [0, 1, 0, 1])
            np.testing.assert_array_equal(edge_scores, [-0.2, 0.4, -1.0, -0.1])
            self.assertEqual(manifest["capacities"], {"s1": 2, "s0": 0, "s2": 1})
            with np.load(root / "cytospace_native_costs.npz", allow_pickle=False) as native:
                np.testing.assert_array_equal(native["native_costs"], costs)
                self.assertEqual(native["sampled_reference_ids"].tolist(), ["r3", "r1"])

    def test_graph_writer_keeps_replacement_draws_on_distinct_instance_columns(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "score_graph"
            capacities = np.asarray([1, 1])
            locations = np.asarray([0, 1])
            costs = np.asarray([[0.2, 0.1], [0.4, 0.3]])
            rows, _, scores = collapse_capacity_rows(costs, locations, capacities)
            write_graph(root, rows=rows, scores=scores,
                spatial_ids=["s1", "s2"], reference_ids=["r1", "r2"],
                sampled_ids=["CELL_r1", "CELL_r1"], features=["g1", "g2"],
                native_costs=costs, location_repeat=locations, capacities=capacities,
                capacity_provenance={"capacity_source": "user", "dataset_id": "D1",
                    "slice_id": "S1", "split_id": "train"},
                method_parameters={"score_semantics": "similarity", "capacity_source": "user"},
                environment={"packages": {"cytospace": "1.1.0"}})

            with np.load(root / "edges.npz", allow_pickle=False) as graph:
                self.assertEqual(graph["column_indices"].tolist(), [0, 1, 0, 1])
            manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
            self.assertEqual([item["reference_id"] for item in manifest["sampled_reference_instances"]],
                             ["r1", "r1"])
            self.assertEqual(manifest["sampled_reference_replacement_count"], 1)

    def test_mapping_config_preserves_capacity_selectors_and_separate_decoder(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            config_path = root / "mapping_config.json"
            provenance = {"dataset_id": "D1", "slice_id": "S1", "split_id": "train"}
            write_mapping_config(config_path, spatial_path=root / "spatial.h5ad",
                reference_path=root / "reference.h5ad", graph_directory=root / "score_graph",
                capacity_file=root / "capacity.csv", capacity_provenance=provenance,
                budget={"memory_gib": 8, "disk_gib": 4, "threads": 1,
                        "timeout_seconds": 3600, "max_output_gib": 4})
            config = json.loads(config_path.read_text(encoding="utf-8"))
            self.assertEqual(config["method"], "native_score_graph")
            self.assertEqual(config["task"], "spot_capacity")
            self.assertEqual(config["capacity_split_id"], "train")
            self.assertEqual(config["score_graph"], str((root / "score_graph").resolve()))

    def test_collapse_capacity_rows_rejects_invalid_expansion(self):
        cases = [
            ([[0.2, -0.4], [0.2, -0.3], [1.0, 0.1]], [0, 0, 2], [2, 0, 1]),
            ([[0.2, -0.4], [1.0, 0.1]], [2, 0], [2, 0, 0]),
            ([[np.nan, 0.0]], [0], [1]),
            ([[0.2, 0.0]], [0], [1.0]),
        ]
        for costs, locations, capacities in cases:
            with self.subTest(capacities=capacities):
                with self.assertRaises(ValueError):
                    collapse_capacity_rows(costs, locations, capacities)

    def test_capture_wrapper_delegates_and_keeps_exact_results(self):
        native_result = (np.asarray([[1.0]]), np.asarray([0]))
        sampled = pd.DataFrame([[1.0]], columns=["CELL_ref-1"])
        module = SimpleNamespace(
            calculate_cost=lambda *args, **kwargs: native_result,
            sample_single_cells=lambda *args, **kwargs: sampled,
        )
        captured, original_cost, original_sampler = capture_upstream(module)

        self.assertIs(module.calculate_cost("input"), native_result)
        self.assertIs(module.sample_single_cells("input"), sampled)
        self.assertIs(captured["cost_calls"][0], native_result)
        self.assertEqual(captured["sampled_ids"], ["CELL_ref-1"])
        module.calculate_cost = original_cost
        module.sample_single_cells = original_sampler

    def test_capture_wrapper_preserves_repeated_source_cells_as_draws(self):
        sampled = pd.DataFrame([[1.0, 2.0]], columns=["CELL_ref-1", "CELL_ref-1"])
        module = SimpleNamespace(
            calculate_cost=lambda *args, **kwargs: (np.asarray([[0.0]]), np.asarray([0])),
            sample_single_cells=lambda *args, **kwargs: sampled,
        )
        captured, _, _ = capture_upstream(module)

        self.assertIs(module.sample_single_cells("input"), sampled)
        self.assertEqual(captured["sampled_ids"], ["CELL_ref-1", "CELL_ref-1"])

    def test_capacity_csv_reorders_exact_axis_and_rejects_incomplete_or_truth_source(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "capacity.csv"
            header = ("dataset_id,slice_id,split_id,spot_id,cell_count,capacity_source,"
                      "mean_cell_numbers,pipeline_version\n")
            rows = ("D1,S1,train,b,0,cytospace_rna_estimate,5,source-v1\n"
                    "D1,S1,train,a,2,cytospace_rna_estimate,5,source-v1\n")
            path.write_text(header + rows, encoding="utf-8")
            capacities, provenance = read_capacities(
                path, ["a", "b"], dataset_id="D1", slice_id="S1", split_id="train")
            self.assertEqual(capacities.tolist(), [2, 0])
            self.assertEqual(provenance["capacity_source"], "cytospace_rna_estimate")
            with self.assertRaisesRegex(ValueError, "exactly cover"):
                read_capacities(path, ["a", "c"], dataset_id="D1", slice_id="S1", split_id="train")
            path.write_text(header + rows.replace(",cytospace_rna_estimate,", ",benchmark_truth,"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "provenance"):
                read_capacities(path, ["a", "b"], dataset_id="D1", slice_id="S1", split_id="train")

    def test_type_fractions_require_full_label_coverage_and_unit_sum(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "Seurat_weights.txt"
            path.write_text("Index\tA\tB\nFraction\t0.25\t0.75\n", encoding="utf-8")
            labels, fractions = read_type_fractions(path, ["A", "B"])
            self.assertEqual(labels, ["A", "B"])
            np.testing.assert_array_equal(fractions, [0.25, 0.75])
            with self.assertRaisesRegex(ValueError, "cover"):
                read_type_fractions(path, ["A", "C"])
            path.write_text("Index\tA\tB\nFraction\t0.5\t0.4\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "sum to one"):
                read_type_fractions(path, ["A", "B"])


if __name__ == "__main__":
    unittest.main()

