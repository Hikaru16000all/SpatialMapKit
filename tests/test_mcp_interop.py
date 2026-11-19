"""Interoperability smoke test with the separately pinned official MCP client."""
import asyncio
import importlib.metadata
import json
from pathlib import Path
import sys

import pytest

mcp = pytest.importorskip("mcp")
from mcp import Client, StdioServerParameters


def test_official_mcp_sdk_stdio_client_can_list_and_call_tools(tmp_path):
    assert importlib.metadata.version("mcp") == "2.3.0"
    project = Path(__file__).resolve().parents[1]
    server = StdioServerParameters(
        command=sys.executable,
        args=["-m", "spatialmapkit", "serve-mcp", "--root", str(tmp_path)],
        env={"PYTHONPATH": str(project / "src"), "PYTHONDONTWRITEBYTECODE": "1"},
    )

    async def exercise_client():
        async with Client(server) as client:
            listed = await client.list_tools()
            response = await client.call_tool("list_methods", {})
            platform_response = await client.call_tool("list_platforms", {})
            return listed, response, platform_response

    listed, response, platform_response = asyncio.run(exercise_client())
    names = {tool.name for tool in listed.tools}
    assert {"list_methods", "list_platforms", "inspect_operation", "submit_operation"} <= names
    assert all(tool.output_schema == {"type": "object", "additionalProperties": True}
               for tool in listed.tools)
    assert response.is_error is False
    payload = json.loads(response.content[0].text)
    assert response.structured_content == payload
    assert {method["id"] for method in payload["methods"]} >= {"pearson", "cosine", "tangram"}
    assert platform_response.is_error is False
    platform_payload = json.loads(platform_response.content[0].text)
    assert platform_response.structured_content == platform_payload
    assert {platform["id"] for platform in platform_payload["platforms"]} == {
        "visium", "visium_hd", "stereoseq", "xenium", "cosmx", "merfish_merscope"}


def test_official_mcp_sdk_matches_python_and_cli_spot_mapping(tmp_path):
    assert importlib.metadata.version("mcp") == "2.3.0"
    import anndata as ad
    import os
    import numpy as np
    import subprocess

    from spatialmapkit import inspect_operation, run_operation
    from spatialmapkit.examples import create_spot_example

    root = tmp_path.resolve()
    create_spot_example(root / "spot")
    project = Path(__file__).resolve().parents[1]
    source_config = root / "spot/mapping.json"
    python_config = root / "spot/mapping_python.json"
    python_payload = json.loads(source_config.read_text())
    python_payload["output"] = "run_cosine_python"
    python_config.write_text(json.dumps(python_payload))
    python_inspection = inspect_operation(python_config, operation="mapping")
    python_result = run_operation(python_config, operation="mapping")
    assert python_inspection["spatial_shape"] == [3, 12]
    assert python_result["status"] == "completed"

    cli_payload = dict(python_payload, output="run_cosine_cli")
    cli_config = root / "spot/mapping_cli.json"
    cli_config.write_text(json.dumps(cli_payload))
    cli_env = dict(os.environ, PYTHONPATH=str(project / "src"), PYTHONDONTWRITEBYTECODE="1")
    completed = subprocess.run([sys.executable, "-m", "spatialmapkit", "inspect", str(cli_config)],
                               cwd=project, env=cli_env, capture_output=True, text=True, timeout=30)
    assert completed.returncode == 0, completed.stderr
    cli_inspection = json.loads(completed.stdout)
    assert cli_inspection["spatial_shape"] == [3, 12]
    completed = subprocess.run([sys.executable, "-m", "spatialmapkit", "run", str(cli_config)],
                               cwd=project, env=cli_env, capture_output=True, text=True, timeout=60)
    assert completed.returncode == 0, completed.stderr
    cli_result = json.loads(completed.stdout)
    assert cli_result["status"] == "completed"

    server = StdioServerParameters(
        command=sys.executable,
        args=["-m", "spatialmapkit", "serve-mcp", "--root", str(root)],
        env={"PYTHONPATH": str(project / "src"), "PYTHONDONTWRITEBYTECODE": "1"},
    )

    async def exercise_client():
        async with Client(server) as client:
            inspected = await client.call_tool("inspect_mapping", {"config_path": "spot/mapping.json"})
            mapped = await client.call_tool("run_mapping", {
                "config_path": "spot/mapping.json", "execute": True})
            status = await client.call_tool("get_run_status", {"run_directory": "spot/run_cosine"})
            return inspected, mapped, status

    inspected, mapped, status = asyncio.run(exercise_client())
    assert inspected.is_error is False
    assert inspected.structured_content["spatial_shape"] == [3, 12]
    assert mapped.is_error is False
    assert mapped.structured_content["status"] == "completed"
    assert mapped.structured_content["assignments"] == 3
    assert mapped.structured_content["truth_read"] is False
    assert status.is_error is False
    assert status.structured_content["state"] == "completed"
    assert status.structured_content["resource_usage.json"]["worker_exit_code"] == 0

    mapping = json.loads((root / "spot/run_cosine/mapping.json").read_text())
    assignments = mapping["assignments"]
    counts = {spot: sum(row["spatial_id"] == spot for row in assignments)
              for spot in ("spot:0", "spot:1", "spot:2")}
    assert counts == {"spot:0": 2, "spot:1": 0, "spot:2": 1}
    assert len({row["reference_id"] for row in assignments}) == 3
    python_mapping = json.loads((root / "spot/run_cosine_python/mapping.json").read_text())
    cli_mapping = json.loads((root / "spot/run_cosine_cli/mapping.json").read_text())
    assignment_pairs = [(row["spatial_id"], row["reference_id"]) for row in assignments]
    python_pairs = [(row["spatial_id"], row["reference_id"])
                    for row in python_mapping["assignments"]]
    cli_pairs = [(row["spatial_id"], row["reference_id"])
                 for row in cli_mapping["assignments"]]
    assert assignment_pairs == python_pairs == cli_pairs

    reference_atac = ad.read_h5ad(root / "spot/reference_atac.h5ad")
    transferred_atac = ad.read_h5ad(root / "spot/run_cosine/transferred_atac.h5ad")
    reference_rows = {cell_id: index for index, cell_id in enumerate(reference_atac.obs_names)}
    selected_ids = [row["reference_id"] for row in assignments]
    expected = reference_atac.X[[reference_rows[cell_id] for cell_id in selected_ids]].toarray()
    np.testing.assert_array_equal(transferred_atac.obs["reference_id"].tolist(), selected_ids)
    np.testing.assert_array_equal(transferred_atac.obs["spatial_id"].tolist(),
                                  [row["spatial_id"] for row in assignments])
    np.testing.assert_array_equal(transferred_atac.X.toarray(), expected)


def test_python_cli_mcp_share_validation_errors_and_mcp_root_confinement(tmp_path):
    import os
    import subprocess

    from spatialmapkit.api import inspect_operation
    from spatialmapkit.errors import ContractError

    root = tmp_path / "mcp-root"
    root.mkdir()
    bad_config = root / "bad.json"
    bad_config.write_text("{}")
    outside = tmp_path / "outside.json"
    outside.write_text("{}")

    with pytest.raises(ContractError) as python_error:
        inspect_operation(bad_config)
    expected_error = {"error_type": type(python_error.value).__name__,
                      "message": str(python_error.value)}

    project = Path(__file__).resolve().parents[1]
    cli_env = dict(os.environ, PYTHONPATH=str(project / "src"), PYTHONDONTWRITEBYTECODE="1")
    completed = subprocess.run(
        [sys.executable, "-m", "spatialmapkit", "inspect-operation", str(bad_config),
         "--operation", "mapping"], cwd=project, env=cli_env,
        capture_output=True, text=True, timeout=30)
    assert completed.returncode == 2
    assert json.loads(completed.stderr) == {
        "status": "failed", **expected_error}

    server = StdioServerParameters(
        command=sys.executable,
        args=["-m", "spatialmapkit", "serve-mcp", "--root", str(root)],
        env={"PYTHONPATH": str(project / "src"), "PYTHONDONTWRITEBYTECODE": "1"},
    )

    async def exercise_client():
        async with Client(server) as client:
            invalid = await client.call_tool("inspect_operation", {
                "config_path": "bad.json", "operation": "mapping"})
            relative_escape = await client.call_tool("inspect_operation", {
                "config_path": "../outside.json", "operation": "mapping"})
            absolute_escape = await client.call_tool("inspect_operation", {
                "config_path": str(outside), "operation": "mapping"})
            from spatialmapkit.examples import create_spot_example
            create_spot_example(root / "spot")
            mapping_config = root / "spot" / "mapping.json"
            mapping_payload = json.loads(mapping_config.read_text())
            mapping_payload["spatial"] = str(outside)
            mapping_config.write_text(json.dumps(mapping_payload))
            external_input = await client.call_tool("inspect_mapping", {
                "config_path": "spot/mapping.json"})
            return invalid, relative_escape, absolute_escape, external_input

    invalid, relative_escape, absolute_escape, external_input = asyncio.run(exercise_client())
    assert invalid.is_error is True
    assert json.loads(invalid.content[0].text) == expected_error
    for escaped in (relative_escape, absolute_escape):
        assert escaped.is_error is True
        assert json.loads(escaped.content[0].text) == {
            "error_type": "ContractError",
            "message": "path escapes configured MCP data root"}
    assert external_input.is_error is True
    assert json.loads(external_input.content[0].text) == {
        "error_type": "ContractError",
        "message": "path escapes configured MCP data root"}
