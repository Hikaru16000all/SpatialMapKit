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
            return listed, response

    listed, response = asyncio.run(exercise_client())
    names = {tool.name for tool in listed.tools}
    assert {"list_methods", "inspect_operation", "submit_operation"} <= names
    assert all(tool.output_schema == {"type": "object", "additionalProperties": True}
               for tool in listed.tools)
    assert response.is_error is False
    payload = json.loads(response.content[0].text)
    assert response.structured_content == payload
    assert {method["id"] for method in payload["methods"]} >= {"pearson", "cosine", "tangram"}
