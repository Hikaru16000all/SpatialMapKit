import io
import json

import pytest

from spatialmapkit.errors import ContractError
from spatialmapkit.mcp_server import MappingTools, serve


def test_protocol_handshake_and_tools(tmp_path):
    requests = [
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18"}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        {"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
        {"jsonrpc": "2.0", "id": 3, "method": "tools/call", "params": {"name": "list_methods", "arguments": {}}},
        {"jsonrpc": "2.0", "id": 4, "method": "tools/call", "params": {"name": "get_run_status", "arguments": {"run_directory": "../outside"}}},
    ]
    output = io.StringIO()
    serve(tmp_path, source=io.StringIO("\n".join(map(json.dumps, requests))), sink=output)
    responses = [json.loads(line) for line in output.getvalue().splitlines()]
    assert len(responses) == 4
    assert responses[0]["result"]["serverInfo"]["name"] == "spatialmapkit"
    assert {tool["name"] for tool in responses[1]["result"]["tools"]} == {
        "list_datasets", "list_tasks", "list_methods", "inspect_mapping", "run_mapping",
        "get_run_status", "submit_mapping", "get_job_status", "inspect_operation", "submit_operation"}
    assert all(tool["outputSchema"] == {"type": "object", "additionalProperties": True}
               for tool in responses[1]["result"]["tools"])
    assert responses[2]["result"]["isError"] is False
    methods = json.loads(responses[2]["result"]["content"][0]["text"])
    assert responses[2]["result"]["structuredContent"] == methods
    assert responses[3]["result"]["isError"] is True
    assert "escapes" in responses[3]["result"]["content"][0]["text"]


def test_mcp_rejects_path_escape_and_unknown_arguments(tmp_path):
    api = MappingTools(tmp_path)
    with pytest.raises(ContractError, match="escapes"):
        api.confined("../outside")
    with pytest.raises(ContractError, match="schema"):
        api.call("list_methods", {"shell": "anything"})


def test_result_alone_is_not_supervisor_verified_success(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    (run / "result.json").write_text('{"status":"completed"}')
    api = MappingTools(tmp_path)
    assert api.call("get_run_status", {"run_directory": "run"})["state"] == "worker_completed_supervisor_unverified"
    (run / "resource_usage.json").write_text('{"worker_exit_code":0,"termination_reason":null}')
    assert api.call("get_run_status", {"run_directory": "run"})["state"] == "completed"
    (run / "visual_review.json").write_text('{"decision":"failed","review_type":"qualitative_visual","accuracy_estimate":null}')
    reviewed = api.call("get_run_status", {"run_directory": "run"})
    assert reviewed["state"] == "completed"
    assert reviewed["visual_review.json"]["decision"] == "failed"
