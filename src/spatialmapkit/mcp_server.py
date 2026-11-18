"""Small stdio MCP server: structured tools confined to an explicit data root."""
import json
from pathlib import Path
import sys

from . import __version__
from .errors import ContractError
from .registry import dataset_catalog, method_catalog, platform_catalog, task_catalog
from .workflow import inspect_run, load_config
from .operations import OPERATIONS, operation_api, declared_paths

PROTOCOL = "2025-06-18"


def tools():
    object_output = {"type": "object", "additionalProperties": True}
    path_schema = {"type": "object", "properties": {"config_path": {"type": "string"}},
                   "required": ["config_path"], "additionalProperties": False}
    tools_list = [
        {"name": "python_interface", "description": "Use spatialmapkit.api.inspect_operation, run_operation and submit_operation for the same registered operations available through CLI and MCP.",
         "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False}},
        {"name": "list_datasets", "description": "List existing data assets, known uses and evidence limitations; performs no download or file scan.",
         "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False}},
        {"name": "list_tasks", "description": "List supported mapping task contracts, prediction truth boundaries and evaluation evidence requirements.",
         "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False}},
        {"name": "list_methods", "description": "List method task compatibility, pinned dependencies, measured resource evidence and scientific validation limits. Resource profiles describe specific runs, not generic guarantees; no universal best method is claimed.",
         "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False}},
        {"name": "list_platforms", "description": "List audited platform export versions, supported input layers, evidence scope and qualification gaps. A declared export version alone does not establish reader compatibility.",
         "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False}},
        {"name": "inspect_mapping", "description": "Read a truth-free config and estimate memory/disk needs without running mapping.", "inputSchema": path_schema},
        {"name": "run_mapping", "description": "Execute an explicitly authorized config within declared budgets and this server's root. Produces new output files.",
         "inputSchema": {"type": "object", "properties": {"config_path": {"type": "string"}, "execute": {"type": "boolean", "const": True}},
                         "required": ["config_path", "execute"], "additionalProperties": False}},
        {"name": "get_run_status", "description": "Read bounded supervisor/completion/failure metadata of a run inside the configured root.",
         "inputSchema": {"type": "object", "properties": {"run_directory": {"type": "string"}},
                         "required": ["run_directory"], "additionalProperties": False}},
        {"name": "submit_mapping", "description": "Submit an explicitly authorized mapping as a detached supervised job inside the root.",
         "inputSchema": {"type": "object", "properties": {"config_path": {"type": "string"},
             "job_directory": {"type": "string"}, "execute": {"type": "boolean", "const": True}},
             "required": ["config_path", "job_directory", "execute"], "additionalProperties": False}},
        {"name": "get_job_status", "description": "Query detached job outcome and verify any live process by PID, creation time and command.",
         "inputSchema": {"type": "object", "properties": {"job_directory": {"type": "string"}},
             "required": ["job_directory"], "additionalProperties": False}},
        {"name": "inspect_operation", "description": "Inspect a registered mapping, platform, reconstruction, segmentation, LabelMe annotation preparation, explicit feature-link, frozen spot RNA feature-split preparation, truth-separated spatial feature holdout, frozen RNA-only spatial subquery with separate evaluator modality, paired 10x RNA/protein holdout preparation, post-assignment paired measurement transfer, seeded random unique-assignment control, complete uniform-injection and conditional-permutation null evaluation, frozen-grid spatial protein-pattern evaluator, paired-reference cohort, paired 10x RNA+ATAC reference, evaluator-only spatial ATAC truth, DBiTplus RNA/CellScape mxIF spot-capacity preparation, paired-assay control, truth-free benchmark campaign or separate evaluator config without running it.",
         "inputSchema": {"type": "object", "properties": {"config_path": {"type": "string"},
             "operation": {"type": "string", "enum": list(OPERATIONS)}},
             "required": ["config_path", "operation"], "additionalProperties": False}},
        {"name": "submit_operation", "description": "Submit an explicitly authorized registered operation under declared budgets. paired_assay_holdout_prepare creates a frozen 10x RNA/protein cell split, keeps measured query protein evaluator-only, and can require an exact Xenium barcode/centroid table. spot_rna_holdout_prepare writes the matching RNA inputs, paired held-out reference RNA and evaluator-only spatial RNA from one frozen feature split. spatial_feature_holdout_prepare keeps evaluator-only features out of mapping inputs. paired_spatial_subquery_prepare selects only frozen query IDs, writes RNA as the mapping input and writes measured protein to a separate evaluator-only H5AD after exact source checks. paired_assignment_transfer reuses a completed cell_unique mapping.json to transfer exact paired reference rows without rerunning mapping or reading evaluator truth. random_unique_control draws a seeded uniform one-to-one reference injection and transfers original paired measurements without reading evaluator truth. random_null_evaluation evaluates a completed transfer against a full-pool uniform injection and a separate conditional permutation; it freezes assignments before reading evaluator truth, preserves spot capacities and writes replicate scores without prediction H5ADs. spatial_protein_pattern_evaluation separately reads declared evaluator protein after predictions are fixed, applies the frozen grid and per-cell CLR, and reports per-target spatial-pattern metrics. paired_cohort_prepare combines ordered source libraries on declared feature IDs and sample-namespaces every barcode; paired_cohort_audit compares saved values and axes back to every source. These IDs represent algorithmic choices, not true cross-sample identities. dbitplus_prepare keeps cell-type proportions evaluator-only. multiome_reference_prepare preserves paired 10x RNA+Peaks. spatial_atac_truth_prepare keeps fragments evaluator-only. feature_link_prepare uses exact declared links. benchmark_run never reads truth; benchmark_evaluation is separate. No arbitrary shell access.",
         "inputSchema": {"type": "object", "properties": {"config_path": {"type": "string"},
             "operation": {"type": "string", "enum": list(OPERATIONS)}, "job_directory": {"type": "string"},
             "execute": {"type": "boolean", "const": True}},
             "required": ["config_path", "operation", "job_directory", "execute"], "additionalProperties": False}},
    ]
    for tool in tools_list:
        tool["outputSchema"] = object_output
    return tools_list


class MappingTools:
    def __init__(self, root):
        self.root = Path(root).resolve(strict=True)
        if not self.root.is_dir():
            raise ContractError("MCP root must be an existing directory")

    def confined(self, path):
        if not isinstance(path, str) or not path:
            raise ContractError("nonempty path required")
        resolved = (self.root / path).resolve()
        if not resolved.is_relative_to(self.root):
            raise ContractError("path escapes configured MCP data root")
        return resolved

    def call(self, name, arguments):
        if not isinstance(arguments, dict):
            raise ContractError("tool arguments must be an object")
        declarations = {item["name"]: item["inputSchema"] for item in tools()}
        if name not in declarations:
            raise ContractError("unknown tool")
        schema = declarations[name]
        if set(arguments) - set(schema["properties"]) or set(schema.get("required", [])) - set(arguments):
            raise ContractError("tool arguments do not match declared schema")
        if name == "list_methods":
            return method_catalog()
        if name == "list_tasks":
            return task_catalog()
        if name == "list_datasets":
            return dataset_catalog()
        if name == "list_platforms":
            return platform_catalog()
        if name == "python_interface":
            return {
                "module": "spatialmapkit.api",
                "functions": {
                    "inspect_operation": "inspect_operation(config_path, operation='mapping')",
                    "run_operation": "run_operation(config_path, operation='mapping')",
                    "submit_operation": "submit_operation(config_path, job_directory, operation='mapping')",
                },
                "registered_operations": list(OPERATIONS),
            }
        if name == "get_job_status":
            from .jobs import job_status
            directory = self.confined(arguments["job_directory"])
            for filename in ("job.json", "outcome.json", "cancelled.json"):
                self.confined(str(directory / filename))
            return job_status(directory)
        if name == "get_run_status":
            directory = self.confined(arguments["run_directory"])
            report = {"run_directory": str(directory), "state": "not_started_or_unknown"}
            for filename in ("result.json", "failure.json", "resource_usage.json", "visual_review.json"):
                path = self.confined(str(directory / filename))
                if path.is_file():
                    if path.stat().st_size > 1024**2:
                        raise ContractError("run metadata exceeds response size limit")
                    report[filename] = json.loads(path.read_text(encoding="utf-8"))
            usage = report.get("resource_usage.json", {})
            if not usage:
                supervisor = self.confined(str(directory.with_name(directory.name + ".supervisor.json")))
                if supervisor.is_file():
                    usage = json.loads(supervisor.read_text(encoding="utf-8"))
                    report["resource_usage.json"] = usage
            if "failure.json" in report or usage.get("termination_reason") or usage.get("worker_exit_code", 0) != 0:
                report["state"] = "failed"
            elif "result.json" in report and usage.get("worker_exit_code") == 0:
                report["state"] = "completed"
            elif "result.json" in report:
                report["state"] = "worker_completed_supervisor_unverified"
            return report
        path = self.confined(arguments["config_path"])
        kind = arguments["operation"] if name in {"inspect_operation", "submit_operation"} else "mapping"
        loader, inspector, worker_module = operation_api(kind)
        config = loader(path)
        for value in declared_paths(kind, config):
            self.confined(value)
        if name in {"inspect_mapping", "inspect_operation"}:
            return inspector(config)
        if arguments["execute"] is not True:
            raise ContractError("run_mapping requires explicit execute=true")
        if name in {"submit_mapping", "submit_operation"}:
            from .jobs import submit_job
            return submit_job(path, self.confined(arguments["job_directory"]), config=config, operation=kind)
        from .runner import run_bounded
        return run_bounded(path, config)


def serve(root, *, source=None, sink=None):
    """Newline-delimited JSON-RPC over stdio; protocol responses only on stdout."""
    source = sys.stdin if source is None else source
    sink = sys.stdout if sink is None else sink
    if source is sys.stdin and hasattr(source, "reconfigure"):
        source.reconfigure(encoding="utf-8")
    if sink is sys.stdout and hasattr(sink, "reconfigure"):
        sink.reconfigure(encoding="utf-8")
    api = MappingTools(root)
    initialized = False
    for line in source:
        request = None
        try:
            if len(line) > 1024**2:
                raise ContractError("request exceeds one MiB")
            request = json.loads(line)
            if not isinstance(request, dict) or request.get("jsonrpc") != "2.0":
                raise ContractError("JSON-RPC 2.0 object required")
            method = request.get("method")
            if "id" not in request:
                # Notifications require no response.
                continue
            if method == "initialize":
                requested = request.get("params", {}).get("protocolVersion")
                initialized = True
                result = {"protocolVersion": PROTOCOL, "capabilities": {"tools": {"listChanged": False}},
                          "serverInfo": {"name": "spatialmapkit", "version": __version__},
                          "instructions": "All operation configs and declared paths must remain inside the configured root. Benchmark runs and evaluator campaigns are separate registered jobs; spatial_atac_truth_prepare is evaluator-only and its output must never be passed to mapping. spot_rna_holdout_prepare binds matching, transferred and observed feature axes to one split while keeping held-out spatial RNA evaluator-only. spatial_feature_holdout_prepare keeps evaluator-only feature measurements separate from mapping inputs. dbitplus_prepare places CellScape mxIF cell-type labels in evaluator_only/ while exposing only count-derived capacities to mapping. The legacy codex_cells config key remains accepted; new configs may use registered_cells. benchmark_evaluation reads evaluator truth. Query detached job status to verify completion. Native training may require long tool-call timeouts."}
            elif not initialized:
                raise ContractError("initialize must precede tool use")
            elif method == "ping":
                result = {}
            elif method == "tools/list":
                result = {"tools": tools()}
            elif method == "tools/call":
                params = request.get("params", {})
                try:
                    value = api.call(params.get("name"), params.get("arguments", {}))
                    result = {"content": [{"type": "text", "text": json.dumps(value, ensure_ascii=False, allow_nan=False)}],
                              "structuredContent": value, "isError": False}
                except Exception as exc:
                    result = {"content": [{"type": "text", "text": json.dumps({"error_type": type(exc).__name__, "message": str(exc)})}], "isError": True}
            else:
                response = {"jsonrpc": "2.0", "id": request["id"], "error": {"code": -32601, "message": "Method not found"}}
                sink.write(json.dumps(response) + "\n")
                sink.flush()
                continue
            response = {"jsonrpc": "2.0", "id": request["id"], "result": result}
        except Exception as exc:
            response = {"jsonrpc": "2.0", "id": request.get("id") if isinstance(request, dict) else None,
                        "error": {"code": -32600, "message": str(exc)}}
        sink.write(json.dumps(response, ensure_ascii=False, allow_nan=False) + "\n")
        sink.flush()
