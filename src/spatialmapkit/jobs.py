"""Detached supervised jobs with live process-identity verification."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import psutil

from .errors import ContractError
from .workflow import inspect_run, load_config, write_json


def submit_job(config_path, job_directory, *, config=None, operation="mapping"):
    from .operations import operation_api
    loader, inspector, _ = operation_api(operation)
    config = loader(config_path) if config is None else config
    inspector(config)
    root = Path(job_directory).resolve()
    if root.exists():
        raise ContractError("job directory already exists")
    root.mkdir(parents=True)
    write_json(root / "config.json", config)
    write_json(root / "operation.json", {"operation": operation})
    environment = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    source_root = str(Path(__file__).resolve().parents[1])
    environment["PYTHONPATH"] = os.pathsep.join(
        part for part in (source_root, environment.get("PYTHONPATH", "")) if part)
    options = {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW} if os.name == "nt" else {"start_new_session": True}
    with (root / "supervisor.log").open("x", encoding="utf-8") as log:
        process = subprocess.Popen([sys.executable, "-m", "spatialmapkit.job_worker", str(root)],
            stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, env=environment, **options)
    try:
        created = psutil.Process(process.pid).create_time()
    except psutil.NoSuchProcess:
        created = None
    metadata = {"pid": process.pid, "process_create_time": created, "job_directory": str(root),
                "output_directory": config["output"], "submitted_unix_time": time.time(), "operation": operation}
    write_json(root / "job.json", metadata)
    return {"state": "submitted", "job_directory": str(root), "pid": process.pid,
            "claim": "submission is not successful mapping; query job status"}


def verified_process(root, metadata):
    if metadata.get("process_create_time") is None:
        return None
    try:
        process = psutil.Process(metadata["pid"])
        if abs(process.create_time() - metadata["process_create_time"]) > 0.001:
            return None
        command = process.cmdline()
        if "spatialmapkit.job_worker" not in command or str(root) not in command:
            return None
        if process.status() == psutil.STATUS_ZOMBIE:
            return None
        return process
    except (psutil.NoSuchProcess, psutil.AccessDenied):
        return None


def job_status(job_directory):
    root = Path(job_directory).resolve()
    metadata = json.loads((root / "job.json").read_text(encoding="utf-8"))
    process = verified_process(root, metadata)
    outcome = root / "outcome.json"
    if outcome.is_file():
        result = json.loads(outcome.read_text(encoding="utf-8"))
        return dict(result, process_live_verified=process is not None, job_directory=str(root))
    if process is not None:
        return {"state": "running", "process_live_verified": True, "pid": process.pid, "job_directory": str(root)}
    if (root / "cancelled.json").is_file():
        return {"state": "cancelled", "process_live_verified": False, "job_directory": str(root)}
    return {"state": "stopped_without_outcome", "process_live_verified": False,
            "job_directory": str(root), "claim": "process handle is absent; partial outputs do not establish success"}


def cancel_job(job_directory):
    root = Path(job_directory).resolve()
    metadata = json.loads((root / "job.json").read_text(encoding="utf-8"))
    process = verified_process(root, metadata)
    if process is None:
        return job_status(root)
    children = process.children(recursive=True)
    for child in reversed(children):
        try:
            child.kill()
        except psutil.NoSuchProcess:
            pass
    try:
        process.kill()
    except psutil.NoSuchProcess:
        pass
    psutil.wait_procs(children + [process], timeout=5)
    write_json(root / "cancelled.json", {"cancelled_unix_time": time.time(), "verified_pid": metadata["pid"]})
    return job_status(root)
