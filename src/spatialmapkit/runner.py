"""Run workers under an enforced wall-time and sampled process-tree RSS budget."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import psutil

from .errors import ResourceLimit
from .resources import Budget
from .workflow import inspect_run, write_json


def stop_tree(process):
    try:
        root = psutil.Process(process.pid)
        children = root.children(recursive=True)
        for child in reversed(children):
            try:
                child.kill()
            except psutil.NoSuchProcess:
                pass
        root.kill()
    except psutil.NoSuchProcess:
        pass
    process.wait()


def run_bounded(config_path, config):
    inspect_run(config)
    budget = Budget(**config.get("budget", {}))
    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[name] = str(budget.threads)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    started, peak = time.monotonic(), 0
    snapshot_path = Path(config["output"]).with_name(Path(config["output"]).name + ".submitted.json")
    write_json(snapshot_path, config)
    log_path = Path(config["output"]).with_name(Path(config["output"]).name + ".worker.log")
    with log_path.open("x", encoding="utf-8") as log:
        process = subprocess.Popen([sys.executable, "-m", "spatialmapkit.worker", str(snapshot_path)],
                                   env=env, stdout=log, stderr=subprocess.STDOUT)
    reason = None
    try:
        root = psutil.Process(process.pid)
        while process.poll() is None:
            rss = 0
            try:
                for item in [root] + root.children(recursive=True):
                    try:
                        rss += item.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
            except psutil.NoSuchProcess:
                pass
            peak = max(peak, rss)
            if rss > budget.memory_gib * 1024**3:
                reason = "process-tree RSS exceeded declared memory budget"
            elif time.monotonic() - started > budget.timeout_seconds:
                reason = "wall time exceeded declared timeout"
            if reason:
                stop_tree(process)
                break
            time.sleep(0.2)
    except BaseException:
        stop_tree(process)
        raise
    output = Path(config["output"])
    monitor = {"worker_exit_code": process.returncode, "sampled_peak_tree_rss_bytes": peak,
               "sample_interval_seconds": 0.2, "wall_seconds": time.monotonic() - started,
               "termination_reason": reason, "worker_log": str(log_path)}
    if output.is_dir():
        write_json(output / "resource_usage.json", monitor)
    if reason:
        raise ResourceLimit(reason)
    if process.returncode != 0:
        raise ResourceLimit(f"worker failed with exit code {process.returncode}; inspect retained failure output")
    return json.loads((output / "result.json").read_text(encoding="utf-8"))
