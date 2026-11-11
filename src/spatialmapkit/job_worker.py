import json
from pathlib import Path
import sys

from .runner import run_bounded
from .workflow import load_config, write_json


def work(root):
    root = Path(root).resolve()
    try:
        from .operations import operation_api
        declaration = root / "operation.json"
        kind = json.loads(declaration.read_text(encoding="utf-8"))["operation"] if declaration.is_file() else "mapping"
        loader, inspector, worker_module = operation_api(kind)
        config = loader(root / "config.json")
        result = run_bounded(root / "config.json", config, worker_module=worker_module, inspection=inspector(config))
        outcome = {"state": "completed", "result": result}
    except Exception as exc:
        outcome = {"state": "failed", "error_type": type(exc).__name__, "reason": str(exc)}
    write_json(root / "outcome.json", outcome)
    return 0 if outcome["state"] == "completed" else 2


if __name__ == "__main__":
    raise SystemExit(work(sys.argv[1]))
