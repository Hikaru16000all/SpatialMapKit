import json
from pathlib import Path
import sys

from .runner import run_bounded
from .workflow import load_config, write_json


def work(root):
    root = Path(root).resolve()
    try:
        result = run_bounded(root / "config.json", load_config(root / "config.json"))
        outcome = {"state": "completed", "result": result}
    except Exception as exc:
        outcome = {"state": "failed", "error_type": type(exc).__name__, "reason": str(exc)}
    write_json(root / "outcome.json", outcome)
    return 0 if outcome["state"] == "completed" else 2


if __name__ == "__main__":
    raise SystemExit(work(sys.argv[1]))
