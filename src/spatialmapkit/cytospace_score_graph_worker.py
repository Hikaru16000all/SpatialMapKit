"""Worker entry point for supervised CytoSPACE score-graph generation."""
import json
from pathlib import Path
import sys

from .cytospace_producer import run_cytospace_producer
from .workflow import write_json


def main(config_path):
    config = json.loads(Path(config_path).read_text(encoding="utf-8"))
    try:
        run_cytospace_producer(config)
        return 0
    except Exception as exc:
        output = Path(config["output"])
        output.mkdir(parents=True, exist_ok=True)
        failure_path = output / "failure.json"
        if not failure_path.exists():
            write_json(failure_path, {"error_type": type(exc).__name__, "reason": str(exc)})
        raise


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1]))
