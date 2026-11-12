"""Worker entry point for a separately supervised benchmark evaluator."""
import json
from pathlib import Path
import sys

from .benchmark_ops import run_benchmark_operation
from .workflow import write_json


def main(config_path):
    config = json.loads(Path(config_path).read_text(encoding="utf-8"))
    try:
        run_benchmark_operation(config, "benchmark_evaluation")
        return 0
    except Exception as exc:
        output = Path(config["output"])
        output.mkdir(parents=True, exist_ok=True)
        write_json(output / "failure.json", {"error_type": type(exc).__name__, "reason": str(exc)})
        raise


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1]))
