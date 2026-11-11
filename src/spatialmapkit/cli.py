import argparse
import json
from pathlib import Path
import sys

from . import __version__
from .errors import ContractError, ResourceLimit


def main(argv=None):
    parser = argparse.ArgumentParser(prog="spatialmapkit")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("methods", help="list actual implementation status")
    example = commands.add_parser("example", help="create tiny synthetic paired-modality example")
    example.add_argument("directory", type=Path)
    mcp = commands.add_parser("serve-mcp", help="stdio MCP tools confined to an explicit data root")
    mcp.add_argument("--root", type=Path, required=True)
    scale = commands.add_parser("benchmark-decoder", help="synthetic sparse decoder/IO scale acceptance, not biological accuracy")
    scale.add_argument("directory", type=Path)
    scale.add_argument("--spatial", type=int, default=10000)
    scale.add_argument("--reference", type=int, default=100000)
    scale.add_argument("--candidates", type=int, default=32)
    scale.add_argument("--features", type=int, default=50)
    for name in ("inspect", "run"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
    evaluate = commands.add_parser("evaluate", help="separate identity-truth evaluation")
    evaluate.add_argument("mapping", type=Path)
    evaluate.add_argument("--identity-truth", type=Path, required=True)
    evaluate.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "serve-mcp":
            from .mcp_server import serve
            serve(args.root)
            return 0
        elif args.command == "benchmark-decoder":
            from .scale_acceptance import run_scale_case
            result = run_scale_case(args.directory, n_spatial=args.spatial, n_reference=args.reference,
                                    candidates=args.candidates, features=args.features)
        elif args.command == "methods":
            from .registry import method_catalog
            result = method_catalog()
        elif args.command == "example":
            from .examples import create_example
            result = create_example(args.directory)
        elif args.command in {"inspect", "run"}:
            from .workflow import inspect_run, load_config
            config = load_config(args.config)
            if args.command == "inspect":
                result = inspect_run(config)
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config)
        else:
            from .evaluation import identity_metrics
            from .matching import MappingResult
            from .workflow import write_json
            payload = json.loads(args.mapping.read_text(encoding="utf-8"))
            pairs = payload["assignments"]
            mapping = MappingResult(tuple(p["spatial_id"] for p in pairs),
                tuple(p["reference_id"] for p in pairs), tuple(p["score"] for p in pairs),
                payload["task"], payload["provenance"])
            truth = json.loads(args.identity_truth.read_text(encoding="utf-8"))
            result = identity_metrics(mapping, truth)
            write_json(args.output, result)
        print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        return 0
    except (ContractError, ResourceLimit, OSError, ValueError, KeyError) as exc:
        print(json.dumps({"status": "failed", "error_type": type(exc).__name__, "message": str(exc)},
                         ensure_ascii=False), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
