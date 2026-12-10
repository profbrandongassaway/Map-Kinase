"""CLI: configuration-driven generation or initial semantic suite."""
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from validation.runner import run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--config", type=Path)
    group.add_argument("--suite", choices=["initial"])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.suite:
        from validation.suite import run_suite
        return run_suite((args.output or ROOT / "validation_artifacts/initial").resolve())
    try:
        config = json.loads(args.config.read_text(encoding="utf-8"))
        config["_config_dir"] = str(args.config.resolve().parent)
        result = run(config, args.output)
        print(json.dumps(result, indent=2))
        return 0 if result["status"] == "COMPLETE" else 2
    except Exception as exc:
        print(f"HARNESS ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
