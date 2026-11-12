"""Command-line orchestration for running experiments and regenerating reports."""

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from .experiments import run_experiment
from .results import read_json


def main(argv: Sequence[str] | None = None) -> int:
    """Run a baseline experiment or regenerate its report without optimization."""
    parser = argparse.ArgumentParser(prog="python -m iga_iba")
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser(
        "run", help="Run configured optimizers and create their visual report"
    )
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--output", type=Path)
    visualize = commands.add_parser(
        "visualize", help="Regenerate visualizations from saved results"
    )
    visualize.add_argument("--results", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        directory = (
            run_experiment(args.config, output_dir=args.output)
            if args.command == "run"
            else args.results
        )
        from .report import render_report

        report = render_report(directory)
        manifest = read_json(Path(directory) / "manifest.json")
        successes = sum(entry["status"] == "success" for entry in manifest["runs"])
        print(f"{successes}/{len(manifest['runs'])} successful runs. Report: {report}")
        return 0 if successes else 1
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 2
