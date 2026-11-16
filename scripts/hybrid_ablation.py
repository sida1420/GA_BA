"""Compare the tuned hybrid with its genetic phase switched off."""

import argparse
import csv
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

import numpy as np

from iga_iba.algorithms import hybrid
from iga_iba.algorithms.base import SearchContext
from iga_iba.config import load_config
from iga_iba.experiments import run_experiment
from iga_iba.results import load_experiment

ROOT = Path(__file__).resolve().parents[1]
DATASETS = (607, 809, 1213, 1619)
SEEDS = [11, 19, 29]
ARMS = ("hybrid", "iba_only")
PHASES = ("initialization", "iba", "iga")


def ablation_configs(budget):
    config = load_config(ROOT / "configs/hybrid_tuned.toml")
    search = config["search"]
    size = search["population_size"]
    if budget < size:
        raise ValueError("Budget must cover initialization")
    search["max_evaluations"] = budget
    search["max_generations"] = max(search["max_generations"], math.ceil((budget - size) / size))
    config["experiment"]["seeds"] = SEEDS.copy()
    control = deepcopy(config)
    control["hybrid"]["iga_enabled"] = False
    return config, control


class DiagnosticContext(SearchContext):
    """Count already evaluated masks, attributing each batch at its phase checkpoint."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.seen = set()
        self.batch_size = self.batch_duplicates = self.batch_improvements = 0
        self.batch_gain = 0.0
        self.stats = {
            phase: {"evaluations": 0, "duplicates": 0, "improvements": 0, "cost_gain": 0.0}
            for phase in PHASES
        }

    def evaluate(self, mask):
        previous = self.best_score
        candidate, score = super().evaluate(mask)
        key = np.packbits(candidate).tobytes()
        self.batch_size += 1
        self.batch_duplicates += key in self.seen
        self.seen.add(key)
        if previous is not self.best_score:
            self.batch_improvements += 1
            if previous is not None:
                self.batch_gain += previous.cost - self.best_score.cost
        return candidate, score

    def checkpoint(self, population, *, phase=None, cycle=None):
        super().checkpoint(population, phase=phase, cycle=cycle)
        stats = self.stats[PHASES[phase]]
        stats["evaluations"] += self.batch_size
        stats["duplicates"] += self.batch_duplicates
        stats["improvements"] += self.batch_improvements
        stats["cost_gain"] += self.batch_gain
        self.batch_size = self.batch_duplicates = self.batch_improvements = 0
        self.batch_gain = 0.0

    def result(self, **kwargs):
        if {phase: row["evaluations"] for phase, row in self.stats.items()} != kwargs[
            "phase_evaluations"
        ]:
            raise RuntimeError("Diagnostic counts disagree with phase allocation")
        result = super().result(**kwargs, phase_diagnostics=self.stats)
        if (
            len(self.seen) + sum(row["duplicates"] for row in self.stats.values())
            != self.evaluations
        ):
            raise RuntimeError("Unique and repeated masks disagree with evaluation count")
        return result


def run_arm(job, *, context_type=DiagnosticContext):
    directory, label, config = job
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{label}.toml"
    lines = []
    for section, values in config.items():
        lines.append(f"[{section}]")
        lines.extend(
            f"{key} = {json.dumps(value, ensure_ascii=False)}" for key, value in values.items()
        )
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
    with patch.object(hybrid, "SearchContext", context_type):
        output = run_experiment(path, output_dir=directory / label)
    _, runs, _ = load_experiment(output)
    if len(runs) != len(config["experiment"]["seeds"]) or any(
        run.metadata["evaluations"] != config["search"]["max_evaluations"] for run in runs
    ):
        raise RuntimeError(f"Incomplete ablation arm {output}")
    print(output, flush=True)
    return output


def collect(root, directories):
    rows = []
    for directory in directories:
        _, runs, _ = load_experiment(directory)
        for run in runs:
            meta = run.metadata
            score = meta["best_score"]
            row = {
                "dataset": meta["dataset_id"],
                "arm": directory.name,
                "seed": meta["seed"],
                "evaluations": meta["evaluations"],
                "cost": score["cost"],
                "mean_correlation": score["mean_correlation"],
                "genes": score["gene_count"],
                "conditions": score["condition_count"],
                "elapsed_seconds": meta["elapsed_seconds"],
                "cell_jaccard": meta["metrics"]["cell_jaccard"]["value"],
            }
            for phase, metrics in meta["phase_diagnostics"].items():
                row.update({f"{phase}_{key}": value for key, value in metrics.items()})
            rows.append(row)
    pairs = {}
    for row in rows:
        key = row["dataset"], row["seed"]
        assert row["arm"] not in pairs.setdefault(key, {})
        pairs[key][row["arm"]] = row
    if any(set(arms) != set(ARMS) for arms in pairs.values()):
        raise RuntimeError("A pair lacks a matching run")
    with (root / "summary.csv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--budget", type=int, default=10000)
    parser.add_argument(
        "--csv", type=Path, help="Use a real expression matrix instead of synthetic cases"
    )
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    try:
        configs = ablation_configs(args.budget)
    except ValueError as error:
        parser.error(str(error))
    if args.workers < 1:
        parser.error("--workers must be positive")
    args.output.mkdir(parents=True, exist_ok=False)
    jobs = []
    for dataset_seed in [None] if args.csv else DATASETS:
        for label, template in zip(ARMS, configs, strict=True):
            config = deepcopy(template)
            if args.csv:
                config["data"].update(source="csv", path=args.csv.resolve().as_posix())
                directory = args.output / args.csv.stem
            else:
                config["data"]["synthetic_seed"] = dataset_seed
                directory = args.output / str(dataset_seed)
            jobs.append((directory, label, config))
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        directories = list(pool.map(run_arm, jobs))
    collect(args.output, directories)


if __name__ == "__main__":
    main()
