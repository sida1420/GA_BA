"""Tune IGA by objective cost on paired synthetic cases, then evaluate held-out cases."""

import argparse
import csv
import json
import os
import random
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from statistics import mean

from iga_iba.algorithms import GA, IGA
from iga_iba.config import load_config, resolved_settings
from iga_iba.data import make_synthetic
from iga_iba.metrics import cell_jaccard

ROOT = Path(__file__).resolve().parents[1]
TRAIN = tuple(product((42, 123), (0, 2)))
VALIDATION = tuple(product((73, 314, 2026), (11, 19, 29)))
REFINE_TRAIN = tuple(product((42, 123, 73, 314, 2026), (11, 29)))
REFINE_VALIDATION = tuple(product((31, 91, 515, 777), (13, 23, 37)))
SEARCH_SEED = 67192


def configurations():
    rng = random.Random(SEARCH_SEED)
    candidates = {
        "ga": {},
        "current_iga": {},
        "higher_mutation": {"mutation_probability": 2.0 / 52},
        "higher_mutation_floor": {"mutation_floor_ratio": 0.65},
        "fixed_mutation": {"adaptive_mutation": False},
        "fixed_crossover": {"adaptive_crossover": False},
        "roulette": {"selection": "roulette"},
        "two_point": {"crossover": "two_point"},
    }
    for i in range(30):
        adapt_cross, adapt_mutation = [(True, True), (True, False), (False, True)][i % 3]
        crossover_knee = rng.choice([0.75, 0.875, 1.0])
        mutation_knee = rng.choice([0.75, 0.9, 1.0])
        candidates[f"sample_{i:02d}"] = {
            "population_size": rng.choice([24, 36, 50, 72, 96]),
            "selection": rng.choice(["tournament", "roulette"]),
            "tournament_size": rng.choice([2, 3, 5, 7]),
            "crossover": rng.choice(["one_point", "two_point"]),
            "crossover_probability": rng.choice([0.5, 0.65, 0.8, 0.95, 1.0]),
            "mutation_probability": rng.choice([0.5, 1, 1.5, 2, 3, 4]) / 52,
            "elite_count": rng.choice([0, 1, 2, 4]),
            "adaptive_crossover": adapt_cross,
            "adaptive_mutation": adapt_mutation,
            "crossover_floor_ratio": rng.choice([0.25, 0.5, 0.65, crossover_knee]),
            "crossover_at_mean_ratio": crossover_knee,
            "mutation_floor_ratio": rng.choice([0.25, 0.5, 0.65, mutation_knee]),
            "mutation_at_mean_ratio": mutation_knee,
        }
    return candidates


def refined_configurations():
    initial = configurations()
    candidates = {
        name: initial[name]
        for name in (
            "ga",
            "current_iga",
            "sample_06",
            "sample_05",
            "sample_17",
            "higher_mutation_floor",
            "fixed_crossover",
        )
    }
    anchor = candidates["sample_06"]
    candidates.update(
        {
            "adaptive_mutation_50": {
                "mutation_probability": 1.75 / 52,
                "mutation_floor_ratio": 0.7,
                "mutation_at_mean_ratio": 0.9,
                "adaptive_crossover": False,
            },
            "adaptive_both_50": {
                "mutation_probability": 1.75 / 52,
                "mutation_floor_ratio": 0.7,
                "mutation_at_mean_ratio": 0.9,
                "crossover_floor_ratio": 0.8,
                "crossover_at_mean_ratio": 0.95,
            },
            "anchor_population_50": {**anchor, "population_size": 50},
            "anchor_population_96": {**anchor, "population_size": 96},
            "anchor_tournament_5": {**anchor, "tournament_size": 5},
            "anchor_two_point": {**anchor, "crossover": "two_point"},
            "anchor_elite_2": {**anchor, "elite_count": 2},
            "anchor_mutation_2": {**anchor, "mutation_probability": 2 / 52},
        }
    )
    return candidates


def run(job):
    name, overrides, data_seed, optimizer_seed, budget = job
    data, truth = make_synthetic(seed=data_seed)
    config = load_config(ROOT / "configs/ga_iga_comparison.toml")
    method = "ga" if name == "ga" else "iga"
    settings = resolved_settings(config, data.values.shape, algorithm=method)
    settings.update(overrides, max_evaluations=budget)
    optimizer = GA(settings) if method == "ga" else IGA(settings)
    result = optimizer.optimize(data, seed=optimizer_seed)
    evaluations = result.metadata["evaluations"]
    if evaluations != budget:
        raise RuntimeError(
            f"{name} on dataset {data_seed}, seed {optimizer_seed} used {evaluations} "
            f"evaluations with a budget of {budget}"
        )
    return {
        "configuration": name,
        "dataset_seed": data_seed,
        "optimizer_seed": optimizer_seed,
        "evaluations": evaluations,
        "final_cost": result.metadata["best_score"]["cost"],
        "cell_jaccard": cell_jaccard(result.biclusters[0], truth),
    }


def evaluate(pool, candidates, names, cases, budget, path):
    jobs = [(name, candidates[name], *case, budget) for name, case in product(names, cases)]
    rows = []
    for i, row in enumerate(pool.map(run, jobs), start=1):
        rows.append(row)
        if i % len(cases) == 0:
            group = rows[-len(cases) :]
            print(
                f"{budget:5} {i:3}/{len(jobs)} {row['configuration']:>22} "
                f"mean cost {mean(record['final_cost'] for record in group):.6f}",
                flush=True,
            )
    with path.open("x", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return rows


def rank(rows):
    costs = {}
    for row in rows:
        costs.setdefault(row["configuration"], []).append(row["final_cost"])
    return sorted(costs, key=lambda name: (mean(costs[name]), name))


def write_json(path, payload):
    with path.open("x", encoding="utf-8") as file:
        json.dump(payload, file, indent=2)
        file.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", default=6, type=int)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    args.output.mkdir(exist_ok=False, parents=True)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    candidates = refined_configurations() if args.refine else configurations()
    train, validation = (REFINE_TRAIN, REFINE_VALIDATION) if args.refine else (TRAIN, VALIDATION)
    stages = [(3000, 3), (10000, 1)] if args.refine else [(2000, 8), (5000, 3), (10000, 1)]
    write_json(args.output / "configurations.json", candidates)
    references = ["ga", "current_iga"]
    names = list(candidates)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for budget, keep in stages:
            rows = evaluate(
                pool, candidates, names, train, budget, args.output / f"train_{budget}.csv"
            )
            finalists = [name for name in rank(rows) if name not in references][:keep]
            names = references + finalists
            print(f"Training at {budget} selected {finalists}", flush=True)
        winner = finalists[0]
        # Write the selected configuration before the held-out cases run.
        write_json(
            args.output / "selected.json",
            {"configuration": winner, "overrides": candidates[winner]},
        )
        evaluate(pool, candidates, names, validation, 10000, args.output / "holdout.csv")


if __name__ == "__main__":
    main()
