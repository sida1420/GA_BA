"""Tune IBA parameters on training matrices and evaluate a fixed choice on held-out matrices."""

import argparse
import random
from itertools import product
from pathlib import Path

from iga_iba.algorithms import BA, IBA
from iga_iba.config import load_config, resolved_settings
from iga_iba.data import make_synthetic
from iga_iba.metrics import cell_jaccard

if __package__:
    from .tuning import run_study
else:
    from tuning import run_study

ROOT = Path(__file__).resolve().parents[1]
TRAIN = tuple(product((42, 123, 73), (0, 2)))
VALIDATION = tuple(product((314, 2026, 91, 515), (11, 19, 29)))
SEARCH_SEED = 37821
STAGES = [(2000, 10), (5000, 3), (10000, 1)]


def configurations():
    candidates = {
        "ba": {},
        "current_iba": {},
        "mutation_only": {"inertia_schedule": "fixed"},
        "mutation_double": {"mutation_probability": 2 / 52},
        "mutation_triple": {"mutation_probability": 3 / 52},
        "local_search_bias": {"pulse_rate_max": 0.15},
        "local_mutation_double": {
            "pulse_rate_max": 0.15,
            "mutation_probability": 2 / 52,
            "alpha": 1.0,
        },
        "local_mutation_triple": {
            "pulse_rate_max": 0.15,
            "mutation_probability": 3 / 52,
            "alpha": 1.0,
        },
        "stable_loudness": {"alpha": 1.0, "loudness_initial": 1.0},
        "inertia_only": {"mutation_probability": 0.0},
    }
    rng = random.Random(SEARCH_SEED)
    for index in range(50):
        lower = rng.choice([0.0, 0.1, 0.25, 0.4, 0.65])
        candidates[f"sample_{index:02d}"] = {
            "population_size": rng.choice([24, 36, 50, 72, 96]),
            "frequency_min": rng.choice([0.0, 0.1, 0.25]),
            "frequency_max": rng.choice([0.5, 1.0, 2.0, 3.0, 4.0]),
            "velocity_limit": rng.choice([1.0, 3.0, 6.0, 10.0]),
            "loudness_initial": rng.choice([0.5, 0.7, 0.9, 1.0]),
            "pulse_rate_max": rng.choice([0.15, 0.35, 0.5, 0.75, 0.95]),
            "alpha": rng.choice([0.6, 0.8, 0.9, 0.97, 1.0]),
            "gamma": rng.choice([0.15, 0.5, 0.9, 2.0, 5.0]),
            "inertia_schedule": rng.choice(["fixed", "arctan_decay"]),
            "inertia_min": lower,
            "inertia_max": rng.choice([max(lower, 0.5), 0.75, 0.9, 1.0]),
            "mutation_probability": rng.choice([0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]) / 52,
        }
    return candidates


def run(job):
    name, overrides, dataset_seed, optimizer_seed, budget = job
    data, truth = make_synthetic(seed=dataset_seed)
    config = load_config(ROOT / "configs/ba_iba_comparison.toml")
    method = "ba" if name == "ba" else "iba"
    settings = resolved_settings(config, data.values.shape, algorithm=method)
    settings.update(overrides, max_evaluations=budget)
    optimizer = BA(settings) if method == "ba" else IBA(settings)
    result = optimizer.optimize(data, seed=optimizer_seed)
    evaluations = result.metadata["evaluations"]
    if evaluations != budget:
        raise RuntimeError(
            f"{name} on dataset {dataset_seed}, seed {optimizer_seed} used {evaluations} "
            f"evaluations with a budget of {budget}"
        )
    return {
        "configuration": name,
        "dataset_seed": dataset_seed,
        "optimizer_seed": optimizer_seed,
        "evaluations": evaluations,
        "final_cost": result.metadata["best_score"]["cost"],
        "cell_jaccard": cell_jaccard(result.biclusters[0], truth),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", default=6, type=int)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    run_study(
        candidates=configurations(),
        references=["ba", "current_iba"],
        train=TRAIN,
        validation=VALIDATION,
        stages=STAGES,
        run_trial=run,
        output=args.output,
        workers=args.workers,
    )


if __name__ == "__main__":
    main()
