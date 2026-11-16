"""Jointly tune paper-guided hybrid parameters; freeze selection before fresh holdout."""

import argparse
import json
import os
import random
from itertools import product
from pathlib import Path

from iga_iba.algorithms import IBA, IGA, HybridIGAIBA
from iga_iba.config import load_config, resolved_settings
from iga_iba.data import make_synthetic
from iga_iba.metrics import cell_jaccard

if __package__:
    from .tuning import run_study
else:
    from tuning import run_study

ROOT = Path(__file__).resolve().parents[1]
TRAIN = tuple(product((42, 123, 73), (0, 2)))
VALIDATION = tuple(product((607, 809, 1213, 1619), (11, 19, 29)))
REFERENCES = ["current_hybrid", "tuned_iga", "tuned_iba"]
SEARCH_SEED = 851907
FINAL_BUDGET = 10000
STAGES = [(2000, 20), (5000, 5), (10000, 1)]
SPACE = {
    "search": {
        "population_size": [16, 24, 36, 50, 72, 96, 128],
        "max_generations": [64, 128, 256, 500, 1000],
    },
    "iga": {
        "elite_count": [0, 1, 2, 4, 8],
        "crossover_probability": [0.1, 0.3, 0.5, 0.7, 0.8, 0.95, 1.0],
        "mutation_probability": [0.01, 0.025, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0],
        "crossover_at_mean_ratio": [0.1, 0.25, 0.5, 0.75, 0.875, 0.95],
        "mutation_at_mean_ratio": [0.1, 0.25, 0.5, 0.75, 0.95],
    },
    "iba": {
        "frequency_min": [0.0, 0.05, 0.1, 0.25],
        "frequency_max": [0.5, 1.0, 2.0, 4.0],
        "velocity_limit": [0.25, 0.5, 1.0, 3.0, 6.0, 10.0],
        "loudness_initial": [0.3, 0.5, 0.7, 0.9, 1.0],
        "pulse_rate_max": [0.1, 0.25, 0.35, 0.5, 0.75, 1.0],
        "alpha": [0.6, 0.8, 0.9, 0.97, 1.0],
        "gamma": [0.05, 0.15, 0.5, 0.9, 2.0, 5.0],
        "inertia_min": [0.0, 0.1, 0.25, 0.4, 0.65],
        "inertia_max": [0.5, 0.75, 0.9, 1.0],
        "mutation_probability": [
            0.0,
            0.25 / 52,
            0.5 / 52,
            1 / 52,
            2 / 52,
            3 / 52,
            5 / 52,
            8 / 52,
            0.3,
        ],
    },
}


def settings_for(name, overrides, *, budget):
    """Resolve a candidate's common settings once into both phase dictionaries."""
    if name in ("tuned_iga", "tuned_iba"):
        method = name.removeprefix("tuned_")
        config = load_config(ROOT / f"configs/{method}_tuned.toml")
    else:
        method = "hybrid"
        config = load_config(ROOT / "configs/hybrid_comparison.toml")
        for section, changes in overrides.items():
            if section not in SPACE or set(changes) - set(SPACE[section]):
                raise ValueError("Unknown hybrid tuning parameter")
            config[section].update(changes)
    config["search"]["max_evaluations"] = budget
    return resolved_settings(config, (40, 12), algorithm=method)


def _constrain(overrides):
    """Keep a fixed valid horizon through every fidelity stage, including full budget."""
    candidate = {section: dict(values) for section, values in overrides.items()}
    base = settings_for("current_hybrid", {}, budget=FINAL_BUDGET)
    size = candidate.get("search", {}).get("population_size", base["population_size"])
    elites = candidate.get("iga", {}).get("elite_count", base["iga"]["elite_count"])
    cost = 2 * size - elites
    required = (FINAL_BUDGET - size + cost - 1) // cost
    search = candidate.setdefault("search", {})
    horizon = search.get("max_generations", base["max_generations"])
    if horizon < required:
        search["max_generations"] = next(
            v for v in SPACE["search"]["max_generations"] if v >= required
        )
    bat = candidate.get("iba", {})
    lower = bat.get("inertia_min", base["iba"]["inertia_min"])
    upper = bat.get("inertia_max", base["iba"]["inertia_max"])
    if lower > upper:
        bat["inertia_max"] = lower
    return {section: values for section, values in candidate.items() if values}


def configurations():
    """Low/high controls and balanced marginal levels in 128 deterministic joint samples."""
    candidates = {name: {} for name in REFERENCES}
    seen = {json.dumps(settings_for("current_hybrid", {}, budget=FINAL_BUDGET), sort_keys=True)}

    def add(name, overrides):
        overrides = _constrain(overrides)
        identity = json.dumps(settings_for(name, overrides, budget=FINAL_BUDGET), sort_keys=True)
        if identity not in seen:
            seen.add(identity)
            candidates[name] = overrides

    for section, keys in SPACE.items():
        for key, levels in keys.items():
            for suffix, value in (("low", levels[0]), ("high", levels[-1])):
                add(f"control_{section}_{key}_{suffix}", {section: {key: value}})
    rng = random.Random(SEARCH_SEED)
    levels = {}
    for section, keys in SPACE.items():
        for key, values in keys.items():
            column = [values[i % len(values)] for i in range(128)]
            rng.shuffle(column)
            levels[section, key] = column
    for index in range(128):
        add(
            f"joint_{index:03d}",
            {
                section: {key: levels[section, key][index] for key in keys}
                for section, keys in SPACE.items()
            },
        )
    return candidates


def run(job):
    name, overrides, dataset_seed, optimizer_seed, budget = job
    data, truth = make_synthetic(seed=dataset_seed)
    settings = settings_for(name, overrides, budget=budget)
    optimizer = {"tuned_iga": IGA, "tuned_iba": IBA}.get(name, HybridIGAIBA)
    result = optimizer(settings).optimize(data, seed=optimizer_seed)
    if result.metadata["evaluations"] != budget:
        raise RuntimeError(
            f"{name} stopped at {result.metadata['evaluations']} instead of {budget}"
        )
    score = result.metadata["best_score"]
    return {
        "configuration": name,
        "dataset_seed": dataset_seed,
        "optimizer_seed": optimizer_seed,
        "evaluations": result.metadata["evaluations"],
        "final_cost": score["cost"],
        "cell_jaccard": cell_jaccard(result.biclusters[0], truth),
        "genes": score["gene_count"],
        "conditions": score["condition_count"],
        "elapsed_seconds": result.metadata["elapsed_seconds"],
    }


def export_config(path, name, overrides):
    """Write a hybrid-only TOML that exactly matches the measured full-budget candidate."""
    config = load_config(ROOT / "configs/hybrid_comparison.toml")
    settings = settings_for(name, overrides, budget=FINAL_BUDGET)
    config["experiment"].update(
        name="hybrid_tuned",
        algorithms=["hybrid"],
        output_dir=Path(
            os.path.relpath(
                ROOT / "results/hybrid_tuning/tuned_comparison", Path(path).resolve().parent
            )
        ).as_posix(),
    )
    for section in ("search", "iga", "iba"):
        resolved = settings if section == "search" else settings[section]
        config[section].update({key: resolved[key] for key in config[section] if key in resolved})
    lines = [
        "# Selected on training objective only; paper operators and objective retained.",
        f"# Candidate: {name}. See results/hybrid_tuning/selected.json and tuning_report.md.",
    ]
    for section, values in config.items():
        lines.extend(["", f"[{section}]"])
        lines.extend(
            f"{key} = {json.dumps(value, ensure_ascii=False)}" for key, value in values.items()
        )
    with Path(path).open("x", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", default=6, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    candidates = configurations()
    target = args.output / "selected_config.toml"
    winner = run_study(
        candidates=candidates,
        references=REFERENCES,
        eligible_references=["current_hybrid"],
        train=TRAIN,
        validation=VALIDATION,
        stages=STAGES,
        run_trial=run,
        output=args.output,
        workers=args.workers,
        on_selected=lambda name, overrides: export_config(target, name, overrides),
    )
    print(f"Training-selected configuration: {winner}. Runnable config: {target}", flush=True)


if __name__ == "__main__":
    main()
