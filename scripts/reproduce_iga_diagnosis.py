"""Reproduce the matched GA/IGA ablation without changing optimizer code."""

import argparse
import csv
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from unittest.mock import patch

import numpy as np

from iga_iba.algorithms import base, iga
from iga_iba.config import load_config, resolved_settings
from iga_iba.data import make_synthetic
from iga_iba.metrics import result_metrics
from iga_iba.results import load_experiment

ROOT = Path(__file__).resolve().parents[1]
MODES = {
    "fixed": (False, False),
    "crossover_only": (True, False),
    "mutation_only": (False, True),
    "both": (True, True),
}
MUTATION_FLOORS = {"raised_floor_50": 0.50, "raised_floor_65": 0.65}
MUTATION_FOLLOWUP = ("fixed_low_mutation", *MUTATION_FLOORS)
CHECKPOINTS = (500, 1000, 2000, 5000, 10000)


def numerical_result(result):
    return (
        result.biclusters,
        result.metadata["best_score"],
        [(point.evaluations, point.scores) for point in result.history],
    )


def run(job):
    mode, seed = job
    config = load_config(ROOT / "configs/ga_iga_comparison.toml")
    data, truth = make_synthetic(seed=config["data"]["synthetic_seed"])
    settings = resolved_settings(config, data.values.shape, algorithm="iga")
    settings["adaptive_crossover"], settings["adaptive_mutation"] = MODES.get(mode, (True, True))
    if mode == "fixed_low_mutation":
        settings["adaptive_mutation"] = False
        settings["mutation_probability"] *= 0.32
    elif mode in MUTATION_FLOORS:
        settings["mutation_floor_ratio"] = MUTATION_FLOORS[mode]

    seen = set()
    mutations = unchanged_mutations = flips = 0
    mutation_rate_sum = 0.0
    pairs = changed_pairs = 0
    cross_rate_sum = 0.0
    repair, mutate, cross = base.repair, iga.bit_flip_mutation, iga.one_point_crossover

    def observe_repair(*args, **kwargs):
        result = repair(*args, **kwargs)
        seen.add(np.packbits(result).tobytes())
        return result

    def observe_mutation(mask, rng, *, probability):
        nonlocal mutations, unchanged_mutations, flips, mutation_rate_sum
        child = mutate(mask, rng, probability=probability)
        changed = int(np.count_nonzero(child != mask))
        mutations += 1
        unchanged_mutations += changed == 0
        flips += changed
        mutation_rate_sum += probability
        return child

    def observe_crossover(first, second, rng, *, probability):
        nonlocal pairs, changed_pairs, cross_rate_sum
        left, right = cross(first, second, rng, probability=probability)
        pairs += 1
        changed_pairs += not np.array_equal(first, left) or not np.array_equal(second, right)
        cross_rate_sum += probability
        return left, right

    with (
        patch.object(base, "repair", observe_repair),
        patch.object(iga, "bit_flip_mutation", observe_mutation),
        patch.object(iga, "one_point_crossover", observe_crossover),
    ):
        result = iga.IGA(settings).optimize(data, seed=seed)
    evaluations = result.metadata["evaluations"]
    assert evaluations == settings["max_evaluations"] == 10000
    assert mutations == evaluations - settings["population_size"]
    score = result.metadata["best_score"]
    recovery = result_metrics(result.biclusters[0], truth)["cell_jaccard"]["value"]

    matches_original = ""
    reference = ROOT / "results/ga_iga_demo"
    if seed < 5 and mode in ("fixed", "both") and reference.is_dir():
        original_algorithm = "ga" if mode == "fixed" else "iga"
        _, original_runs, _ = load_experiment(reference)
        original = next(
            record
            for record in original_runs
            if record.metadata["run_id"] == f"{original_algorithm}_seed_{seed}"
        )
        matches_original = numerical_result(result) == numerical_result(original)
        assert matches_original, (mode, seed)

    row = {
        "mode": mode,
        "seed": seed,
        "evaluations": evaluations,
        "matches_original": matches_original,
        "final_cost": score["cost"],
        "cell_jaccard": recovery,
        "mean_correlation": score["mean_correlation"],
        "correlation_std": score["correlation_std"],
        "genes": score["gene_count"],
        "conditions": score["condition_count"],
        "unique_masks": len(seen),
        "mean_mutation_rate": mutation_rate_sum / mutations,
        "bit_flips_per_child": flips / mutations,
        "zero_flip_fraction": unchanged_mutations / mutations,
        "mean_crossover_rate": cross_rate_sum / pairs,
        "changed_crossover_fraction": changed_pairs / pairs,
    }
    for count in CHECKPOINTS:
        row[f"best_at_{count}"] = next(
            point.scores["best_cost"]
            for point in reversed(result.history)
            if point.evaluations <= count
        )
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=int, default=10)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--mutation-followup", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.seeds < 1 or args.workers < 1:
        parser.error("--seeds and --workers must be positive")
    filename = "mutation_followup.csv" if args.mutation_followup else "ablation.csv"
    output = args.output or ROOT / "results/iga_diagnosis" / filename
    if output.exists():
        parser.error(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    # Worker processes inherit these limits before they import NumPy.
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    modes = MUTATION_FOLLOWUP if args.mutation_followup else MODES
    jobs = [(mode, seed) for seed in range(args.seeds) for mode in modes]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = []
        for row in pool.map(run, jobs):
            print(
                f"{row['mode']:>14} {row['seed']:2} "
                f"cost={row['final_cost']:.9f} unique={row['unique_masks']}",
                flush=True,
            )
            rows.append(row)
    with output.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {len(rows)} runs to {output}")


if __name__ == "__main__":
    main()
