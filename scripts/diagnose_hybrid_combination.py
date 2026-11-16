"""Separate operator changes from the effect of alternating IBA and IGA."""

import argparse
import csv
import os
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from unittest.mock import patch

from iga_iba.algorithms import IBA, IGA, hybrid
from iga_iba.config import load_config, resolved_settings
from iga_iba.data import load_expression, make_synthetic
from iga_iba.metrics import cell_jaccard
from iga_iba.results import read_result
from scripts.hybrid_ablation import DATASETS, ROOT, SEEDS, DiagnosticContext, ablation_configs

YEAST = "spellman_cdc15_orf256"
MATCHED_ARMS = ("matched_iga_only_p16", "matched_iga_only_p50")
ARMS = (
    "paper_iga_only",
    "tuned_iga_only_p16",
    "tuned_hybrid_p16",
    "tuned_iga_only_p50",
    "tuned_hybrid_p50",
    "standalone_tuned_iga",
    "standalone_tuned_iba",
)


def settings_for(arm, shape):
    if arm.startswith("standalone_"):
        method = arm.rsplit("_", 1)[-1]
        config = load_config(ROOT / "configs" / f"{method}_tuned.toml")
        cls = {"iga": IGA, "iba": IBA}[method]
        return cls, resolved_settings(config, shape, algorithm=method)
    config, _ = ablation_configs(10000)
    if arm == "paper_iga_only":
        config["hybrid"]["iba_enabled"] = False
    else:
        tuned_iga = load_config(ROOT / "configs/iga_tuned.toml")["iga"]
        config["iga"] = tuned_iga
        config["search"]["population_size"] = int(arm.rsplit("p", 1)[1])
        config["hybrid"].update(
            fitness_mapping="linear", genetic_mutation="bit_flip", iba_enabled="hybrid" in arm
        )
        # With two elites, genetic-only at P=16 requires 714 iterations. Use
        # that same horizon for both tuned comparisons to fix the IBA schedule.
        config["search"]["max_generations"] = 714
    return hybrid.HybridIGAIBA, resolved_settings(config, shape, algorithm="hybrid")


def run(job):
    dataset, seed, arm = job
    data, truth = (
        (load_expression(ROOT / "data" / f"{YEAST}.csv"), None)
        if dataset == YEAST
        else make_synthetic(seed=dataset)
    )
    if arm in MATCHED_ARMS:
        size = int(arm.rsplit("p", 1)[1])
        # Match genetic work in the alternating arm, including its partial generation.
        full_cycles, tail = divmod(10000 - size, 2 * size - 2)
        budget = size + full_cycles * (size - 2) + max(0, tail - size)
        cls, settings = settings_for(f"tuned_iga_only_p{size}", data.values.shape)
        settings["max_evaluations"] = budget
        for phase in ("iga", "iba"):
            settings[phase]["max_evaluations"] = budget
    else:
        budget = 10000
        cls, settings = settings_for(arm, data.values.shape)
    with patch.object(hybrid, "SearchContext", DiagnosticContext):
        result = cls(settings).optimize(data, seed=seed)
    meta = result.metadata
    assert meta["evaluations"] == budget
    saved_root = "hybrid_iga_ablation_yeast" if dataset == YEAST else "hybrid_iga_ablation"
    saved_root = ROOT / "results" / saved_root / str(dataset)
    saved = {
        label: read_result(saved_root / label / "runs" / f"hybrid_seed_{seed}" / "result.json")
        for label in ("hybrid", "iba_only")
    }
    baseline = saved["hybrid"]
    if arm == "paper_iga_only":
        assert result.history[0].scores == baseline.history[0].scores
        only_iba = saved["iba_only"]
        assert only_iba.history[0].scores == baseline.history[0].scores
        # Each independent half-search uses the same 16 initialized scores and
        # exactly 4,992 phase evaluations, matching one phase of the hybrid.
        half = 5008
        prefix_cost = {
            stage: next(p.scores["best_cost"] for p in outcome.history if p.evaluations == half)
            for stage, outcome in (("iga", result), ("iba", only_iba))
        }
    else:
        prefix_cost = {}
    score = meta["best_score"]
    phase = meta.get("phase_evaluations", {})
    diag = meta.get("phase_diagnostics", {})
    return {
        "dataset": dataset,
        "seed": seed,
        "arm": arm,
        "evaluations": meta["evaluations"],
        "population_size": settings["population_size"],
        "max_generations": settings["max_generations"],
        "cost": score["cost"],
        "mean_correlation": score["mean_correlation"],
        "jaccard": cell_jaccard(result.biclusters[0], truth) if truth is not None else None,
        "initial_cost": result.history[0].scores["best_cost"],
        "iba_evaluations": phase.get("iba"),
        "iga_evaluations": phase.get("iga"),
        "iba_archive_updates": diag.get("iba", {}).get("improvements"),
        "iga_archive_updates": diag.get("iga", {}).get("improvements"),
        "iga_repeats": diag.get("iga", {}).get("duplicates"),
        "paper_iga_4992_cost": prefix_cost.get("iga"),
        "paper_iba_4992_cost": prefix_cost.get("iba"),
        "paper_hybrid_cost": baseline.metadata["best_score"]["cost"],
        "paper_iba_10000_total_cost": saved["iba_only"].metadata["best_score"]["cost"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument(
        "--match-iga-work",
        action="store_true",
        help="Run genetic-only controls at matched phase budgets",
    )
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    args.output.mkdir(parents=True, exist_ok=False)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    jobs = list(product((*DATASETS, YEAST), SEEDS, MATCHED_ARMS if args.match_iga_work else ARMS))
    with (
        ProcessPoolExecutor(max_workers=args.workers) as pool,
        (args.output / "trials.csv").open("x", encoding="utf-8", newline="") as stream,
    ):
        writer = None
        for index, row in enumerate(pool.map(run, jobs), 1):
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            print(
                f"{index}/{len(jobs)} {row['dataset']} {row['seed']} {row['arm']} {row['cost']:.6f}",
                flush=True,
            )


if __name__ == "__main__":
    main()
