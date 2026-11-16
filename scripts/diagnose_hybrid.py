"""Trace the tuned hybrid and run controlled probes on its genetic phase."""

import argparse
import csv
import os
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from itertools import product
from pathlib import Path
from unittest.mock import patch

import numpy as np

from iga_iba.algorithms import hybrid, iga
from iga_iba.config import resolved_settings
from iga_iba.data import load_expression, make_synthetic
from iga_iba.metrics import cell_jaccard
from iga_iba.results import read_result
from scripts.hybrid_ablation import DATASETS, ROOT, SEEDS, DiagnosticContext, ablation_configs

ARMS = ("original", "positive_floors", "replace_duplicates", "keep_bat_population")
YEAST = "spellman_cdc15_orf256"


def key(mask):
    return np.packbits(mask).tobytes()


def run(job):
    dataset, seed, arm = job
    config, _ = ablation_configs(10000)
    if arm == "positive_floors":
        config["iga"].update(crossover_floor_ratio=0.5, mutation_floor_ratio=0.5)
    if dataset == YEAST:
        data = load_expression(ROOT / "data" / f"{YEAST}.csv")
        truth = None
    else:
        data, truth = make_synthetic(seed=dataset)
    settings = resolved_settings(config, data.values.shape, algorithm="hybrid")
    n_genes = data.values.shape[0]
    probe_rng = np.random.default_rng([seed, 33019])
    counters = Counter()
    cycle_stats = Counter()
    buckets = []
    phase = None
    parents = None
    initial_population = set()
    cross, mutate, step = iga.two_point_crossover, hybrid.permutation_mutation, hybrid.genetic_step
    bat = hybrid.bat_step

    class TraceContext(DiagnosticContext):
        def evaluate(self, mask):
            original_key = key(mask)
            if phase == "iga" and arm == "replace_duplicates" and original_key in self.seen:
                for index in probe_rng.permutation(mask.size):
                    candidate = mask.copy()
                    candidate[index] ^= True
                    if (
                        candidate[:n_genes].sum() >= settings["min_rows"]
                        and candidate[n_genes:].sum() >= settings["min_columns"]
                        and key(candidate) not in self.seen
                    ):
                        mask = candidate
                        counters["redirected"] += 1
                        break
            proposal_key = key(mask)
            repeats_before = self.batch_duplicates
            best_before, score_before = self.best_mask, self.best_score
            candidate, score = super().evaluate(mask)
            duplicate = self.batch_duplicates > repeats_before
            if phase is not None and best_before is not None and not duplicate and score.valid:
                counters[f"{phase}_novel_valid"] += 1
                counters[f"{phase}_novel_distance_sum"] += int(
                    np.count_nonzero(best_before != candidate)
                )
                counters[f"{phase}_novel_excess_cost_sum"] += score.cost - score_before.cost
                counters[f"{phase}_novel_improvements"] += score.cost < score_before.cost
            if phase != "iga":
                return candidate, score
            repaired_key = key(candidate)
            counters["repair_changed"] += repaired_key != proposal_key
            counters["duplicates_of_selected_parent"] += duplicate and repaired_key in parents
            counters["duplicates_of_other_current_parent"] += (
                duplicate and repaired_key not in parents and repaired_key in initial_population
            )
            counters["historical_duplicates"] += (
                duplicate and repaired_key not in initial_population
            )
            return candidate, score

    def trace_bat(*args, **kwargs):
        nonlocal phase
        phase = "iba"
        try:
            return bat(*args, **kwargs)
        finally:
            phase = None

    def trace_cross(a, b, rng, *, probability):
        nonlocal parents
        parents = (key(a), key(b))
        counters["matings"] += 1
        counters["identical_parent_pairs"] += parents[0] == parents[1]
        counters["parent_hamming_sum"] += int(np.count_nonzero(a != b))
        counters["cross_rate_sum"] += probability
        counters["zero_cross_rate"] += probability == 0
        children = cross(a, b, rng, probability=probability)
        counters["crossover_changed"] += key(children[0]) != parents[0]
        counters["crossover_new_vs_parents"] += sum(key(child) not in parents for child in children)
        return children

    def trace_mutation(mask, rng, probability, *, kind):
        counters["mutation_rate_sum"] += probability
        counters["zero_mutation_rate"] += probability == 0
        counters["offspring"] += 1
        changed = mutate(mask, rng, probability, kind=kind)
        counters["mutation_changed"] += key(mask) != key(changed)
        return changed

    def trace_step(population, context, **kwargs):
        nonlocal phase, initial_population
        phase = "iga"
        initial_population = {key(mask) for mask in population.masks}
        counters["iga_phases"] += 1
        counters["distinct_parents_sum"] += len(initial_population)
        counters["distinct_parents_min"] = min(
            counters.get("distinct_parents_min", len(population.masks)), len(initial_population)
        )
        result = step(population, context, **kwargs)
        phase = None
        after = len({key(mask) for mask in result.population.masks})
        counters["distinct_offspring_sum"] += after
        cycle_stats["phases"] += 1
        cycle_stats["parent_distinct"] += len(initial_population)
        cycle_stats["offspring_distinct"] += after
        cycle_stats["duplicates"] += context.batch_duplicates
        cycle_stats["evaluations"] += context.batch_size
        if counters["iga_phases"] % 78 == 0:
            buckets.append(dict(cycle_stats))
            cycle_stats.clear()
        if arm == "keep_bat_population":
            result.population = population
        return result

    with ExitStack() as stack:
        stack.enter_context(patch.object(hybrid, "SearchContext", TraceContext))
        stack.enter_context(patch.object(hybrid, "bat_step", trace_bat))
        stack.enter_context(patch.object(hybrid, "genetic_step", trace_step))
        stack.enter_context(patch.object(hybrid, "permutation_mutation", trace_mutation))
        stack.enter_context(patch.object(iga, "two_point_crossover", trace_cross))
        result = hybrid.HybridIGAIBA(settings).optimize(data, seed=seed)
    diag = result.metadata["phase_diagnostics"]
    assert result.metadata["evaluations"] == 10000
    assert (
        diag["iga"]["evaluations"]
        == counters["offspring"]
        == sum(b["evaluations"] for b in buckets)
    )
    assert diag["iga"]["duplicates"] == sum(
        counters[k]
        for k in (
            "duplicates_of_selected_parent",
            "duplicates_of_other_current_parent",
            "historical_duplicates",
        )
    )
    if arm == "original":
        root = "hybrid_iga_ablation_yeast" if dataset == YEAST else "hybrid_iga_ablation"
        saved = read_result(
            ROOT
            / "results"
            / root
            / str(dataset)
            / "hybrid"
            / "runs"
            / f"hybrid_seed_{seed}"
            / "result.json"
        )
        assert result.biclusters == saved.biclusters
        assert [(p.evaluations, p.scores) for p in result.history] == [
            (p.evaluations, p.scores) for p in saved.history
        ]
        assert diag == saved.metadata["phase_diagnostics"]
    score = result.metadata["best_score"]
    return {
        "dataset": dataset,
        "seed": seed,
        "arm": arm,
        "cost": score["cost"],
        "cell_jaccard": cell_jaccard(result.biclusters[0], truth) if truth else None,
        "genes": score["gene_count"],
        "conditions": score["condition_count"],
        "correlation": score["mean_correlation"],
        "dispersion": score["correlation_std"],
        "iga_duplicates": diag["iga"]["duplicates"],
        "iga_improvements": diag["iga"]["improvements"],
        "iga_gain": diag["iga"]["cost_gain"],
        "iba_duplicates": diag["iba"]["duplicates"],
        "iba_improvements": diag["iba"]["improvements"],
        "iba_gain": diag["iba"]["cost_gain"],
        **{
            k: counters[k]
            for k in (
                "matings",
                "identical_parent_pairs",
                "parent_hamming_sum",
                "cross_rate_sum",
                "zero_cross_rate",
                "crossover_changed",
                "crossover_new_vs_parents",
                "offspring",
                "mutation_rate_sum",
                "zero_mutation_rate",
                "mutation_changed",
                "repair_changed",
                "duplicates_of_selected_parent",
                "duplicates_of_other_current_parent",
                "historical_duplicates",
                "iga_phases",
                "distinct_parents_sum",
                "distinct_offspring_sum",
                "distinct_parents_min",
                "redirected",
            )
        },
        **{
            f"{stage}_{metric}": counters[f"{stage}_{metric}"]
            for stage in ("iba", "iga")
            for metric in (
                "novel_valid",
                "novel_distance_sum",
                "novel_excess_cost_sum",
                "novel_improvements",
            )
        },
        "quarters": buckets,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument(
        "--trace-only", action="store_true", help="Trace the baseline without intervention arms"
    )
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    args.output.mkdir(parents=True, exist_ok=False)
    for key_name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key_name] = "1"
    cases = list(product((*DATASETS, YEAST), SEEDS, ARMS[:1] if args.trace_only else ARMS))
    with (
        ProcessPoolExecutor(max_workers=args.workers) as pool,
        (args.output / "trials.csv").open("x", encoding="utf-8", newline="") as stream,
        (args.output / "quarters.csv").open("x", encoding="utf-8", newline="") as quarters,
    ):
        trial_writer = quarter_writer = None
        for index, row in enumerate(pool.map(run, cases), 1):
            buckets = row.pop("quarters")
            if trial_writer is None:
                trial_writer = csv.DictWriter(stream, fieldnames=list(row))
                trial_writer.writeheader()
                quarter_writer = csv.DictWriter(
                    quarters, fieldnames=["dataset", "seed", "arm", "quarter", *buckets[0]]
                )
                quarter_writer.writeheader()
            trial_writer.writerow(row)
            for quarter, stats in enumerate(buckets, 1):
                quarter_writer.writerow(
                    {
                        **{k: row[k] for k in ("dataset", "seed", "arm")},
                        "quarter": quarter,
                        **stats,
                    }
                )
            stream.flush()
            quarters.flush()
            print(
                f"{index}/{len(cases)} {row['dataset']} {row['seed']} {row['arm']} {row['cost']:.6f}",
                flush=True,
            )


if __name__ == "__main__":
    main()
