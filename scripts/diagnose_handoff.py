"""Replay first handoffs and the immediately following bat sweep from saved runs."""

import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import mean
from unittest.mock import patch


class PrefixComplete(Exception):
    """Stop a replay after verifying the requested saved checkpoints."""


def replay_prefix(job):
    from iga_iba.algorithms import hybrid
    from iga_iba.algorithms.base import SearchContext
    from iga_iba.results import canonical_json, load_experiment
    from scripts.benchmark_optimizer_variants import handoff_snapshot, population_digest

    directory, seed = job
    data, runs, _ = load_experiment(directory)
    saved = next(run for run in runs if run.metadata["seed"] == seed)
    settings = saved.metadata["settings"]
    observation = {
        "dataset": saved.metadata["dataset_id"],
        "arm": directory.name,
        "seed": seed,
        "dataset_fingerprint": saved.metadata["dataset_fingerprint"],
        "policy": settings["state_policy"],
    }
    active = None
    inspecting_bats = False
    costs = []
    step, transfer = hybrid.bat_step, hybrid.apply_genetic_handoff

    class ReplayContext(SearchContext):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            nonlocal active
            active = self

        def evaluate(self, mask):
            candidate, score = super().evaluate(mask)
            if inspecting_bats:
                costs.append(score.cost)
            return candidate, score

        def checkpoint(self, population, *, phase=None, cycle=None):
            super().checkpoint(population, phase=phase, cycle=cycle)
            index = len(self.history) - 1
            actual, expected = self.history[index], saved.history[index]
            if (actual.evaluations, actual.scores) != (expected.evaluations, expected.scores):
                raise RuntimeError(f"Saved prefix differs for {directory.name}, seed {seed}")
            if "next_bat" in observation:
                observation["checkpoints_verified"] = len(self.history)
                raise PrefixComplete

    def record_transfer(population, state, generation, *, policy, loudness_initial):
        after, after_state = transfer(
            population, state, generation, policy=policy, loudness_initial=loudness_initial
        )
        if "transfer" not in observation:
            observation.update(
                transfer=handoff_snapshot(
                    population, after, state, after_state, generation, policy
                ),
                generation_population=population_digest(generation.population),
                generation_source_indices=list(generation.source_indices),
                archive_cost=active.best_score.cost if active.best_score is not None else None,
                archive_mask=(None if active.best_mask is None else active.best_mask.tolist()),
                rng_state=hashlib.sha256(
                    canonical_json(active.rng.bit_generator.state).encode("utf-8")
                ).hexdigest(),
                handoff_evaluations=active.evaluations,
            )
        return after, after_state

    def inspect_sweep(population, state, context, **kwargs):
        nonlocal inspecting_bats
        if "transfer" not in observation:
            return step(population, state, context, **kwargs)
        inspecting_bats = True
        before = [score.cost for score in population.scores]
        start = context.evaluations
        archive = context.best_score
        decisions = []
        step(population, state, context, observe=decisions.append, **kwargs)
        observation["next_bat"] = {
            "evaluations": context.evaluations - start,
            "population_costs_before": before,
            "population_costs_after": [score.cost for score in population.scores],
            "candidate_costs": costs.copy(),
            "accepted": sum(decision.accepted for decision in decisions),
            "accepted_improvements": sum(decision.accepted_improvement for decision in decisions),
            "accepted_cost_gain": sum(decision.cost_gain for decision in decisions),
            "archive_improvements": sum(decision.archive_improved for decision in decisions),
            "archive_gain": (
                archive.cost - context.best_score.cost if archive is not None else None
            ),
        }
        inspecting_bats = False

    with (
        patch.object(hybrid, "SearchContext", ReplayContext),
        patch.object(hybrid, "apply_genetic_handoff", record_transfer),
        patch.object(hybrid, "bat_step", inspect_sweep),
    ):
        try:
            hybrid.HybridIGAIBA(settings).optimize(data, seed=seed)
        except PrefixComplete:
            return observation
    raise ValueError("Saved run has no bat sweep after its first genetic phase")


def validate_prefix_groups(records):
    groups = {}
    for row in records:
        baseline = row["arm"].split("_archive_", 1)[0]
        key = row["dataset"], baseline, row["seed"]
        groups.setdefault(key, []).append(row)
    for key, rows in groups.items():
        if len(rows) != 3 or {row["policy"] for row in rows} != {
            "retain_slots",
            "retain_survivors_reset_new",
            "retain_bat_population",
        }:
            raise ValueError(f"Incomplete handoff prefix group {key}")
        reference = rows[0]
        for row in rows[1:]:
            for name in (
                "generation_population",
                "generation_source_indices",
                "archive_cost",
                "archive_mask",
                "rng_state",
                "handoff_evaluations",
                "dataset_fingerprint",
            ):
                if row[name] != reference[name]:
                    raise ValueError(f"First scored generation differs in {name} for {key}")
            for name in ("population_before", "state_before"):
                if row["transfer"][name] != reference["transfer"][name]:
                    raise ValueError(f"First incoming handoff differs in {name} for {key}")


def write_prefix_report(directory, records):
    notes = [
        "# First handoff replay",
        "",
        "Each replay preserves its original settings, evaluation cap, and inertia horizon.",
        "It stops after verifying every checkpoint through the first bat sweep after IGA.",
        "Within each dataset, schedule and seed, all three handoffs have the same scored",
        "genetic population, archive cost and mask, incoming bat state, and random state.",
        "",
        (
            "| Dataset | Archive arm | Mean candidate cost | Mean accepted population cost before | "
            "Mean accepted population cost after | Accepted proposals | Archive gains |"
        ),
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    grouped = {}
    for row in records:
        grouped.setdefault((row["dataset"], row["arm"]), []).append(row["next_bat"])
    for (dataset, arm), sweeps in grouped.items():
        summaries = []
        for field in ("candidate_costs", "population_costs_before", "population_costs_after"):
            means = []
            for sweep in sweeps:
                values = [cost for cost in sweep[field] if cost is not None]
                if values:
                    means.append(mean(values))
            summaries.append(f"{mean(means):.6f}" if means else "—")
        notes.append(
            f"| {dataset} | {arm} | {' | '.join(summaries)} | "
            f"{sum(s['accepted'] for s in sweeps)}/{sum(s['evaluations'] for s in sweeps)} | "
            f"{sum(s['archive_improvements'] for s in sweeps)} |"
        )
    notes.extend(
        [
            "",
            "Costs average finite valid entries within a seed, then across seeds.",
            "[Raw prefix observations](handoff_prefixes.json)",
        ]
    )
    (directory / "handoff_prefixes.md").write_text("\n".join(notes) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    args = parser.parse_args()
    study = json.loads((args.results / "study.json").read_text(encoding="utf-8"))
    if study["stage"] != "handoff":
        parser.error("--results must be a handoff study")
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = str(study["execution"]["blas_threads"])
    from iga_iba.results import write_json

    jobs = [
        (args.results / row["dataset"] / row["arm"], seed)
        for row in study["trials"]
        if "_archive_" in row["arm"] and "_matched_" not in row["arm"]
        for seed in row["config"]["experiment"]["seeds"]
    ]
    with ProcessPoolExecutor(max_workers=study["execution"]["workers"]) as pool:
        records = list(pool.map(replay_prefix, jobs))
    validate_prefix_groups(records)
    write_json(args.results / "handoff_prefixes.json", records)
    write_prefix_report(args.results, records)
    print(f"Verified {len(records)} first-handoff prefixes", flush=True)


if __name__ == "__main__":
    main()
