"""Replay saved hybrid runs and screen bat policies on paired development cases."""

import argparse
import csv
import hashlib
import json
import os
import platform
import tomllib
from bisect import bisect_right
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import asdict
from functools import partial
from itertools import pairwise, product
from pathlib import Path
from statistics import mean
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / "configs/optimizer_study.toml"
ARMS = {
    f"{gate}_{timing}": {"acceptance": gate, "guide_update": timing}
    for gate, timing in product(("current_bat", "global_best"), ("immediate", "end_of_sweep"))
}
ARMS["figure8"] = {
    "acceptance": "valid_replace",
    "guide_update": "end_of_sweep",
    "local_search": "none",
}
CONTROL = "current_bat_immediate"
ALLOCATIONS = (1, 3, 7)
ALLOCATION_BUDGET = 2000
STAGNATION_STANDALONES = ("wu_iba", "wu_iba_bit_flip")
REFINEMENT_OPERATORS = ("archive_parent", "support_edit")
ADAPTIVE_STUDY_STAGES = ("stagnation", "refinement", "handoff")
SELECTED_ALLOCATION_STAGES = ("refinement", "handoff")
HANDOFF_LABELS = {
    "retain_slots": "retain_slots",
    "retain_survivors_reset_new": "reset_new_bats",
    "retain_bat_population": "keep_bats",
}


def verify_replays(protocol):
    from iga_iba.algorithms import hybrid
    from iga_iba.results import load_experiment

    replayed = []
    for fixture in protocol["replay"]:
        data, results, manifest = load_experiment(ROOT / fixture["directory"])
        saved = next(result for result in results if result.metadata["seed"] == fixture["seed"])
        if manifest["dataset_fingerprint"] != fixture["fingerprint"]:
            raise ValueError("Saved replay has the wrong dataset")
        actual = hybrid.HybridIGAIBA(saved.metadata["settings"]).optimize(
            data, seed=fixture["seed"]
        )
        if actual.biclusters != saved.biclusters or [
            (record.evaluations, record.scores) for record in actual.history
        ] != [(record.evaluations, record.scores) for record in saved.history]:
            raise ValueError(f"Numerical replay differs for {fixture['directory']}")
        for key in ("best_score", "evaluations", "stop_reason", "phase_evaluations", "settings"):
            if actual.metadata[key] != saved.metadata[key]:
                raise ValueError(f"Replay metadata differs for {key} in {fixture['directory']}")
        replayed.append(
            {
                **fixture,
                "checkpoints": len(actual.history),
                "phase_evaluations": actual.metadata["phase_evaluations"],
                "cost": actual.metadata["best_score"]["cost"],
            }
        )
    return replayed


def screen_arm(job):
    from iga_iba.algorithms import hybrid
    from scripts.hybrid_ablation import run_arm

    counts = Counter()
    sweeps = hybrid.bat_step
    optimize = hybrid.HybridIGAIBA.optimize

    def observe(decision):
        counts["proposals"] += 1
        counts["invalid"] += not decision.valid
        counts["accepted"] += decision.accepted
        counts["rejected"] += not decision.accepted
        counts["current_gate_only"] += decision.current_gate and not decision.guide_gate
        counts["guide_gate_only"] += decision.guide_gate and not decision.current_gate
        counts["accepted_improvements"] += decision.accepted_improvement
        counts["accepted_cost_gain"] += decision.cost_gain
        counts["archive_improvements"] += decision.archive_improved
        counts["same_sweep_guide_changes"] += decision.guide_changed

    def trace_sweep(*args, **kwargs):
        return sweeps(*args, **kwargs, observe=observe)

    def trace_run(self, data, *, seed):
        counts.clear()
        result = optimize(self, data, seed=seed)
        if counts["proposals"] != result.metadata["phase_evaluations"]["iba"]:
            raise RuntimeError("Observed bat proposals disagree with the phase budget")
        result.metadata["bat_decisions"] = dict(counts)
        return result

    with (
        patch.object(hybrid, "bat_step", trace_sweep),
        patch.object(hybrid.HybridIGAIBA, "optimize", trace_run),
    ):
        return run_arm(job)


def screen_jobs(output, protocol, *, stage):
    from scripts.hybrid_ablation import ablation_configs

    study, development = protocol["search"], protocol["development"]
    budget = ALLOCATION_BUDGET if stage == "allocation" else study["max_evaluations"]
    if stage in ADAPTIVE_STUDY_STAGES:
        budget = development[stage]["max_evaluations"]
    baseline, _ = ablation_configs(budget)
    for key in ("population_size", "min_rows", "min_columns"):
        if baseline["search"][key] != study[key]:
            raise ValueError(f"Incumbent search differs from the protocol in {key}")
    for key in ("m1", "m2", "variance_epsilon"):
        if baseline["objective"][key] != study[key]:
            raise ValueError(f"Incumbent objective differs from the protocol in {key}")
    baseline["iba"]["inertia_horizon"] = study["inertia_horizon"]
    if stage in ("allocation", *ADAPTIVE_STUDY_STAGES):
        ratios = (
            (1, development[stage]["fixed_bat_sweeps"])
            if stage in SELECTED_ALLOCATION_STAGES
            else ALLOCATIONS
        )
        templates = allocation_templates(
            baseline, protocol, budget, ratios=ratios, handoffs=stage == "allocation"
        )
        if stage in ADAPTIVE_STUDY_STAGES:
            triggered = deepcopy(baseline)
            triggered["hybrid"].update(
                schedule="stagnation_iba_iga",
                **{
                    key: development["stagnation"][key]
                    for key in ("stagnation_sweeps", "cooldown_sweeps")
                },
            )
            templates["stagnation"] = triggered
            standalones = standalone_templates(protocol, budget)
            templates.update({name: standalones[name] for name in STAGNATION_STANDALONES})
        if stage == "refinement":
            add_refinement_arms(templates, development["refinement"])
        if stage == "handoff":
            add_handoff_arms(templates, development["handoff"])
    elif stage == "standalone":
        templates = standalone_templates(protocol, budget)
    else:
        templates = {}
        for label, policies in ARMS.items():
            config = deepcopy(baseline)
            config["iba"].update(policies)
            templates[label] = config
    jobs = []
    for dataset, (label, template) in product(
        [*development["screen_matrix_seeds"], None], templates.items()
    ):
        config = deepcopy(template)
        config["experiment"].update(name=label, seeds=development["screen_optimizer_seeds"])
        if dataset is None:
            path = ROOT / development["real_matrix"]
            config["data"].update(source="csv", path=path.as_posix())
            directory = output / path.stem
        else:
            config["data"]["synthetic_seed"] = dataset
            directory = output / f"synthetic_{dataset}"
        jobs.append((directory, label, config))
    return jobs


def add_refinement_arms(templates, settings):
    contrasts = (
        ("archive_parent", {"genetic_parent_policy": "archive_roulette"}),
        ("support_edit", {"support_edit_probability": settings["support_edit_probability"]}),
    )
    for baseline in (f"iba{settings['fixed_bat_sweeps']}_iga1", "stagnation"):
        for suffix, change in contrasts:
            candidate = deepcopy(templates[baseline])
            candidate["hybrid"].update(change)
            templates[f"{baseline}_{suffix}"] = candidate


def add_handoff_arms(templates, settings):
    for baseline in (f"iba{settings['fixed_bat_sweeps']}_iga1", "stagnation"):
        for policy in settings["policies"]:
            candidate = deepcopy(templates[baseline])
            candidate["hybrid"].update(
                genetic_parent_policy="archive_roulette", state_policy=policy
            )
            label = f"{baseline}_archive_{HANDOFF_LABELS[policy]}"
            templates[label] = candidate


def standalone_templates(protocol, budget):
    from iga_iba.config import load_config

    templates = {}
    for phase in ("iga", "iba"):
        reference = load_config(ROOT / f"configs/{phase}_wu_ref.toml")
        tuned = load_config(ROOT / protocol["references"][phase])
        tuned["experiment"]["algorithms"] = [phase]
        for config in (reference, tuned):
            config["search"]["max_evaluations"] = budget
        templates[f"wu_{phase}"] = reference
        templates[f"tuned_{phase}"] = tuned
    reference = templates["wu_iba"]
    bounded = deepcopy(reference)
    bounded["iba"]["inertia_schedule"] = "arctan_decay"
    bounded["iba"].pop("inertia_horizon")
    flip = deepcopy(reference)
    flip["iba"]["bat_mutation"] = "bit_flip"
    templates.update(wu_iba_bounded_inertia=bounded, wu_iba_bit_flip=flip)
    return templates


def phase_control(template, phase, total):
    control = deepcopy(template)
    control["hybrid"]["schedule"] = "iba_then_iga"
    for key in ("bat_sweeps_per_iga", "stagnation_sweeps", "cooldown_sweeps"):
        control["hybrid"].pop(key, None)
    control["hybrid"]["iga_enabled"] = phase == "iga"
    control["hybrid"]["iba_enabled"] = phase == "iba"
    if phase == "iba":
        for key in ("genetic_parent_policy", "support_edit_probability"):
            control["hybrid"].pop(key, None)
    control["search"]["max_evaluations"] = total
    return control


def allocation_templates(baseline, protocol, budget, *, ratios, handoffs):
    from iga_iba.config import load_config, resolved_settings
    from iga_iba.hybrid_schedule import fixed_hybrid_schedule

    templates = {}
    for ratio in ratios:
        name = f"iba{ratio}_iga1"
        config = deepcopy(baseline)
        config["hybrid"]["bat_sweeps_per_iga"] = ratio
        templates[name] = config
        schedule = fixed_hybrid_schedule(resolved_settings(config, algorithm="hybrid"))
        work = Counter()
        for event in schedule.events():
            work[event["phase"]] += event["end"] - event["start"]
        for phase, code in (("iba", 1), ("iga", 2)):
            control = phase_control(baseline, phase, work[0] + work[code])
            templates[f"{name}_matched_{phase}"] = control
    if handoffs:
        for policy in ("retain_survivors_reset_new", "retain_bat_population"):
            config = deepcopy(baseline)
            config["hybrid"]["state_policy"] = policy
            templates[policy] = config
    for phase in ("iba", "iga"):
        control = load_config(ROOT / protocol["references"][phase])
        control["experiment"]["algorithms"] = [phase]
        control["search"]["max_evaluations"] = budget
        templates[f"tuned_{phase}"] = control
    return templates


def matched_phase_jobs(jobs):
    from iga_iba.results import load_experiment

    matched = []
    planned = {(directory, label) for directory, label, _ in jobs}
    for directory, label, template in jobs:
        hybrid = template.get("hybrid")
        if (
            template["experiment"]["algorithms"] != ["hybrid"]
            or not (hybrid["iba_enabled"] and hybrid["iga_enabled"])
            or (directory, f"{label}_matched_iba") in planned
        ):
            continue
        _, runs, _ = load_experiment(directory / label)
        for run in runs:
            seed = run.metadata["seed"]
            work = run.metadata["phase_evaluations"]
            for phase in ("iba", "iga"):
                control = phase_control(template, phase, work["initialization"] + work[phase])
                name = f"{label}_matched_{phase}"
                control["experiment"].update(name=name, seeds=[seed])
                matched.append((directory / f"seed_{seed}", name, control))
    return matched


def population_digest(population):
    import numpy as np

    from iga_iba.results import canonical_json

    raw = [
        (np.packbits(mask).tobytes().hex(), asdict(score))
        for mask, score in zip(population.masks, population.scores, strict=True)
    ]
    return hashlib.sha256(canonical_json(raw).encode("utf-8")).hexdigest()


def handoff_snapshot(before, after, before_state, after_state, generation, policy):
    import numpy as np

    def best(population):
        valid = (
            (score.cost, index) for index, score in enumerate(population.scores) if score.valid
        )
        winner = min(valid, default=None)
        if winner is None:
            return None
        cost, index = winner
        return {"cost": cost, "mask": np.packbits(population.masks[index]).tobytes().hex()}

    def state_digest(state):
        digest = hashlib.sha256()
        for values in (state.velocities, state.loudness, state.pulse_rates):
            digest.update(values.tobytes())
        return digest.hexdigest()

    before_digest = population_digest(before)
    best_before = best(before)
    distances = [
        int(np.count_nonzero(old != new))
        for old, new in zip(before.masks, after.masks, strict=True)
    ]
    return {
        "policy": policy,
        "population_before": before_digest,
        "population_after": before_digest if before is after else population_digest(after),
        "state_before": state_digest(before_state),
        "state_after": state_digest(after_state),
        "best_before": best_before,
        "best_after": best_before if before is after else best(after),
        "changed_slots": sum(distance > 0 for distance in distances),
        "mean_slot_hamming": mean(distances),
        "reset_state_slots": (
            sum(source is None for source in generation.source_indices)
            if policy == "retain_survivors_reset_new"
            else 0
        ),
        "velocity_changed_slots": int(
            np.count_nonzero(np.any(before_state.velocities != after_state.velocities, axis=1))
        ),
        "acoustic_changed_slots": int(
            np.count_nonzero(
                (before_state.loudness != after_state.loudness)
                | (before_state.pulse_rates != after_state.pulse_rates)
            )
        ),
    }


def trace_schedule_arm(job, *, trace_handoffs=False):
    import numpy as np

    from iga_iba.algorithms import hybrid
    from iga_iba.results import canonical_json
    from scripts.hybrid_ablation import DiagnosticContext, run_arm

    pending = []
    observe_handoffs = trace_handoffs and all(
        job[2].get("hybrid", {}).get(f"{phase}_enabled") for phase in ("iga", "iba")
    )
    handoff = hybrid.apply_genetic_handoff

    def record_handoff(population, state, generation, *, policy, loudness_initial):
        after, after_state = handoff(
            population, state, generation, policy=policy, loudness_initial=loudness_initial
        )
        pending.append(handoff_snapshot(population, after, state, after_state, generation, policy))
        return after, after_state

    class ScheduleContext(DiagnosticContext):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.trace = []
            self.invalid = 0
            self.novel_valid = 0
            self.novel_distance = 0
            self.novel_distance_count = 0
            self.phase_archive = None
            self.archive_source = None

        def initialize(self, masks=None):
            population = super().initialize(masks)
            self.initialization_digest = population_digest(population)
            return population

        def evaluate(self, mask):
            repeats = self.batch_duplicates
            candidate, score = super().evaluate(mask)
            self.invalid += not score.valid
            if score.valid and self.batch_duplicates == repeats:
                self.novel_valid += 1
                if self.phase_archive is not None:
                    self.novel_distance += int(np.count_nonzero(candidate != self.phase_archive))
                    self.novel_distance_count += 1
            return candidate, score

        def checkpoint(self, population, *, phase=None, cycle=None):
            end = self.evaluations
            before = self.trace[-1]["archive_mask_after"] if self.trace else None
            after = (
                np.packbits(self.best_mask).tobytes().hex() if self.best_mask is not None else None
            )
            if self.batch_improvements:
                self.archive_source = phase
            self.trace.append(
                {
                    "phase": phase,
                    "cycle": cycle,
                    "start": end - self.batch_size,
                    "end": end,
                    "invalid": self.invalid,
                    "novel": self.batch_size - self.batch_duplicates,
                    "novel_valid": self.novel_valid,
                    "novel_distance_sum": self.novel_distance,
                    "novel_distance_count": self.novel_distance_count,
                    "repeated": self.batch_duplicates,
                    "archive_improvements": self.batch_improvements,
                    "archive_gain": self.batch_gain,
                    "archive_source": self.archive_source,
                    "archive_mask_before": before,
                    "archive_mask_after": after,
                }
            )
            if observe_handoffs and phase == 2:
                if len(pending) != 1:
                    raise RuntimeError("Expected one bat population handoff per genetic phase")
                transfer = pending.pop()
                transfer["rng_state"] = hashlib.sha256(
                    canonical_json(self.rng.bit_generator.state).encode("utf-8")
                ).hexdigest()
                self.trace[-1]["handoff"] = transfer
            self.invalid = 0
            self.novel_valid = self.novel_distance = self.novel_distance_count = 0
            self.phase_archive = self.best_mask
            super().checkpoint(population, phase=phase, cycle=cycle)

        def result(self, **kwargs):
            return super().result(
                **kwargs,
                initialization_sha256=self.initialization_digest,
                phase_diagnostics_trace=self.trace,
            )

    if observe_handoffs:
        with patch.object(hybrid, "apply_genetic_handoff", record_handoff):
            return run_arm(job, context_type=ScheduleContext)
    return run_arm(job, context_type=ScheduleContext)


def following_bat_sweeps(trace):
    return [
        current
        for previous, current in pairwise(trace)
        if "handoff" in previous and current["phase"] == 1
    ]


def load_paired_results(output, directories, *, representative_seed=11, render_heatmaps=True):
    from iga_iba.plots import plot_heatmap
    from iga_iba.results import load_experiment

    rows, groups = [], {}
    for directory in directories:
        data, runs, manifest = load_experiment(directory)
        dataset, arm = manifest["dataset_id"], directory.name
        groups.setdefault(dataset, {}).setdefault(arm, []).extend(runs)
        for result in runs:
            meta = result.metadata
            counts = meta.get(
                "phase_evaluations",
                {meta["algorithm"]: (meta["evaluations"] - meta["settings"]["population_size"])},
            )
            rows.append(
                {
                    "dataset": dataset,
                    "dataset_fingerprint": meta["dataset_fingerprint"],
                    "arm": arm,
                    "seed": meta["seed"],
                    "evaluations": meta["evaluations"],
                    "bat_evaluations": counts.get("iba", 0),
                    "iga_evaluations": counts.get("iga", 0),
                    "cell_jaccard": meta["metrics"]["cell_jaccard"]["value"],
                    **meta["best_score"],
                    **meta.get("bat_decisions", {}),
                    **{
                        f"archive_{reason}_matings": count
                        for reason, count in meta.get("archive_matings", {}).items()
                    },
                    **{
                        f"{phase}_{key}": value
                        for phase, diagnostics in meta.get("phase_diagnostics", {}).items()
                        for key, value in diagnostics.items()
                    },
                    **(
                        {
                            "stagnation_bursts": sum(
                                event["reason"] == "stagnation" for event in meta["phase_events"]
                            ),
                            "reserved_bursts": sum(
                                event["reason"] == "budget_reservation"
                                for event in meta["phase_events"]
                            ),
                        }
                        if meta["settings"].get("schedule") == "stagnation_iba_iga"
                        else {}
                    ),
                }
            )
        if render_heatmaps and "_matched_" not in arm:
            representative = next(
                result for result in runs if result.metadata["seed"] == representative_seed
            )
            plot_heatmap(data, representative, directory / "figures", label=arm)
    with (output / "summary.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(dict.fromkeys(k for row in rows for k in row))
        )
        writer.writeheader()
        writer.writerows(rows)
    for arms in groups.values():
        runs = [run for arm in arms.values() for run in arm]
        if len({r.metadata["dataset_fingerprint"] for r in runs}) != 1 or any(
            r.metadata["objective"] != runs[0].metadata["objective"] for r in runs
        ):
            raise ValueError("Arms use different datasets or objectives")
        seeds = {r.metadata["seed"] for r in runs}
        if any(
            len(arm) != len(seeds) or {r.metadata["seed"] for r in arm} != seeds
            for arm in arms.values()
        ):
            raise ValueError("Arms have different seed coverage")
    return groups


def write_screen_report(output, groups, digest):
    notes = [
        "# Bat policy development screen",
        "",
        f"Frozen protocol SHA-256: `{digest}`.",
        "Lower cost is better. Each row pairs the same dataset and optimizer seeds.",
        "The first four arms change the gate and guide timing. Figure 8 also drops sparse",
        "local search and accepts all valid positions without acoustic gating.",
        "",
        (
            "| Dataset | Arm | Mean cost | Mean gain vs control | Accepts | Gate disagreements | "
            "Archive gains | Guide changes |"
        ),
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for dataset, arms in groups.items():
        if set(arms) != set(ARMS):
            raise ValueError("Development case lacks a matched arm")
        reference = {r.metadata["seed"]: r for r in arms[CONTROL]}
        for arm, runs in arms.items():
            costs = [r.metadata["best_score"]["cost"] for r in runs]
            gain = mean(
                reference[r.metadata["seed"]].metadata["best_score"]["cost"] - cost
                for r, cost in zip(runs, costs, strict=True)
            )
            counts = sum((Counter(r.metadata["bat_decisions"]) for r in runs), Counter())
            disagreements = (
                "ungated"
                if arm == "figure8"
                else str(counts["current_gate_only"] + counts["guide_gate_only"])
            )
            notes.append(
                f"| {dataset} | {arm} | {mean(costs):.6f} | {gain:+.6f} | "
                f"{counts['accepted']} | {disagreements} | {counts['archive_improvements']} | "
                f"{counts['same_sweep_guide_changes']} |"
            )
        write_convergence(output, dataset, arms)
    notes.extend(
        [
            "",
            "The CSV contains objective components, accepted-state gains and the two directions",
            "of gate disagreement. Gate disagreements are evaluated on each arm's own proposals.",
            "Each arm directory contains the seed-11 selected-bicluster heatmap and full histories.",
        ]
    )
    save_report(output, notes, groups)


def write_convergence(output, dataset, arms, *, mark_iga=True):
    from matplotlib import pyplot as plt

    figure, axis = plt.subplots(figsize=(10, 5), layout="constrained")
    for arm, runs in arms.items():
        averages, genetic_gains = mean_convergence([r.history for r in runs])
        (line,) = axis.step(list(averages), list(averages.values()), where="post", label=arm)
        if mark_iga:
            axis.scatter(
                genetic_gains,
                [averages[i] for i in genetic_gains],
                marker="x",
                s=14,
                color=line.get_color(),
            )
    axis.set(
        xlabel="Counted objective evaluations",
        ylabel="Mean best-so-far cost",
        title=(
            f"{dataset} (x marks an IGA gain in at least one seed)"
            if mark_iga and any(runs[0].metadata["algorithm"] == "hybrid" for runs in arms.values())
            else dataset
        ),
    )
    axis.legend(fontsize=8)
    axis.grid(alpha=0.2)
    for suffix in ("png", "svg"):
        figure.savefig(output / f"{dataset}_convergence.{suffix}", dpi=150)
    plt.close(figure)


def mean_convergence(histories):
    """Carry each seed's last recorded best cost to the shared evaluation grid."""
    counts = [[point.evaluations for point in history] for history in histories]
    averages = {}
    for evaluation in sorted({count for series in counts for count in series}):
        costs = []
        for history, series in zip(histories, counts, strict=True):
            index = bisect_right(series, evaluation) - 1
            costs.append(history[index].scores.get("best_cost") if index >= 0 else None)
        averages[evaluation] = (
            mean(costs) if all(cost is not None for cost in costs) else float("nan")
        )
    gains = {
        current.evaluations
        for history in histories
        for previous, current in pairwise(history)
        if current.scores.get("phase") == 2
        and "best_cost" in current.scores
        and current.scores["best_cost"] < previous.scores.get("best_cost", float("inf"))
    }
    return averages, sorted(gains)


def write_allocation_report(
    output, groups, digest, *, triggered=False, refinement=False, handoff=False
):
    budget = next(iter(next(iter(groups.values())).values()))[0].metadata["evaluations"]
    notes = [
        "# Hybrid allocation development screen",
        "",
        f"Frozen protocol SHA-256: `{digest}`. Each full arm receives {budget:,} evaluations.",
        (
            "Matched arms rerun just one phase for its actual allocation, with the same "
            "initialization and numeric inertia horizon. The combined matched score is the "
            "lower of the two costs for each seed."
        ),
        (
            "The archive mating arms vary only the bat population handoff. Lower cost is better."
            if handoff
            else "All hybrid arms retain bat state by slot. Lower cost is better."
            if triggered
            else "The two handoff arms use the 1:1 split. Lower cost is better."
        ),
        "",
        (
            "| Dataset | Full arm | Mean cost | Mean bat evaluations | Mean IGA evaluations | "
            "Gain vs best screened standalone | Gain vs matched phases |"
        ),
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for dataset, arms in groups.items():
        costs = {
            arm: {r.metadata["seed"]: r.metadata["best_score"]["cost"] for r in runs}
            for arm, runs in arms.items()
        }
        strongest = min(
            (arm for arm, runs in arms.items() if runs[0].metadata["algorithm"] in ("iba", "iga")),
            key=lambda arm: mean(costs[arm].values()),
        )
        standalone = mean(costs[strongest].values())
        full_arms = {arm: runs for arm, runs in arms.items() if "_matched_" not in arm}
        for arm, runs in full_arms.items():
            cost = mean(costs[arm].values())
            phase_work = [r.metadata.get("phase_evaluations") for r in runs]
            if phase_work[0] is None:
                algorithm = runs[0].metadata["algorithm"]
                phase_work = [
                    {
                        algorithm: r.metadata["evaluations"]
                        - r.metadata["settings"]["population_size"]
                    }
                    for r in runs
                ]
            matched_gain = "—"
            if triggered and runs[0].metadata["algorithm"] == "hybrid":
                assert_phase_pairing(arm, runs, arms)
            if f"{arm}_matched_iba" in costs:
                baseline = mean(
                    min(costs[f"{arm}_matched_{phase}"][seed] for phase in ("iba", "iga"))
                    for seed in costs[arm]
                )
                matched_gain = f"{baseline - cost:+.6f}"
            notes.append(
                f"| {dataset} | {arm} | {cost:.6f} | {mean(w.get('iba', 0) for w in phase_work):.1f} | "
                f"{mean(w.get('iga', 0) for w in phase_work):.1f} | {standalone - cost:+.6f} | {matched_gain} |"
            )
        plotted = (
            {
                arm: runs
                for arm, runs in full_arms.items()
                if "_archive_" in arm or arm in ("iba1_iga1", strongest)
            }
            if handoff
            else full_arms
        )
        write_convergence(output, dataset, plotted)
    if triggered:
        notes.extend(stagnation_diagnostics(groups))
    if refinement:
        notes.extend(refinement_diagnostics(groups))
    if handoff:
        notes.extend(handoff_diagnostics(groups))
    save_report(output, notes, groups)


def refinement_diagnostics(groups):
    notes = [
        "",
        "## Genetic evaluation productivity",
        "",
        (
            "| Dataset | Arm | Cost gain vs unmodified schedule | Valid novel IGA candidates | "
            "Mean novel Hamming distance | Direct IGA gains | Cost gain per 1,000 IGA calls | "
            "Mutation-only matings | Change in IGA gain | Change in IBA gain |"
        ),
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for dataset, arms in groups.items():
        for baseline in arms:
            if f"{baseline}_archive_parent" not in arms:
                continue
            reference = arms[baseline]
            baseline_cost = mean(r.metadata["best_score"]["cost"] for r in reference)
            baseline_gains = mean_phase_gains(reference)
            for arm in (baseline, *(f"{baseline}_{label}" for label in REFINEMENT_OPERATORS)):
                counts, work = Counter(), Counter()
                runs = arms[arm]
                cost = mean(r.metadata["best_score"]["cost"] for r in runs)
                for run in runs:
                    meta = run.metadata
                    work.update(meta["phase_diagnostics"]["iga"])
                    counts["mutation_only"] += meta.get("archive_matings", {}).get(
                        "mutation_only", 0
                    )
                    for event in meta["phase_diagnostics_trace"]:
                        if event["phase"] == 2:
                            counts.update(
                                {
                                    key: event[key]
                                    for key in (
                                        "novel_valid",
                                        "novel_distance_sum",
                                        "novel_distance_count",
                                    )
                                }
                            )
                distance = (
                    f"{counts['novel_distance_sum'] / counts['novel_distance_count']:.2f}"
                    if counts["novel_distance_count"]
                    else "—"
                )
                gains = mean_phase_gains(runs)
                notes.append(
                    f"| {dataset} | {arm} | {baseline_cost - cost:+.6f} | "
                    f"{counts['novel_valid']}/{work['evaluations']} | {distance} | "
                    f"{work['improvements']} | {1000 * work['cost_gain'] / work['evaluations']:.6f} | "
                    f"{counts['mutation_only']} | {gains['iga'] - baseline_gains['iga']:+.6f} | "
                    f"{gains['iba'] - baseline_gains['iba']:+.6f} |"
                )
    notes.extend(
        [
            "",
            "Novel means absent from all earlier evaluations in that run. Hamming distance is measured",
            "against the archive at the start of each genetic phase, after candidate repair.",
            "Phase gain changes are differences in cumulative archive cost reduction from the",
            "unmodified schedule. The two phases share population handoff and random draws.",
        ]
    )
    return notes


def mean_phase_gains(runs):
    return {
        phase: mean(run.metadata["phase_diagnostics"][phase]["cost_gain"] for run in runs)
        for phase in ("iba", "iga")
    }


def handoff_diagnostics(groups):
    notes = [
        "",
        "## Handoff and subsequent bat work",
        "",
        (
            "| Dataset | Archive arm | Mean slots changed per handoff | "
            "Mean state resets per handoff | Direct IGA gain | "
            "Gain in bat sweeps immediately after IGA | Gain in other bat sweeps | "
            "Gain in the first sweep after IGA |"
        ),
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for dataset, arms in groups.items():
        for baseline in arms:
            control_label = f"{baseline}_archive_retain_slots"
            if control_label not in arms:
                continue
            controls = {
                run.metadata["seed"]: run.metadata["phase_diagnostics_trace"]
                for run in arms[control_label]
            }
            for name, runs in arms.items():
                if "_matched_" in name or not name.startswith(f"{baseline}_archive_"):
                    continue
                changed, resets, direct, following, other, first = [], [], [], [], [], []
                for run in runs:
                    meta = run.metadata
                    trace = meta["phase_diagnostics_trace"]
                    assert_first_handoff_prefix(trace, controls[meta["seed"]])
                    transfers = [event["handoff"] for event in trace if event["phase"] == 2]
                    changed.extend(event["changed_slots"] for event in transfers)
                    resets.extend(event["reset_state_slots"] for event in transfers)
                    sweeps = following_bat_sweeps(trace)
                    next_gain = sum(event["archive_gain"] for event in sweeps)
                    following.append(next_gain)
                    if sweeps:
                        first.append(sweeps[0]["archive_gain"])
                    direct.append(meta["phase_diagnostics"]["iga"]["cost_gain"])
                    other.append(meta["phase_diagnostics"]["iba"]["cost_gain"] - next_gain)
                first_gain = f"{mean(first):.6f}" if first else "—"
                notes.append(
                    f"| {dataset} | {name} | {mean(changed):.2f} | {mean(resets):.2f} | "
                    f"{mean(direct):.6f} | {mean(following):.6f} | {mean(other):.6f} | "
                    f"{first_gain} |"
                )
    notes.extend(
        [
            "",
            "Gain is the mean summed archive cost reduction per run in each set of phases.",
            "At the first handoff, incoming population and state digests, archive masks,",
            "evaluation boundaries and RNG states match for each paired seed.",
            "Later phases can diverge in their proposals and number of IGA bursts.",
            "The first-sweep mean uses runs with bat work after IGA. Plots show the handoff",
            "arms, the 1:1 reference, and the strongest screened standalone per matrix.",
        ]
    )
    return notes


def assert_first_handoff_prefix(trace, control):
    phase = next(p for p in trace if p["phase"] == 2)
    baseline = next(p for p in control if p["phase"] == 2)
    comparable = ("start", "end", "archive_mask_before", "archive_mask_after")
    incoming = ("population_before", "state_before", "rng_state")
    if any(phase[key] != baseline[key] for key in comparable) or any(
        phase["handoff"][key] != baseline["handoff"][key] for key in incoming
    ):
        raise ValueError("Handoff arms diverged before the first transfer")


def stagnation_diagnostics(groups):
    notes = [
        "",
        "## Work and direct gains in the triggered genetic phase",
        "",
        (
            "| Dataset | IGA evaluation share by seed | Optional bursts | Reserved bursts | "
            "Repeated IGA evaluations | Direct IGA archive improvements |"
        ),
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for dataset, arms in groups.items():
        shares, counts = [], Counter()
        for run in arms["stagnation"]:
            meta = run.metadata
            allocation = meta["phase_evaluations"]
            shares.append(allocation["iga"] / (meta["evaluations"] - allocation["initialization"]))
            counts.update(event["reason"] for event in meta["phase_events"] if event["phase"] == 2)
            counts.update(meta["phase_diagnostics"]["iga"])
        notes.append(
            f"| {dataset} | {min(shares):.1%}–{max(shares):.1%} | {counts['stagnation']} | "
            f"{counts['budget_reservation']} | {counts['duplicates']}/{counts['evaluations']} | "
            f"{counts['improvements']} |"
        )
    return notes


def assert_phase_pairing(label, runs, arms):
    for phase in ("iba", "iga"):
        control_label = f"{label}_matched_{phase}"
        if control_label not in arms:
            raise ValueError(f"Missing phase control {control_label}")
        controls = {r.metadata["seed"]: r.metadata for r in arms[control_label]}
        for run in runs:
            meta = run.metadata
            control = controls[meta["seed"]]
            if (
                meta["initialization_sha256"] != control["initialization_sha256"]
                or meta["phase_evaluations"][phase] != control["phase_evaluations"][phase]
                or (phase == "iba" and meta["inertia_horizon"] != control["inertia_horizon"])
            ):
                raise ValueError(f"Phase control differs in initial population or work for {label}")


def write_standalone_report(output, groups, digest):
    notes = [
        "# Standalone Wu-oriented operator screen",
        "",
        f"Frozen protocol SHA-256: `{digest}`.",
        "The two ablations each change one setting from the Wu IBA arm.",
        "The Wu and tuned standalone arms use their own operator bundles and population sizes.",
        "",
        "| Dataset | Arm | Mean cost | Gain vs tuned method | Gain vs Wu reference |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for dataset, arms in groups.items():
        costs = {
            arm: mean(r.metadata["best_score"]["cost"] for r in runs) for arm, runs in arms.items()
        }
        for arm, runs in arms.items():
            cost = costs[arm]
            phase = runs[0].metadata["algorithm"]
            notes.append(
                f"| {dataset} | {arm} | {cost:.6f} | {costs[f'tuned_{phase}'] - cost:+.6f} | "
                f"{costs[f'wu_{phase}'] - cost:+.6f} |"
            )
        write_convergence(output, dataset, arms)
    save_report(output, notes, groups)


def save_report(output, notes, groups):
    notes.extend(["", "## Shared convergence plots", ""])
    for dataset in groups:
        notes.append(
            f"- {dataset} [PNG]({dataset}_convergence.png) · [SVG]({dataset}_convergence.svg)"
        )
    notes.extend(["", "[Run-level CSV](summary.csv)"])
    (output / "screen.md").write_text("\n".join(notes) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--replay-only", action="store_true")
    mode.add_argument("--report-only", action="store_true")
    reports = {
        "bat": write_screen_report,
        "allocation": write_allocation_report,
        "standalone": write_standalone_report,
        "stagnation": partial(write_allocation_report, triggered=True),
        "refinement": partial(write_allocation_report, triggered=True, refinement=True),
        "handoff": partial(write_allocation_report, triggered=True, handoff=True),
    }
    parser.add_argument("--stage", choices=reports, default="bat")
    args = parser.parse_args()
    protocol_path = args.output / PROTOCOL.name if args.report_only else PROTOCOL
    raw_protocol = protocol_path.read_bytes()
    protocol = tomllib.loads(raw_protocol.decode("utf-8"))
    digest = hashlib.sha256(raw_protocol).hexdigest()
    execution = protocol["execution"]
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = str(execution["blas_threads"])
    from iga_iba.results import write_json
    from scripts.hybrid_ablation import run_arm

    if args.report_only:
        study = json.loads((args.output / "study.json").read_text(encoding="utf-8"))
        if digest != study["protocol_sha256"]:
            raise ValueError("Saved protocol digest differs from study manifest")
        directories = saved_study_directories(args.output, study)
        groups = load_paired_results(args.output, directories)
        reports[study["stage"]](args.output, groups, digest)
        return

    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / PROTOCOL.name).write_bytes(raw_protocol)
    jobs = [] if args.replay_only else screen_jobs(args.output, protocol, stage=args.stage)
    trials = [
        {"dataset": dataset.name, "arm": label, "config": settings}
        for dataset, label, settings in jobs
    ]
    write_json(
        args.output / "study.json",
        {
            "protocol_sha256": digest,
            "stage": args.stage,
            "allocation_ratios": (
                (1, protocol["development"][args.stage]["fixed_bat_sweeps"])
                if args.stage in SELECTED_ALLOCATION_STAGES
                else ALLOCATIONS
                if args.stage in ("allocation", "stagnation")
                else None
            ),
            "trials": trials,
            "execution": execution,
            "platform": platform.platform(),
            "processor": platform.processor(),
            "logical_cpus": os.cpu_count(),
            "replays": verify_replays(protocol),
        },
    )
    if not args.replay_only:
        with ProcessPoolExecutor(max_workers=execution["workers"]) as pool:
            worker = (
                partial(trace_schedule_arm, trace_handoffs=args.stage == "handoff")
                if args.stage in ADAPTIVE_STUDY_STAGES
                else screen_arm
                if args.stage == "bat"
                else run_arm
            )
            directories = list(pool.map(worker, jobs))
            if args.stage in ADAPTIVE_STUDY_STAGES:
                matched = matched_phase_jobs(jobs)
                write_json(
                    args.output / "matched_trials.json",
                    [
                        {"output": str(path), "arm": label, "config": config}
                        for path, label, config in matched
                    ],
                )
                directories.extend(pool.map(worker, matched))
        groups = load_paired_results(args.output, directories)
        reports[args.stage](args.output, groups, digest)


def saved_study_directories(output, study):
    directories = [output / row["dataset"] / row["arm"] for row in study["trials"]]
    supplemental = output / "supplemental_trials.json"
    if supplemental.is_file():
        trials = json.loads(supplemental.read_text(encoding="utf-8"))
        directories.extend(output / row["dataset"] / row["arm"] for row in trials)
    if study["stage"] in ADAPTIVE_STUDY_STAGES:
        matched = json.loads((output / "matched_trials.json").read_text(encoding="utf-8"))
        for row in matched:
            seed_dir = Path(row["output"])
            directories.append(output / seed_dir.parent.name / seed_dir.name / row["arm"])
    return directories


if __name__ == "__main__":
    main()
