"""Select an experimental hybrid on frozen development cases and exact work budgets."""

import argparse
import csv
import hashlib
import json
import os
import platform
import tomllib
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from pathlib import Path
from statistics import mean, median, pstdev
from uuid import uuid4

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / "configs/optimizer_study.toml"
STANDALONES = ("tuned_iga", "tuned_iba", "wu_iba", "wu_iba_bit_flip")
FINAL_BUDGET = 10000


def read_protocol():
    return tomllib.loads(PROTOCOL.read_text(encoding="utf-8"))


def configurations(protocol):
    from scripts.benchmark_optimizer_variants import standalone_templates
    from scripts.hybrid_ablation import ablation_configs

    base, _ = ablation_configs(FINAL_BUDGET)
    base["iba"]["inertia_horizon"] = protocol["search"]["inertia_horizon"]
    candidates = {}
    families = (
        ("fixed7_slots", "iba_then_iga", "retain_slots"),
        ("stagnation_slots", "stagnation_iba_iga", "retain_slots"),
        ("stagnation_reset", "stagnation_iba_iga", "retain_survivors_reset_new"),
    )
    for family, schedule, policy in families:
        for size in protocol["development"]["retuning"]["population_sizes"]:
            config = deepcopy(base)
            config["search"]["population_size"] = size
            config["hybrid"].update(
                schedule=schedule, state_policy=policy, genetic_parent_policy="archive_roulette"
            )
            if schedule == "iba_then_iga":
                config["hybrid"]["bat_sweeps_per_iga"] = 7
            else:
                config["hybrid"].update(
                    {
                        key: protocol["development"]["stagnation"][key]
                        for key in ("stagnation_sweeps", "cooldown_sweeps")
                    }
                )
            candidates[f"{family}_p{size}"] = config

    changes = (
        ("fixed3_slots_p32_mutation_low", "fixed7_slots_p32", 3, None, 0.025, 0.5),
        ("stagnation_slots_p16_cooldown8", "stagnation_slots_p16", None, 8, 0.2, 0.5),
        ("stagnation_reset_p16_cooldown2", "stagnation_reset_p16", None, 2, 0.025, 2.0),
    )
    for name, source, ratio, cooldown, genetic_rate, bat_multiplier in changes:
        config = deepcopy(candidates[source])
        if ratio is not None:
            config["hybrid"]["bat_sweeps_per_iga"] = ratio
        if cooldown is not None:
            config["hybrid"]["cooldown_sweeps"] = cooldown
        config["iga"]["mutation_probability"] = genetic_rate
        config["iba"]["mutation_probability"] *= bat_multiplier
        candidates[name] = config
    standalones = standalone_templates(protocol, FINAL_BUDGET)
    references = {"current_hybrid": base, **{name: standalones[name] for name in STANDALONES}}
    return candidates, references


def paired_costs(rows):
    grouped = defaultdict(lambda: defaultdict(dict))
    for row in rows:
        dataset, arm, seed = row["dataset"], row["arm"], row["seed"]
        if seed in grouped[dataset][arm]:
            raise ValueError("Duplicate paired trial")
        grouped[dataset][arm][seed] = float(row["cost"])
    return grouped


def relative_gains(rows, names, references):
    fingerprints = defaultdict(set)
    for row in rows:
        if "dataset_fingerprint" in row:
            fingerprints[row["dataset"]].add(row["dataset_fingerprint"])
    if any(len(values) != 1 for values in fingerprints.values()):
        raise ValueError("Cannot rank paired runs with different dataset fingerprints")
    grouped = paired_costs(rows)
    effects = defaultdict(list)
    for dataset, arms in grouped.items():
        required = [*names, *references]
        if any(name not in arms for name in required):
            raise ValueError(f"Missing paired arm on {dataset}")
        seeds = set(arms[required[0]])
        if any(set(arms[name]) != seeds for name in required):
            raise ValueError(f"Missing paired seed on {dataset}")
        reference = min(mean(arms[name].values()) for name in references)
        for name in names:
            effects[name].append((reference - mean(arms[name].values())) / reference)
    return {name: mean(values) for name, values in effects.items()}


def stage_jobs(output, candidates, references, protocol, *, budget, wide):
    dev = protocol["development"]
    matrices = dev["matrix_seeds"] if wide else dev["screen_matrix_seeds"]
    seeds = dev["optimizer_seeds"] if wide else dev["screen_optimizer_seeds"]
    jobs = []
    for name, template in {**references, **candidates}.items():
        for matrix_seed in [*matrices, None]:
            config = deepcopy(template)
            config["search"]["max_evaluations"] = budget
            config["experiment"].update(name=name, seeds=seeds)
            if matrix_seed is None:
                path = ROOT / dev["real_matrix"]
                config["data"].update(source="csv", path=path.as_posix())
                dataset = path.stem
            else:
                config["data"].update(source="synthetic", path="", synthetic_seed=matrix_seed)
                dataset = f"synthetic_{matrix_seed}"
            jobs.append((output / f"stage_{budget}" / dataset, name, config))
    return jobs


def preserve_incomplete_job(output, *, recover):
    if not recover:
        raise ValueError(f"Existing job has incomplete seed coverage in {output}")
    source = output.resolve()
    parent = output.parent.resolve()
    destination = parent / f"{output.name}.incomplete_{uuid4().hex}"
    if source.parent != parent or destination.resolve().parent != parent:
        raise ValueError("Incomplete job must stay within its declared stage directory")
    source.rename(destination)
    print(f"Preserved interrupted job in {destination}", flush=True)


def completed_job(job, *, recover=False):
    from iga_iba.config import resolved_settings
    from iga_iba.data import load_expression, make_synthetic
    from iga_iba.results import dataset_fingerprint, load_experiment

    directory, name, expected = job
    output = directory / name
    if not output.exists():
        return None
    effective_path = output / "effective_config.json"
    if not effective_path.is_file():
        return preserve_incomplete_job(output, recover=recover)
    effective = json.loads(effective_path.read_text(encoding="utf-8"))
    algorithms = expected["experiment"]["algorithms"]
    if len(algorithms) != 1 or effective["experiment"]["algorithms"] != algorithms:
        raise ValueError(f"Existing job has a different algorithm in {output}")
    effective_data, expected_data = dict(effective["data"]), dict(expected["data"])
    for source in (effective_data, expected_data):
        if source["source"] == "csv":
            source["path"] = str(Path(source["path"]).resolve())
    if effective_data != expected_data:
        raise ValueError(f"Existing job has different input data in {output}")
    if effective["experiment"]["seeds"] != expected["experiment"]["seeds"]:
        raise ValueError(f"Existing job has different seed coverage in {output}")
    source = expected["data"]
    requested_data = (
        make_synthetic(seed=source["synthetic_seed"])[0]
        if source["source"] == "synthetic"
        else load_expression(Path(source["path"]))
    )
    expected_settings = resolved_settings(
        expected, requested_data.values.shape, algorithm=algorithms[0]
    )
    if (
        resolved_settings(effective, requested_data.values.shape, algorithm=algorithms[0])
        != expected_settings
    ):
        raise ValueError(f"Existing job has different settings or budget in {output}")
    if not all((output / filename).is_file() for filename in ("manifest.json", "dataset.npz")):
        return preserve_incomplete_job(output, recover=recover)
    data, runs, _ = load_experiment(output)
    if dataset_fingerprint(data) != dataset_fingerprint(requested_data):
        raise ValueError(f"Existing job has a different data fingerprint in {output}")
    for run in runs:
        algorithm = run.metadata["algorithm"]
        measured = run.metadata["settings"]
        settings = resolved_settings(expected, data.values.shape, algorithm=algorithm)
        if (
            measured != settings
            or run.metadata["evaluations"] != expected["search"]["max_evaluations"]
        ):
            raise ValueError(f"Existing job has different settings or budget in {output}")
    seeds = {run.metadata["seed"] for run in runs}
    expected_seeds = set(expected["experiment"]["seeds"])
    if not seeds <= expected_seeds:
        raise ValueError(f"Existing job has different seed coverage in {output}")
    if seeds != expected_seeds or len(runs) != len(expected_seeds):
        return preserve_incomplete_job(output, recover=recover)
    return output


def collect_rows(directories):
    from iga_iba.results import load_experiment

    rows = []
    for directory in directories:
        _, runs, _ = load_experiment(directory)
        for run in runs:
            meta = run.metadata
            phases = meta.get(
                "phase_evaluations",
                {meta["algorithm"]: meta["evaluations"] - meta["settings"]["population_size"]},
            )
            rows.append(
                {
                    "dataset": meta["dataset_id"],
                    "arm": directory.name,
                    "seed": meta["seed"],
                    "algorithm": meta["algorithm"],
                    "cost": meta["best_score"]["cost"],
                    "evaluations": meta["evaluations"],
                    "dataset_fingerprint": meta["dataset_fingerprint"],
                    "cell_jaccard": meta["metrics"]["cell_jaccard"]["value"],
                    "bat_evaluations": phases.get("iba", 0),
                    "iga_evaluations": phases.get("iga", 0),
                    "elapsed_seconds": meta["elapsed_seconds"],
                    **{key: value for key, value in meta["best_score"].items() if key != "cost"},
                }
            )
    return rows


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def export_candidate(path, name, template, protocol):
    config = deepcopy(template)
    config["search"]["max_evaluations"] = protocol["development"]["retuning"]["selection_budget"]
    config["data"].update(source="synthetic", path="", synthetic_seed=42)
    config["experiment"].update(
        name=name,
        seeds=protocol["development"]["optimizer_seeds"],
        output_dir="selected_experiment",
        algorithms=["hybrid"],
    )
    lines = ["# Experimental hybrid selected using development objective cost.", ""]
    for section, values in config.items():
        lines.append(f"[{section}]")
        lines.extend(f"{key} = {json.dumps(value)}" for key, value in values.items())
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def freeze_json(path, value):
    payload = json.dumps(value, indent=2, allow_nan=False) + "\n"
    if path.exists() and json.loads(path.read_text(encoding="utf-8")) != value:
        raise ValueError(f"Saved selection or settings differ in {path}")
    path.write_text(payload, encoding="utf-8")


def run_stage(pool, output, candidates, references, protocol, *, budget, wide):
    from scripts.benchmark_optimizer_variants import trace_schedule_arm

    jobs = stage_jobs(output, candidates, references, protocol, budget=budget, wide=wide)
    freeze_json(
        output / f"trials_{budget}.json",
        [{"directory": str(path), "arm": name, "config": config} for path, name, config in jobs],
    )
    directories, pending = [], []
    for job in jobs:
        complete = completed_job(job, recover=True)
        if complete is None:
            pending.append(job)
        else:
            directories.append(complete)
    directories.extend(pool.map(trace_schedule_arm, pending))
    rows = collect_rows(directories)
    write_csv(output / f"trials_{budget}.csv", rows)
    effects = relative_gains(rows, list(candidates), list(STANDALONES))
    ranking = sorted(candidates, key=lambda name: (-effects[name], name))
    print(
        f"Development at {budget}: {[(name, round(effects[name], 5)) for name in ranking]}",
        flush=True,
    )
    return rows, ranking, effects, jobs, directories


def write_comparison(output, rows, winner, digest):
    grouped = paired_costs(rows)
    notes = [
        "# Hybrid active-parameter development selection",
        "",
        f"Protocol SHA-256 `{digest}`.",
        f"The experimental development selection is `{winner}`.",
        "Each finalist and reference receives 10,000 objective calls per paired case.",
        "The selection uses equal weight per matrix for relative cost against the strongest",
        "standalone seed mean on that matrix. All cases here belong to development.",
        "The current hybrid reference uses the common 624-sweep paper inertia denominator.",
        "",
        "| Dataset | Arm | Mean cost | Median | SD | Gain vs strongest standalone | Wins/ties/losses | Mean cell-Jaccard |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for dataset, arms in grouped.items():
        strongest = min(STANDALONES, key=lambda name: mean(arms[name].values()))
        reference = arms[strongest]
        for arm, costs in arms.items():
            differences = [reference[seed] - cost for seed, cost in costs.items()]
            w = sum(delta > 1e-12 for delta in differences)
            t = sum(abs(delta) <= 1e-12 for delta in differences)
            loss = len(differences) - w - t
            recovery = [
                row["cell_jaccard"]
                for row in rows
                if row["dataset"] == dataset
                and row["arm"] == arm
                and row["cell_jaccard"] is not None
            ]
            recovery_text = f"{mean(recovery):.4f}" if recovery else "—"
            gain = (mean(reference.values()) - mean(costs.values())) / mean(reference.values())
            notes.append(
                f"| {dataset} | {arm} | {mean(costs.values()):.6f} | "
                f"{median(costs.values()):.6f} | {pstdev(costs.values()):.6f} | {gain:+.2%} | "
                f"{w}/{t}/{loss} | {recovery_text} |"
            )
    (output / "selection_report.md").write_text("\n".join(notes) + "\n", encoding="utf-8")


def write_matched_evidence(output, groups, winner, protocol):
    import numpy as np

    effects, recoveries, current_effects = [], [], []
    notes = [
        "",
        "## Selected hybrid against exact phase workloads",
        "",
        (
            "| Dataset | Relative gain vs strongest standalone | Gain vs current hybrid | "
            "Gain vs matched phases | Mean IBA calls | Mean IGA calls | Direct IGA gains |"
        ),
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    detail = []
    for dataset, arms in groups.items():
        strongest = min(
            STANDALONES,
            key=lambda name: mean(r.metadata["best_score"]["cost"] for r in arms[name]),
        )
        candidate = {r.metadata["seed"]: r for r in arms[winner]}
        reference = {r.metadata["seed"]: r for r in arms[strongest]}
        cost = mean(r.metadata["best_score"]["cost"] for r in candidate.values())
        benchmark = mean(r.metadata["best_score"]["cost"] for r in reference.values())
        incumbent = mean(r.metadata["best_score"]["cost"] for r in arms["current_hybrid"])
        matches = {
            phase: {
                r.metadata["seed"]: r.metadata["best_score"]["cost"]
                for r in arms[f"{winner}_matched_{phase}"]
            }
            for phase in ("iba", "iga")
        }
        matched_cost = mean(min(matches["iba"][seed], matches["iga"][seed]) for seed in candidate)
        allocations = [r.metadata["phase_evaluations"] for r in candidate.values()]
        gain = (benchmark - cost) / benchmark
        incumbent_gain = (incumbent - cost) / incumbent
        notes.append(
            f"| {dataset} | {gain:+.2%} | {incumbent_gain:+.2%} | {matched_cost - cost:+.6f} | "
            f"{mean(a['iba'] for a in allocations):.1f} | "
            f"{mean(a['iga'] for a in allocations):.1f} | "
            f"{sum(r.metadata['phase_diagnostics']['iga']['improvements'] for r in candidate.values())} |"
        )
        recovery = None
        if dataset.startswith("synthetic_"):
            recovery = mean(
                candidate[seed].metadata["metrics"]["cell_jaccard"]["value"]
                - reference[seed].metadata["metrics"]["cell_jaccard"]["value"]
                for seed in candidate
            )
            effects.append(gain)
            current_effects.append(incumbent_gain)
            recoveries.append(recovery)
        detail.append(
            {
                "dataset": dataset,
                "strongest_standalone": strongest,
                "relative_gain": gain,
                "relative_gain_vs_current_hybrid": incumbent_gain,
                "absolute_gain_vs_matched_phases": matched_cost - cost,
                "cell_jaccard_difference": recovery,
            }
        )
    rng = np.random.default_rng(protocol["execution"]["bootstrap_seed"])
    effects = np.asarray(effects)
    sampled = rng.choice(effects, size=(protocol["execution"]["bootstrap_resamples"], len(effects)))
    low, high = np.quantile(sampled.mean(axis=1), (0.025, 0.975))
    notes.extend(
        [
            "",
            f"Across the seven synthetic development matrices, mean relative gain is {effects.mean():+.2%}.",
            f"The dataset bootstrap interval is [{low:+.2%}, {high:+.2%}].",
            f"Mean gain versus the current hybrid is {mean(current_effects):+.2%}, and mean",
            f"cell-Jaccard difference versus the strongest standalone is {mean(recoveries):+.4f}.",
            "The interval describes variation on the development cases used for selection.",
            "Fresh evaluation is needed to assess generalization. The real-data row is one",
            "biological pilot and supplies its individual effect.",
            "",
            "The matched benchmark takes the lower cost of independent phase searches per seed.",
            "Each pair has identical scored initialization and its hybrid's exact phase calls.",
            "Initialization is counted once in the combined workload. Search elapsed times in",
            "the CSV come from the parallel diagnostic runs.",
            "",
            "## Shared convergence plots",
            "",
        ]
    )
    for dataset in groups:
        notes.append(
            f"- {dataset} [PNG]({dataset}_convergence.png) · [SVG]({dataset}_convergence.svg)"
        )
    notes.extend(
        ["", "[All final runs](summary.csv) · [Selected configuration](selected_config.toml)"]
    )
    path = output / "selection_report.md"
    path.write_text(path.read_text(encoding="utf-8") + "\n".join(notes) + "\n", encoding="utf-8")
    freeze_json(
        output / "development_evidence.json",
        {
            "status": "development_only",
            "configuration": winner,
            "mean_synthetic_relative_gain": float(effects.mean()),
            "synthetic_dataset_bootstrap": [float(low), float(high)],
            "mean_synthetic_jaccard_difference": mean(recoveries),
            "datasets": detail,
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    raw = PROTOCOL.read_bytes()
    protocol = tomllib.loads(raw.decode("utf-8"))
    digest = hashlib.sha256(raw).hexdigest()
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = str(protocol["execution"]["blas_threads"])
    args.output.mkdir(parents=True, exist_ok=args.resume)
    candidates, references = configurations(protocol)
    freeze_json(args.output / "candidates.json", candidates)
    freeze_json(args.output / "references.json", references)
    freeze_json(
        args.output / "study.json",
        {
            "protocol_sha256": digest,
            "workers": protocol["execution"]["workers"],
            "blas_threads": protocol["execution"]["blas_threads"],
            "platform": platform.platform(),
            "processor": platform.processor(),
            "logical_cpus": os.cpu_count(),
        },
    )
    (args.output / PROTOCOL.name).write_bytes(raw)
    settings = protocol["development"]["retuning"]
    stages = (
        (settings["screen_budget"], settings["refine_count"], False),
        (settings["refine_budget"], settings["finalist_count"], True),
        (settings["selection_budget"], 1, True),
    )
    finalists = candidates
    with ProcessPoolExecutor(max_workers=protocol["execution"]["workers"]) as pool:
        for budget, keep, wide in stages:
            rows, ranking, effects, jobs, directories = run_stage(
                pool, args.output, finalists, references, protocol, budget=budget, wide=wide
            )
            names = ranking[:keep]
            freeze_json(
                args.output / f"selection_{budget}.json",
                {
                    "budget": budget,
                    "ranking": ranking,
                    "relative_gains": effects,
                    "selected": names,
                },
            )
            finalists = {name: candidates[name] for name in names}
        winner = names[0]
        freeze_json(
            args.output / "selected.json",
            {
                "configuration": winner,
                "status": "experimental_development_selection",
                "protocol_sha256": digest,
                "config": candidates[winner],
            },
        )
        export_candidate(args.output / "selected_config.toml", winner, candidates[winner], protocol)
        write_comparison(args.output, rows, winner, digest)

        from scripts.benchmark_optimizer_variants import (
            assert_phase_pairing,
            load_paired_results,
            matched_phase_jobs,
            trace_schedule_arm,
            write_convergence,
        )

        chosen_jobs = [job for job in jobs if job[1] == winner]
        matched = matched_phase_jobs(chosen_jobs)
        freeze_json(
            args.output / "matched_trials.json",
            [
                {"directory": str(path), "arm": name, "config": config}
                for path, name, config in matched
            ],
        )
        matched_directories, pending = [], []
        for job in matched:
            complete = completed_job(job, recover=True)
            if complete is None:
                pending.append(job)
            else:
                matched_directories.append(complete)
        matched_directories.extend(pool.map(trace_schedule_arm, pending))
        groups = load_paired_results(args.output, [*directories, *matched_directories])
        for dataset, arms in groups.items():
            assert_phase_pairing(winner, arms[winner], arms)
            write_convergence(
                args.output,
                dataset,
                {name: runs for name, runs in arms.items() if "_matched_" not in name},
            )
        write_matched_evidence(args.output, groups, winner, protocol)
    print(f"Experimental development winner: {winner}", flush=True)


if __name__ == "__main__":
    main()
