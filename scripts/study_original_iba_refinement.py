"""Controlled genetic-refinement studies on original IBA."""

import argparse
import base64
import hashlib
import json
import os
import tomllib
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from html import escape
from pathlib import Path
from statistics import mean, median, pstdev

ROOT = Path(__file__).resolve().parents[1]


def configurations(budget, *, comparison="clock"):
    from iga_iba.config import load_config

    if type(budget) is not int or budget < 500:
        raise ValueError("The refinement budget must be an integer of at least 500")
    if comparison not in ("clock", "support_edit"):
        raise ValueError("Unsupported refinement comparison")
    baseline = load_config(ROOT / "configs/hybrid_original_iba_parity.toml")
    size = baseline["search"]["population_size"]
    horizon = (budget - size + size - 1) // size
    baseline["search"].update(max_evaluations=budget, max_generations=max(500, horizon))
    baseline["experiment"]["algorithms"] = ["hybrid"]
    baseline["iba"]["inertia_horizon"] = horizon
    enabled = deepcopy(baseline)
    enabled["hybrid"].update(
        iga_enabled=True,
        schedule="stagnation_iba_iga",
        genetic_parent_policy="archive_roulette",
        state_policy="retain_survivors_reset_new",
        stagnation_sweeps=8,
        cooldown_sweeps=4,
    )
    if comparison == "support_edit":
        edited = deepcopy(enabled)
        edited["hybrid"]["support_edit_probability"] = 0.25
        return {"iba_only": baseline, "iga_fixed_horizon": enabled, "iga_support_edit25": edited}
    reachable = deepcopy(enabled)
    reachable["iba"].pop("inertia_horizon")
    return {"iba_only": baseline, "iga_fixed_horizon": enabled, "iga_reachable_horizon": reachable}


def make_jobs(output, arms):
    protocol = tomllib.loads((ROOT / "configs/optimizer_study.toml").read_text(encoding="utf-8"))
    development = protocol["development"]
    jobs = []
    for matrix_seed in [*development["screen_matrix_seeds"], None]:
        for label, template in arms.items():
            config = deepcopy(template)
            config["experiment"].update(name=label, seeds=development["screen_optimizer_seeds"])
            if matrix_seed is None:
                path = ROOT / development["real_matrix"]
                config["data"].update(source="csv", path=path.as_posix())
                dataset = path.stem
            else:
                config["data"]["synthetic_seed"] = matrix_seed
                dataset = f"synthetic_{matrix_seed}"
            jobs.append((output / dataset, label, config))
    return jobs


def control_jobs(jobs):
    from iga_iba.results import load_experiment
    from scripts.benchmark_optimizer_variants import phase_control

    controls = []
    for directory, label, template in jobs:
        phases = template.get("hybrid", {})
        if template["experiment"]["algorithms"] != ["hybrid"] or not (
            phases.get("iga_enabled") and phases.get("iba_enabled")
        ):
            continue
        _, runs, _ = load_experiment(directory / label)
        for run in runs:
            meta = run.metadata
            for phase in ("iba", "iga"):
                config = phase_control(
                    template,
                    phase,
                    meta["phase_evaluations"]["initialization"] + meta["phase_evaluations"][phase],
                )
                if phase == "iba":
                    # Freeze the full run's clock before changing its work allocation.
                    config["iba"]["inertia_horizon"] = meta["inertia_horizon"]
                arm = f"{label}_matched_{phase}"
                config["experiment"].update(name=arm, seeds=[meta["seed"]])
                controls.append((directory / f"seed_{meta['seed']}", arm, config))
    return controls


def execute(pool, jobs):
    from scripts.benchmark_optimizer_variants import trace_schedule_arm
    from scripts.tune_optimizer_variants import completed_job

    pending = [job for job in jobs if completed_job(job, recover=True) is None]
    list(pool.map(trace_schedule_arm, pending))


def summarize(groups, *, candidate="iga_reachable_horizon"):
    enabled = ("iga_fixed_horizon", candidate)
    rows, effects = [], []
    for dataset, arms in groups.items():
        baseline = {r.metadata["seed"]: r for r in arms["iba_only"]}
        baseline_cost = mean(r.metadata["best_score"]["cost"] for r in baseline.values())
        reference = {r.metadata["seed"]: r for r in arms["iga_fixed_horizon"]}
        reference_cost = mean(r.metadata["best_score"]["cost"] for r in reference.values())
        for label in ("iba_only", *enabled):
            runs = arms[label]
            costs = [r.metadata["best_score"]["cost"] for r in runs]
            differences = [
                baseline[r.metadata["seed"]].metadata["best_score"]["cost"]
                - r.metadata["best_score"]["cost"]
                for r in runs
            ]
            recovery = [r.metadata["metrics"]["cell_jaccard"]["value"] for r in runs]
            matched = None
            if label in enabled:
                phase_runs = {
                    phase: {r.metadata["seed"]: r for r in arms[f"{label}_matched_{phase}"]}
                    for phase in ("iba", "iga")
                }
                matched = mean(
                    min(
                        phase_runs[phase][r.metadata["seed"]].metadata["best_score"]["cost"]
                        for phase in phase_runs
                    )
                    - r.metadata["best_score"]["cost"]
                    for r in runs
                )
            row = {
                "dataset": dataset,
                "arm": label,
                "mean_cost": mean(costs),
                "median_cost": median(costs),
                "sd_cost": pstdev(costs),
                "relative_gain_vs_iba_only": (baseline_cost - mean(costs)) / baseline_cost,
                "paired_mean_cost_gain": mean(differences),
                "wins": sum(d > 1e-12 for d in differences),
                "ties": sum(abs(d) <= 1e-12 for d in differences),
                "losses": sum(d < -1e-12 for d in differences),
                "mean_cell_jaccard": mean(recovery)
                if all(v is not None for v in recovery)
                else None,
                "mean_matched_phase_cost_gain": matched,
                "inertia_horizon": runs[0].metadata["inertia_horizon"],
            }
            if candidate == "iga_support_edit25":
                deltas = [
                    reference[r.metadata["seed"]].metadata["best_score"]["cost"]
                    - r.metadata["best_score"]["cost"]
                    for r in runs
                ]
                reference_recovery = [
                    reference[r.metadata["seed"]].metadata["metrics"]["cell_jaccard"]["value"]
                    for r in runs
                ]
                row.update(
                    relative_gain_vs_permutation=(reference_cost - mean(costs)) / reference_cost,
                    paired_mean_cost_gain_vs_permutation=mean(deltas),
                    wins_vs_permutation=sum(d > 1e-12 for d in deltas),
                    ties_vs_permutation=sum(abs(d) <= 1e-12 for d in deltas),
                    losses_vs_permutation=sum(d < -1e-12 for d in deltas),
                    mean_recovery_gain_vs_permutation=mean(
                        a - b for a, b in zip(recovery, reference_recovery, strict=True)
                    )
                    if all(v is not None for v in [*recovery, *reference_recovery])
                    else None,
                )
            for component in (
                "gene_count",
                "condition_count",
                "mean_correlation",
                "correlation_std",
                "gene_penalty",
                "condition_penalty",
            ):
                key = "mean_correlation" if component == "mean_correlation" else f"mean_{component}"
                row[key] = mean(r.metadata["best_score"][component] for r in runs)
            for phase in ("iba", "iga"):
                for metric in ("evaluations", "duplicates", "improvements", "cost_gain"):
                    row[f"mean_{phase}_{metric}"] = mean(
                        r.metadata["phase_diagnostics"][phase][metric] for r in runs
                    )
                code = 1 if phase == "iba" else 2
                row[f"mean_{phase}_novel_valid"] = mean(
                    sum(
                        event["novel_valid"]
                        for event in r.metadata["phase_diagnostics_trace"]
                        if event["phase"] == code
                    )
                    for r in runs
                )
                row[f"mean_{phase}_duplicate_fraction"] = (
                    mean(
                        r.metadata["phase_diagnostics"][phase]["duplicates"]
                        / r.metadata["phase_diagnostics"][phase]["evaluations"]
                        for r in runs
                    )
                    if label in enabled or phase == "iba"
                    else None
                )
            rows.append(row)
        fixed_cost = mean(r.metadata["best_score"]["cost"] for r in arms["iga_fixed_horizon"])
        reachable_cost = mean(r.metadata["best_score"]["cost"] for r in arms[candidate])
        if candidate == "iga_support_edit25":
            effects.append(
                {
                    "dataset": dataset,
                    "fixed_horizon_gain_vs_iba_only": (baseline_cost - fixed_cost) / baseline_cost,
                    "support_edit_gain_vs_iba_only": (baseline_cost - reachable_cost)
                    / baseline_cost,
                    "support_edit_gain_vs_permutation": (fixed_cost - reachable_cost) / fixed_cost,
                }
            )
            continue
        effects.append(
            {
                "dataset": dataset,
                "fixed_horizon_gain_vs_iba_only": (baseline_cost - fixed_cost) / baseline_cost,
                "reachable_horizon_gain_vs_iba_only": (baseline_cost - reachable_cost)
                / baseline_cost,
                "reachable_horizon_gain_vs_fixed_horizon": (fixed_cost - reachable_cost)
                / fixed_cost,
            }
        )
    return rows, effects


def validate_saved_job(job, dataset_spec):
    """Check frozen trial expectations using saved data, without reading a source CSV."""
    from iga_iba.config import resolved_settings
    from iga_iba.results import load_experiment

    directory, label, expected = job
    data, runs, manifest = load_experiment(directory / label)
    if (
        manifest["dataset_fingerprint"] != dataset_spec["fingerprint"]
        or list(data.values.shape) != dataset_spec["shape"]
    ):
        raise ValueError(f"Saved matrix differs from frozen input for {label}")
    seeds = expected["experiment"]["seeds"]
    if len(runs) != len(seeds) or {r.metadata["seed"] for r in runs} != set(seeds):
        raise ValueError(f"Saved seeds differ from frozen coverage for {label}")
    algorithm = expected["experiment"]["algorithms"][0]
    settings = resolved_settings(expected, data.values.shape, algorithm=algorithm)
    if any(
        r.metadata["algorithm"] != algorithm
        or r.metadata["settings"] != settings
        or r.metadata["evaluations"] != expected["search"]["max_evaluations"]
        for r in runs
    ):
        raise ValueError(f"Saved settings or budget differ from frozen trial for {label}")


def report(output, jobs, controls):
    from iga_iba.plots import plot_heatmap
    from iga_iba.results import load_experiment
    from scripts.benchmark_optimizer_variants import (
        assert_phase_pairing,
        load_paired_results,
        write_convergence,
    )
    from scripts.tune_optimizer_variants import freeze_json, write_csv

    frozen = json.loads((output / "study.json").read_text(encoding="utf-8"))
    datasets = frozen["datasets"]
    comparison = frozen.get("comparison", "clock")
    if comparison not in ("clock", "support_edit"):
        raise ValueError("Unsupported frozen refinement comparison")
    editing = comparison == "support_edit"
    candidate = "iga_support_edit25" if editing else "iga_reachable_horizon"
    enabled = ("iga_fixed_horizon", candidate)
    for job in [*jobs, *controls]:
        source = job[2]["data"]
        key = (
            f"synthetic_{source['synthetic_seed']}"
            if source["source"] == "synthetic"
            else Path(source["path"]).stem
        )
        validate_saved_job(job, datasets[key])
    directories = [directory / label for directory, label, _ in [*jobs, *controls]]
    groups = load_paired_results(output, directories, render_heatmaps=False)
    for dataset, arms in groups.items():
        for seed in {r.metadata["seed"] for r in arms["iba_only"]}:
            if (
                len(
                    {
                        r.metadata["initialization_sha256"]
                        for runs in arms.values()
                        for r in runs
                        if r.metadata["seed"] == seed
                    }
                )
                != 1
            ):
                raise ValueError("Initial scored populations differ between study arms")
        for label in enabled:
            assert_phase_pairing(label, arms[label], arms)
        write_convergence(output, dataset, {name: arms[name] for name in ("iba_only", *enabled)})
    rows, effects = summarize(groups, candidate=candidate)
    write_csv(output / "comparison.csv", rows)
    freeze_json(output / "analysis.json", effects)
    notes = [
        "# Original IBA support-edit development study"
        if editing
        else "# Original IBA genetic-refinement development study",
        "",
        f"Positive gain means lower cost. Full arms use {jobs[0][2]['search']['max_evaluations']:,} evaluations, 50 bats, uniform initialization and seeds 0/11/29.",
        "The fixed-horizon hybrid versus IBA-only contrast holds the bounded bat clock fixed.",
        "The support-edit contrast changes only the per-child mutation mixture: 25% one-bit gene/condition edit after repair; otherwise the original adaptive permutation mutation. The branch bypasses that child's permutation gate."
        if editing
        else "The reachable-horizon contrast changes only that denominator policy in the enabled hybrid.",
        "The mutation contrast holds mating, handoff, bat settings, budget and horizon fixed. Mutations consume different RNG draws; paired seeds preserve initialization, not identical later trajectories."
        if editing
        else "Genetic refinement includes mating, handoff, RNG consumption and displaced bat work.",
        "Matched-phase gain compares each seed with the better independent phase at its actual work.",
        "Their identical scored initialization is proved by hashes; this diagnostic is separate",
        "from the equal-total-work comparison. These are development cases, not a new holdout.",
        "",
        "| Matrix | Arm | Mean cost | Gain vs IBA-only | W/T/L | Gain vs matched phases | Bat clock | Mean IGA calls | IGA repeats | Direct IGA gains |",
        "| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    body_rows = []
    for row in rows:
        matched = row["mean_matched_phase_cost_gain"]
        delta = "—" if matched is None else f"{matched:+.6f}"
        repeated = row["mean_iga_duplicate_fraction"]
        repeats = "—" if repeated is None else f"{repeated:.2%}"
        notes.append(
            f"| {row['dataset']} | {row['arm']} | {row['mean_cost']:.6f} | {row['relative_gain_vs_iba_only']:+.2%} | {row['wins']}/{row['ties']}/{row['losses']} | {delta} | {row['inertia_horizon']} | {row['mean_iga_evaluations']:.1f} | {repeats} | {row['mean_iga_improvements']:.2f} |"
        )
        body_rows.append(
            f"<tr><td>{escape(row['dataset'])}</td><td>{escape(row['arm'])}</td><td>{row['mean_cost']:.6f}</td><td>{row['relative_gain_vs_iba_only']:+.2%}</td><td>{row['wins']}/{row['ties']}/{row['losses']}</td><td>{delta}</td><td>{row['inertia_horizon']}</td><td>{row['mean_iga_evaluations']:.1f}</td><td>{repeats}</td><td>{row['mean_iga_improvements']:.2f}</td></tr>"
        )
    fixed_rows = [r for r in rows if r["arm"] == "iga_fixed_horizon"]
    synthetic_gain = mean(
        r["relative_gain_vs_iba_only"] for r in fixed_rows if r["dataset"].startswith("synthetic_")
    )
    real_gain = next(
        r["relative_gain_vs_iba_only"]
        for r in fixed_rows
        if not r["dataset"].startswith("synthetic_")
    )
    finding = f"At the common bat clock, mean synthetic cost gain is {synthetic_gain:+.3%}; CDC15 gain is {real_gain:+.3%}. These small development differences establish no hybrid advantage or equivalence. Three synthetic matrices and one biological pilot do not support a broad superiority claim."
    mutation_html = ""
    if editing:
        edited_rows = [r for r in rows if r["arm"] == candidate]
        permutation_rows = {r["dataset"]: r for r in fixed_rows}
        synthetic = [r for r in edited_rows if r["dataset"].startswith("synthetic_")]
        mutation_gain = mean(r["relative_gain_vs_permutation"] for r in synthetic)
        recovery_gain = mean(r["mean_recovery_gain_vs_permutation"] for r in synthetic)
        pilot_gain = next(
            r["relative_gain_vs_permutation"]
            for r in edited_rows
            if not r["dataset"].startswith("synthetic_")
        )
        finding = f"Compared with permutation mutation, the 25% edit mixture gives mean synthetic cost gain {mutation_gain:+.3%}, CDC15 gain {pilot_gain:+.3%}, and mean synthetic cell-Jaccard change {recovery_gain:+.4f}. These are development observations; novelty alone is insufficient for recommending a method. No default is promoted and fresh validation is required."
        notes.extend(
            [
                "",
                "## Support edit versus permutation",
                "",
                "Mean novel valid IGA masks count first-seen valid masks. The table shows permutation → edit.",
                "",
                "| Matrix | Cost gain | Paired cost gain | W/T/L | Cell-Jaccard change | Mean novel valid IGA masks |",
                "| --- | ---: | ---: | --- | ---: | ---: |",
            ]
        )
        mutation_html = (
            "<h2>Support edit versus permutation</h2>"
            "<p>Mean novel valid IGA masks count first-seen valid masks. The table shows permutation → edit.</p>"
            "<table><tr><th>Matrix</th><th>Cost gain</th><th>Paired cost gain</th><th>W/T/L</th>"
            "<th>Cell-Jaccard change</th><th>Mean novel valid IGA masks</th></tr>"
        )
        for row in edited_rows:
            before = permutation_rows[row["dataset"]]["mean_iga_novel_valid"]
            after = row["mean_iga_novel_valid"]
            novelty = f"{before:.1f} → {after:.1f}"
            recovery = row["mean_recovery_gain_vs_permutation"]
            recovery_text = "unavailable" if recovery is None else f"{recovery:+.4f}"
            wtl = f"{row['wins_vs_permutation']}/{row['ties_vs_permutation']}/{row['losses_vs_permutation']}"
            notes.append(
                f"| {row['dataset']} | {row['relative_gain_vs_permutation']:+.2%} | {row['paired_mean_cost_gain_vs_permutation']:+.6f} | {wtl} | {recovery_text} | {novelty} |"
            )
            mutation_html += f"<tr><td>{escape(row['dataset'])}</td><td>{row['relative_gain_vs_permutation']:+.2%}</td><td>{row['paired_mean_cost_gain_vs_permutation']:+.6f}</td><td>{wtl}</td><td>{recovery_text}</td><td>{novelty}</td></tr>"
        mutation_html += "</table>"
    notes.extend(
        [
            "",
            finding,
            "",
            "IGA calls, repeat fractions and direct gains are means across seeds. Direct gains count strict archive improvements within IGA; they do not isolate effects on later bat proposals.",
        ]
    )
    panels = []

    def embedded(path, caption):
        payload = base64.b64encode(path.read_bytes()).decode("ascii")
        return f'<figure><img alt="{escape(caption)}" src="data:image/png;base64,{payload}"><figcaption>{escape(caption)}</figcaption></figure>'

    for dataset in groups:
        panels.append(embedded(output / f"{dataset}_convergence.png", dataset))
        notes.append(f"\n[{dataset} shared convergence]({dataset}_convergence.png)")
    real_directory = next(
        directory for directory, _, config in jobs if config["data"]["source"] == "csv"
    )
    for label in ("iba_only", *enabled):
        directory = real_directory / label
        data, runs, _ = load_experiment(directory)
        run = next(r for r in runs if r.metadata["seed"] == 11)
        plot_heatmap(data, run, directory / "figures", label=label)
        panels.append(
            embedded(
                directory / "figures" / f"{run.metadata['run_id']}_heatmap.png",
                f"CDC15 · {label} · seed 11",
            )
        )
    notes.extend(
        [
            "",
            "Objective: 1 − mean signed pairwise Pearson + population correlation SD + 1/genes + 10/conditions.",
            "Synthetic recovery is cell-Jaccard; real recovery is unavailable. W/T/L uses a 1e-12 tie tolerance.",
            "CSV tables preserve objective components, dimensions, recovery, phase costs, improvements and duplicates.",
            "Search timings include diagnostic observers and worker contention; no speed advantage is claimed.",
            "No parameters were tuned in this comparison and no default was promoted.",
            "",
            "[Comparisons](comparison.csv) · [Per-run data](summary.csv) · "
            + (
                "[Mutation effects](analysis.json)"
                if editing
                else "[Horizon effects](analysis.json)"
            ),
        ]
    )
    markdown = "\n".join(notes) + "\n"
    (output / "report.md").write_text(markdown, encoding="utf-8")
    text = '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Original IBA genetic refinement</title><style>body{font:16px system-ui,sans-serif;max-width:1250px;margin:32px auto;padding:0 20px;color:#172033}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:13px}td,th{padding:8px;border-bottom:1px solid #ddd;text-align:left}figure{margin:28px 0}</style><h1>Original IBA genetic-refinement development study</h1>'
    text += "".join(f"<p>{escape(line)}</p>" for line in notes[2:9])
    text += (
        "<table><tr><th>Matrix</th><th>Arm</th><th>Mean cost</th><th>Gain vs IBA-only</th><th>W/T/L</th><th>Gain vs matched phases</th><th>Bat clock</th><th>Mean IGA calls</th><th>IGA repeats</th><th>Direct IGA gains</th></tr>"
        + "".join(body_rows)
        + "</table>"
    )
    text += f"<p>{escape(finding)}</p><p>Genetic calls, repeats and direct archive gains are means across seeds. Direct IGA gains do not isolate effects on later bat proposals.</p>"
    text += mutation_html
    text += "".join(panels) + "".join(f"<p>{escape(line)}</p>" for line in notes[-7:-2])
    text += '<p><a href="comparison.csv">Comparisons</a> · <a href="summary.csv">Per-run data</a> · <a href="analysis.json">Horizon effects</a></p></html>'
    if editing:
        text = (
            text.replace("Original IBA genetic refinement", "Original IBA support-edit study")
            .replace(
                "Original IBA genetic-refinement development study",
                "Original IBA support-edit development study",
            )
            .replace("Horizon effects", "Mutation effects")
        )
    (output / "report.html").write_text(text, encoding="utf-8")
    return effects


def serialize_jobs(output, jobs):
    return [
        {"dataset": directory.relative_to(output).as_posix(), "arm": label, "config": config}
        for directory, label, config in jobs
    ]


def read_jobs(output, filename):
    return [
        (output / row["dataset"], row["arm"], row["config"])
        for row in json.loads((output / filename).read_text(encoding="utf-8"))
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--budget", type=int, default=10000)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--report-only", action="store_true")
    parser.add_argument("--comparison", choices=("clock", "support_edit"), default="clock")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    if args.report_only:
        report(
            args.output,
            read_jobs(args.output, "trials.json"),
            read_jobs(args.output, "matched_trials.json"),
        )
        return
    from iga_iba.data import load_expression, make_synthetic
    from iga_iba.results import dataset_fingerprint
    from scripts.tune_optimizer_variants import freeze_json

    arms = configurations(args.budget, comparison=args.comparison)
    jobs = make_jobs(args.output, arms)
    datasets = {}
    for directory, _, config in jobs:
        if directory.name in datasets:
            continue
        data = (
            make_synthetic(seed=config["data"]["synthetic_seed"])[0]
            if config["data"]["source"] == "synthetic"
            else load_expression(Path(config["data"]["path"]))
        )
        datasets[directory.name] = {
            "shape": list(data.values.shape),
            "fingerprint": dataset_fingerprint(data),
        }
    args.output.mkdir(parents=True, exist_ok=args.resume)
    source = hashlib.sha256()
    for path in sorted((ROOT / "src/iga_iba").rglob("*.py")):
        source.update(path.relative_to(ROOT).as_posix().encode())
        source.update(path.read_bytes())
    metadata = {
        "budget": args.budget,
        "arms": arms,
        "algorithm_source_sha256": source.hexdigest(),
        "scope": "development only",
        "blas_threads": 1,
        "datasets": datasets,
        "protocol_sha256": hashlib.sha256(
            (ROOT / "configs/optimizer_study.toml").read_bytes()
        ).hexdigest(),
    }
    if args.comparison != "clock":
        metadata["comparison"] = args.comparison
    freeze_json(args.output / "study.json", metadata)
    freeze_json(args.output / "trials.json", serialize_jobs(args.output, jobs))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        execute(pool, jobs)
        controls = control_jobs(jobs)
        freeze_json(args.output / "matched_trials.json", serialize_jobs(args.output, controls))
        execute(pool, controls)
    effects = report(args.output, jobs, controls)
    print(json.dumps(effects, indent=2), flush=True)
    print(f"Development report: {args.output / 'report.html'}", flush=True)


if __name__ == "__main__":
    main()
