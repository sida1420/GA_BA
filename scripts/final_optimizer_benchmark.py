"""Frozen holdout comparison, larger-budget sensitivity, and portable offline report."""

import argparse
import base64
import csv
import hashlib
import json
import os
import platform
import tomllib
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from html import escape
from itertools import combinations
from pathlib import Path
from statistics import mean, median, pstdev
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
DEVELOPMENT = ROOT / "results/optimizer_study/active_retuning"
SENSITIVITY_SEEDS = [7, 17]
SENSITIVITY_CONTROLS = {
    "ga",
    "ba",
    "tuned_iga",
    "tuned_iba",
    "wu_iba",
    "wu_iba_bit_flip",
    "current_hybrid",
    "selected_hybrid",
}


def at_budget(template, budget):
    config = deepcopy(template)
    horizon = (budget - 16 + 15) // 16
    config["search"].update(max_evaluations=budget, max_generations=horizon)
    if "iba" in config and config["iba"]["inertia_schedule"] == "paper_arctan":
        config["iba"]["inertia_horizon"] = horizon
    return config


def frozen_inputs():
    from iga_iba.config import load_config
    from iga_iba.data import load_expression, make_synthetic
    from iga_iba.results import dataset_fingerprint

    protocol = tomllib.loads((ROOT / "configs/optimizer_study.toml").read_text(encoding="utf-8"))
    configs = json.loads((DEVELOPMENT / "references.json").read_text(encoding="utf-8"))
    configs["selected_hybrid"] = load_config(DEVELOPMENT / "selected_config.toml")
    sources = {
        "ga": ("ga_ba_baseline", "ga"),
        "ba": ("ga_ba_baseline", "ba"),
        "original_iga": ("ga_iga_comparison", "iga"),
        "original_iba": ("ba_iba_comparison", "iba"),
        "wu_iga": ("iga_wu_ref", "iga"),
        "wu_hybrid": ("hybrid_wu_ref", "hybrid"),
    }
    for label, (filename, algorithm) in sources.items():
        config = load_config(ROOT / "configs" / f"{filename}.toml")
        config["experiment"]["algorithms"] = [algorithm]
        configs[label] = config
    datasets = []
    for seed in protocol["holdout"]["matrix_seeds"]:
        data, _ = make_synthetic(seed=seed)
        datasets.append(
            {
                "name": f"synthetic_{seed}",
                "domain": "synthetic",
                "matrix_seed": seed,
                "path": "",
                "shape": list(data.values.shape),
                "fingerprint": dataset_fingerprint(data),
            }
        )
    for accession in protocol["holdout"]["real_accessions"]:
        path = ROOT / "data" / f"{accession.lower()}_orf256.csv"
        provenance = json.loads(path.with_suffix(".provenance.json").read_text(encoding="utf-8"))
        data = load_expression(path)
        fingerprint = dataset_fingerprint(data)
        if (
            hashlib.sha256(path.read_bytes()).hexdigest() != provenance["processed_sha256"]
            or fingerprint != provenance["dataset_fingerprint"]
        ):
            raise ValueError(f"Holdout matrix differs from frozen provenance for {accession}")
        datasets.append(
            {
                "name": path.stem,
                "domain": "real",
                "matrix_seed": None,
                "path": path.as_posix(),
                "shape": list(data.values.shape),
                "fingerprint": fingerprint,
                "processed_sha256": provenance["processed_sha256"],
            }
        )
    if set(protocol["holdout"]["matrix_seeds"]) & set(protocol["development"]["matrix_seeds"]):
        raise ValueError("Holdout and development matrix seeds overlap")
    return protocol, configs, datasets


def make_jobs(output, configs, datasets, *, budget, seeds):
    jobs = []
    for label, template in configs.items():
        for dataset in datasets:
            config = at_budget(template, budget)
            config["experiment"].update(name=label, seeds=seeds)
            config["data"].update(
                source="synthetic" if dataset["domain"] == "synthetic" else "csv",
                path=dataset["path"],
                synthetic_seed=dataset["matrix_seed"] or 42,
            )
            jobs.append((output / dataset["name"], label, config))
    return jobs


def run_jobs(pool, jobs):
    from scripts.benchmark_optimizer_variants import trace_schedule_arm
    from scripts.tune_optimizer_variants import completed_job

    directories, pending = [], []
    for job in jobs:
        previous = completed_job(job, recover=True)
        if previous is None:
            pending.append(job)
        else:
            directories.append(previous)
    directories.extend(pool.map(trace_schedule_arm, pending))
    return directories


def standalone_labels(groups):
    return [
        name
        for name, runs in groups.items()
        if "_matched_" not in name and runs[0].metadata["algorithm"] != "hybrid"
    ]


def primary_statistics(groups, protocol):
    import numpy as np

    from iga_iba.metrics import cell_jaccard

    rows, comparisons = [], []
    canonical_names = [
        *(f"synthetic_40x12_seed_{seed}" for seed in protocol["holdout"]["matrix_seeds"]),
        *(f"{accession.lower()}_orf256" for accession in protocol["holdout"]["real_accessions"]),
    ]
    order = {name: index for index, name in enumerate(canonical_names)}
    for dataset in sorted(groups, key=lambda name: (order.get(name, len(order)), name)):
        arms = groups[dataset]
        names = standalone_labels(arms)
        strongest = min(
            names, key=lambda name: mean(r.metadata["best_score"]["cost"] for r in arms[name])
        )
        reference = {r.metadata["seed"]: r for r in arms[strongest]}
        benchmark = mean(r.metadata["best_score"]["cost"] for r in reference.values())
        old_cost = mean(r.metadata["best_score"]["cost"] for r in arms["current_hybrid"])
        for label, runs in arms.items():
            if "_matched_" in label:
                continue
            costs = [r.metadata["best_score"]["cost"] for r in runs]
            deltas = [
                reference[r.metadata["seed"]].metadata["best_score"]["cost"]
                - r.metadata["best_score"]["cost"]
                for r in runs
            ]
            recovery = [r.metadata["metrics"]["cell_jaccard"]["value"] for r in runs]
            shape = runs[0].metadata["dataset_shape"]
            stability = mean(
                cell_jaccard(a.biclusters[0], b.biclusters[0]) for a, b in combinations(runs, 2)
            )
            row = {
                "dataset": dataset,
                "arm": label,
                "strongest_standalone": strongest,
                "mean_cost": mean(costs),
                "median_cost": median(costs),
                "sd_cost": pstdev(costs),
                "relative_gain": (benchmark - mean(costs)) / benchmark,
                "paired_mean_cost_gain": mean(deltas),
                "wins": sum(delta > 1e-12 for delta in deltas),
                "ties": sum(abs(delta) <= 1e-12 for delta in deltas),
                "losses": sum(delta < -1e-12 for delta in deltas),
                "mean_genes": mean(r.metadata["best_score"]["gene_count"] for r in runs),
                "mean_conditions": mean(r.metadata["best_score"]["condition_count"] for r in runs),
                "mean_correlation": mean(
                    r.metadata["best_score"]["mean_correlation"] for r in runs
                ),
                "mean_correlation_std": mean(
                    r.metadata["best_score"]["correlation_std"] for r in runs
                ),
                "mean_gene_penalty": mean(r.metadata["best_score"]["gene_penalty"] for r in runs),
                "mean_condition_penalty": mean(
                    r.metadata["best_score"]["condition_penalty"] for r in runs
                ),
                "mean_cell_coverage": mean(
                    len(r.biclusters[0].rows) * len(r.biclusters[0].columns) / (shape[0] * shape[1])
                    for r in runs
                ),
                "mean_stability_cell_jaccard": stability,
                "mean_cell_jaccard": mean(recovery) if recovery[0] is not None else None,
                "parallel_mean_search_seconds": mean(r.metadata["elapsed_seconds"] for r in runs),
            }
            rows.append(row)
            if label == "selected_hybrid":
                matched = {
                    phase: {
                        r.metadata["seed"]: r.metadata["best_score"]["cost"]
                        for r in arms[f"selected_hybrid_matched_{phase}"]
                    }
                    for phase in ("iba", "iga")
                }
                matched_cost = mean(
                    min(matched["iba"][r.metadata["seed"]], matched["iga"][r.metadata["seed"]])
                    for r in runs
                )
                reference_recovery = [
                    r.metadata["metrics"]["cell_jaccard"]["value"] for r in reference.values()
                ]
                comparisons.append(
                    {
                        "dataset": dataset,
                        "domain": ("synthetic" if dataset.startswith("synthetic_") else "real"),
                        "strongest_standalone": strongest,
                        "cost": mean(costs),
                        "relative_gain": row["relative_gain"],
                        "relative_gain_vs_current": (old_cost - mean(costs)) / old_cost,
                        "absolute_gain_vs_matched": matched_cost - mean(costs),
                        "recovery_difference": (
                            mean(recovery) - mean(reference_recovery)
                            if recovery[0] is not None
                            else None
                        ),
                    }
                )
    synthetic = [r for r in comparisons if r["domain"] == "synthetic"]
    real = [r for r in comparisons if r["domain"] == "real"]
    rng = np.random.default_rng(protocol["execution"]["bootstrap_seed"])
    resampled = rng.choice(
        [r["relative_gain"] for r in synthetic],
        size=(protocol["execution"]["bootstrap_resamples"], len(synthetic)),
    ).mean(axis=1)
    low, high = np.quantile(resampled, (0.025, 0.975))
    summary = {
        "synthetic_gain": mean(r["relative_gain"] for r in synthetic),
        "synthetic_interval": [float(low), float(high)],
        "synthetic_current_gain": mean(r["relative_gain_vs_current"] for r in synthetic),
        "recovery_difference": mean(r["recovery_difference"] for r in synthetic),
        "real_gain": mean(r["relative_gain"] for r in real),
        "real_current_gain": mean(r["relative_gain_vs_current"] for r in real),
        "datasets": comparisons,
    }
    summary["promotion"] = promotion_decision(
        synthetic_gain=summary["synthetic_gain"],
        synthetic_lower=float(low),
        synthetic_current_gain=summary["synthetic_current_gain"],
        real_gains=[r["relative_gain"] for r in real],
        real_current_gains=[r["relative_gain_vs_current"] for r in real],
        recovery_difference=summary["recovery_difference"],
        criteria=protocol["promotion"],
    )
    return rows, summary


def promotion_decision(
    *,
    synthetic_gain,
    synthetic_lower,
    synthetic_current_gain,
    real_gains,
    real_current_gains,
    recovery_difference,
    criteria,
):
    threshold = criteria["minimum_relative_cost_gain"]
    recovery_ok = recovery_difference >= -criteria["maximum_synthetic_jaccard_loss"]
    per_matrix_ok = min(real_gains) >= -criteria["maximum_per_real_matrix_regression"]
    synthetic = (
        recovery_ok
        and per_matrix_ok
        and synthetic_gain >= threshold
        and synthetic_lower > 0
        and synthetic_current_gain >= threshold
        and mean(real_gains) >= -criteria["maximum_other_domain_regression"]
    )
    real = (
        recovery_ok
        and per_matrix_ok
        and mean(real_gains) >= threshold
        and mean(real_current_gains) >= threshold
        and synthetic_gain >= -criteria["maximum_other_domain_regression"]
    )
    return {"synthetic_domain": synthetic, "real_domain": real}


def export_memberships(output, directories):
    from iga_iba.results import load_experiment

    rows = []
    for directory in directories:
        data, runs, manifest = load_experiment(directory)
        config = json.loads((directory / "effective_config.json").read_text(encoding="utf-8"))
        for run in runs:
            replay = deepcopy(config)
            replay["experiment"].update(seeds=[run.metadata["seed"]], output_dir="replay_output")
            lines = ["# Reproduce this saved trial; this file does not recommend a new default."]
            for section, values in replay.items():
                lines.extend(["", f"[{section}]"])
                lines.extend(f"{key} = {json.dumps(value)}" for key, value in values.items())
            text = "\n".join(lines) + "\n"
            if tomllib.loads(text) != replay:
                raise ValueError("Exported trial configuration failed its TOML round-trip")
            path = directory / "runs" / run.metadata["run_id"] / "config.toml"
            path.write_text(text, encoding="utf-8")
        if manifest["planted_truth"] is not None or "_matched_" in directory.name:
            continue
        for run in runs:
            bic = run.biclusters[0]
            for kind, indices, identifiers in (
                ("gene", bic.rows, data.gene_ids),
                ("condition", bic.columns, data.condition_ids),
            ):
                rows.extend(
                    {
                        "dataset": manifest["dataset_id"],
                        "arm": directory.name,
                        "seed": run.metadata["seed"],
                        "kind": kind,
                        "identifier": identifiers[index],
                    }
                    for index in indices
                )
        background = output / f"{manifest['dataset_id']}_background_genes.txt"
        background.write_text("\n".join(data.gene_ids) + "\n", encoding="utf-8")
    from scripts.tune_optimizer_variants import write_csv

    write_csv(output / "selected_memberships.csv", rows)


def report(output, directories, protocol, *, primary=None):
    from iga_iba.results import canonical_json
    from scripts.benchmark_optimizer_variants import (
        assert_phase_pairing,
        load_paired_results,
        write_convergence,
    )
    from scripts.tune_optimizer_variants import freeze_json, write_csv

    groups = load_paired_results(output, directories, representative_seed=7, render_heatmaps=False)
    for dataset, arms in groups.items():
        assert_phase_pairing("selected_hybrid", arms["selected_hybrid"], arms)
        write_convergence(
            output, dataset, {name: runs for name, runs in arms.items() if "_matched_" not in name}
        )
    rows, summary = primary_statistics(groups, protocol)
    write_csv(output / "comparison.csv", rows)
    freeze_json(output / "analysis.json", summary)
    export_memberships(output, directories)
    notes = [
        "# Final holdout evaluation" if primary is None else "# Larger-budget sensitivity",
        "",
        "The selected hybrid was frozen on development cases before opening these outcomes.",
        "Lower cost is better. Each matrix has the same paired seed coverage across methods.",
        "The standalone benchmark uses the lowest method mean across seeds on each matrix.",
        "The selected hybrid uses 32 bats, archive-centered mating, eight stagnant bat sweeps",
        "before IGA, a four-sweep cooldown, and state reset for evaluated genetic offspring.",
        "",
        "| Matrix | Selected cost | Strongest standalone | Gain | Gain vs current hybrid | Gain vs matched phases |",
        "| --- | ---: | --- | ---: | ---: | ---: |",
    ]
    for row in summary["datasets"]:
        notes.append(
            f"| {row['dataset']} | {row['cost']:.6f} | {row['strongest_standalone']} | "
            f"{row['relative_gain']:+.2%} | {row['relative_gain_vs_current']:+.2%} | "
            f"{row['absolute_gain_vs_matched']:+.6f} |"
        )
    notes.extend(
        [
            "",
            "## Biological objective differences",
            "",
            "The values below decompose selected-hybrid cost minus the strongest standalone.",
            "Positive contributions raise cost. Negative contributions offset the difference.",
            "",
            "| Matrix | Correlation contribution | Dispersion contribution | Gene penalty | Condition penalty | Total cost difference |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for comparison in summary["datasets"]:
        if comparison["domain"] != "real":
            continue
        dataset = comparison["dataset"]
        selected = next(
            row for row in rows if row["dataset"] == dataset and row["arm"] == "selected_hybrid"
        )
        control = next(
            row
            for row in rows
            if row["dataset"] == dataset and row["arm"] == comparison["strongest_standalone"]
        )
        contributions = [
            control["mean_correlation"] - selected["mean_correlation"],
            selected["mean_correlation_std"] - control["mean_correlation_std"],
            selected["mean_gene_penalty"] - control["mean_gene_penalty"],
            selected["mean_condition_penalty"] - control["mean_condition_penalty"],
        ]
        difference = selected["mean_cost"] - control["mean_cost"]
        if abs(sum(contributions) - difference) > 1e-10:
            raise ValueError("Objective component differences fail to reconstruct the cost gap")
        notes.append(
            f"| {dataset} | "
            + " | ".join(f"{value:+.6f}" for value in contributions)
            + f" | {difference:+.6f} |"
        )
    low, high = summary["synthetic_interval"]
    notes.extend(
        [
            "",
            f"Mean synthetic relative gain is {summary['synthetic_gain']:+.2%}.",
            f"The paired dataset bootstrap interval is [{low:+.2%}, {high:+.2%}].",
            f"Mean synthetic cell-Jaccard difference is {summary['recovery_difference']:+.4f}.",
            f"Mean real-matrix gain is {summary['real_gain']:+.2%}.",
            "The two real-matrix effects are reported individually because the studies",
            "are too few for a useful study-level bootstrap interval.",
            f"The predeclared domain margins give {canonical_json(summary['promotion'])}.",
            "",
            "The objective is 1 − mean signed pairwise Pearson + population correlation SD",
            "+ 1/selected_genes + 10/selected_conditions. Every generated and repaired mask",
            "spends one objective call, including invalid and repeated candidates.",
            "Attempts and scoring calls coincide in this study.",
            "",
            "The CSV tables include medians, standard deviations, paired wins/ties/losses,",
            "objective components, coverage, seed stability, recovery and parallel search time.",
            "FMI, ARI, silhouette and DBI remain unavailable under the single-bicluster protocol.",
            "The identifier export and eligible gene backgrounds support a later enrichment analysis.",
            "",
        ]
    )
    if primary is not None:
        notes.extend(
            [
                "This sensitivity uses seeds 7 and 17 at 20,000 evaluations. Paper inertia",
                "uses a common denominator of 1,249, compared with 624 at 10,000.",
                "The comparison therefore includes the declared horizon rescaling.",
                "The sensitivity evaluates the frozen candidate at that budget and horizon.",
                "",
            ]
        )
    notes.extend(["## Shared convergence plots", ""])
    for dataset in groups:
        notes.append(f"- [{dataset}]({dataset}_convergence.png)")
    notes.extend(["", "[Detailed comparison](comparison.csv) · [Per-run data](summary.csv)"])
    notes.extend(
        [
            "",
            "[Serial timing](../serial_timing.csv) uses 1,000 evaluations with a paper inertia",
            "denominator of 62, seed 7, three repeats, and rotating method order. It excludes",
            "data loading, plotting and diagnostic observers. Its scope is the two named",
            "matrices and the stated smaller search budget.",
        ]
    )
    markdown = "\n".join(notes) + "\n"
    (output / "report.md").write_text(markdown, encoding="utf-8")
    write_html(output, summary, rows, groups, primary is not None)
    return summary, groups


def write_html(output, summary, rows, groups, sensitivity):
    def embedded(path, caption):
        encoded = base64.b64encode(path.read_bytes()).decode("ascii")
        return (
            f'<figure><img alt="{escape(caption)}" src="data:image/png;base64,{encoded}">'
            f"<figcaption>{escape(caption)}</figcaption></figure>"
        )

    panels = []
    for dataset, arms in groups.items():
        plot = output / f"{dataset}_convergence.png"
        table = [
            (
                "<tr><th>Method</th><th>Mean cost</th><th>Gain</th><th>W/T/L</th>"
                "<th>Mean rho</th><th>SD rho</th><th>Genes</th><th>Conditions</th>"
                "<th>Coverage</th><th>Seed stability</th></tr>"
            )
        ]
        for row in rows:
            if row["dataset"] != dataset:
                continue
            table.append(
                f"<tr><td>{escape(row['arm'])}</td><td>{row['mean_cost']:.6f}</td>"
                f"<td>{row['relative_gain']:+.2%}</td>"
                f"<td>{row['wins']}/{row['ties']}/{row['losses']}</td>"
                f"<td>{row['mean_correlation']:.3f}</td><td>{row['mean_correlation_std']:.3f}</td>"
                f"<td>{row['mean_genes']:.1f}</td><td>{row['mean_conditions']:.1f}</td>"
                f"<td>{row['mean_cell_coverage']:.1%}</td>"
                f"<td>{row['mean_stability_cell_jaccard']:.3f}</td></tr>"
            )
        panels.extend(
            [
                f"<h2>{escape(dataset)}</h2>",
                embedded(plot, dataset),
                "<table>" + "".join(table) + "</table>",
            ]
        )
        if not dataset.startswith("synthetic_"):
            comparison = next(row for row in summary["datasets"] if row["dataset"] == dataset)
            for label in ("selected_hybrid", comparison["strongest_standalone"]):
                run = next(r for r in arms[label] if r.metadata["seed"] == 7)
                from iga_iba.plots import plot_heatmap
                from iga_iba.results import load_experiment

                data, _, _ = load_experiment(output / dataset / label)
                plot_heatmap(data, run, output / dataset / label / "figures", label=label)
                matches = list(
                    (output / dataset / label / "figures").glob(
                        f"{run.metadata['run_id']}_heatmap.png"
                    )
                )
                if len(matches) != 1:
                    raise ValueError("Expected one seed-7 heatmap for each biological method")
                panels.append(embedded(matches[0], f"{dataset} · {label} · seed 7"))
    title = "20,000-evaluation sensitivity" if sensitivity else "Frozen holdout comparison"
    low, high = summary["synthetic_interval"]
    context = (
        f"<p>The synthetic dataset bootstrap interval is [{low:+.2%}, {high:+.2%}]. "
        f"The mean synthetic recovery change in cell-Jaccard is "
        f"{summary['recovery_difference']:+.4f}. The predeclared promotion margins give "
        f"synthetic domain = {summary['promotion']['synthetic_domain']} and "
        f"real domain = {summary['promotion']['real_domain']}. "
        "Two independent biological subsets are reported individually in the tables.</p>"
        "<p>Promotion needs at least 1% cost gain over the incumbent and strongest tested "
        "standalone in its target domain, at most 2% mean regression in the other domain, "
        "at most 5% regression on any biological matrix, and at most 0.02 mean synthetic "
        "cell-Jaccard loss. Synthetic promotion also needs a positive lower bootstrap bound.</p>"
        "<p>The objective is 1 − mean signed pairwise Pearson + population correlation SD "
        "+ 1/selected genes + 10/selected conditions. All repeated and invalid generated "
        "masks spend one objective call. Seed stability is mean cell-Jaccard between "
        "the outputs from different optimizer seeds. Coverage is the fraction of matrix "
        "cells in the selected bicluster. W/T/L compares paired seed costs, with "
        "absolute differences at most 1e-12 counted as ties.</p>"
        "<p>The selected hybrid uses 32 bats, archive-centered mating, eight stagnant bat "
        "sweeps before IGA, a four-sweep cooldown and state reset for evaluated offspring. "
        "The Wu references implement the project's declared binary interpretations. "
        "Published benchmark datasets and the authors' complete settings were unavailable.</p>"
    )
    if sensitivity:
        context += (
            "<p>The sensitivity uses seeds 7 and 17 at 20,000 evaluations. Paper inertia "
            "uses denominator 1,249, compared with 624 in the primary 10,000-evaluation "
            "comparison. These results include the declared horizon rescaling.</p>"
        )
    document = (
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        f"<title>{title}</title><style>"
        "body{font:16px system-ui,sans-serif;max-width:1200px;margin:32px auto;padding:0 20px;"
        "color:#172033;background:#fff}table{border-collapse:collapse;width:100%;font-size:13px}"
        "td,th{text-align:left;padding:8px;border-bottom:1px solid #d8dee9}"
        "th{background:#edf2f7}figure{margin:24px 0}img{width:100%;height:auto}"
        "figcaption{font-size:13px;color:#46536a}h2{margin-top:42px}</style>"
        f"<h1>{title}</h1><p>The hybrid was selected on development data. These matrices and seeds "
        "were reserved before selection. Each curve shows mean best cost across paired seeds.</p>"
        f"<p>Mean synthetic gain {summary['synthetic_gain']:+.2%}; "
        f"mean biological-matrix gain {summary['real_gain']:+.2%}. "
        "Positive gain means lower objective cost. Per-matrix benchmarks use the strongest "
        "standalone method mean. X marks an IGA archive gain in at least one seed.</p>"
        + context
        + "".join(panels)
        + "</html>"
    )
    (output / "report.html").write_text(document, encoding="utf-8")


def run_comparison(pool, root, label, configs, datasets, protocol, *, budget, seeds):
    from scripts.benchmark_optimizer_variants import matched_phase_jobs
    from scripts.tune_optimizer_variants import freeze_json

    output = root / label
    output.mkdir(exist_ok=True)
    jobs = make_jobs(output, configs, datasets, budget=budget, seeds=seeds)
    freeze_json(
        output / "trials.json",
        [{"directory": str(path), "arm": name, "config": config} for path, name, config in jobs],
    )
    directories = run_jobs(pool, jobs)
    matched = matched_phase_jobs([job for job in jobs if job[1] == "selected_hybrid"])
    freeze_json(
        output / "matched_trials.json",
        [{"directory": str(path), "arm": name, "config": config} for path, name, config in matched],
    )
    directories.extend(run_jobs(pool, matched))
    return output, directories


def serial_timing(root, configs, datasets):
    from iga_iba.algorithms import BA, GA, IBA, IGA, HybridIGAIBA
    from iga_iba.config import resolved_settings
    from iga_iba.data import load_expression, make_synthetic
    from iga_iba.results import dataset_fingerprint
    from scripts.tune_optimizer_variants import write_csv

    names = ["ga", "ba", "tuned_iga", "wu_iba", "current_hybrid", "selected_hybrid"]
    analysis = json.loads((root / "primary/analysis.json").read_text(encoding="utf-8"))
    names = list(
        dict.fromkeys([*names, *(row["strongest_standalone"] for row in analysis["datasets"])])
    )
    optimizer = {"ga": GA, "ba": BA, "iga": IGA, "iba": IBA, "hybrid": HybridIGAIBA}
    samples = [datasets[0], next(row for row in datasets if row["name"] == "gse15147_orf256")]
    rows = []
    for dataset in samples:
        data = (
            make_synthetic(seed=dataset["matrix_seed"])[0]
            if dataset["domain"] == "synthetic"
            else load_expression(Path(dataset["path"]))
        )
        for repeat in range(3):
            ordered = names[repeat:] + names[:repeat]
            for name in ordered:
                config = at_budget(configs[name], 1000)
                algorithm = config["experiment"]["algorithms"][0]
                settings = resolved_settings(config, data.values.shape, algorithm=algorithm)
                result = optimizer[algorithm](settings).optimize(data, seed=7)
                if result.metadata["evaluations"] != 1000:
                    raise RuntimeError("Serial timing did not reach the assigned budget")
                rows.append(
                    {
                        "dataset": dataset["name"],
                        "dataset_fingerprint": dataset_fingerprint(data),
                        "n_genes": data.values.shape[0],
                        "n_conditions": data.values.shape[1],
                        "arm": name,
                        "repeat": repeat,
                        "seed": 7,
                        "evaluations": 1000,
                        "paper_inertia_horizon": 62,
                        "elapsed_seconds": result.metadata["elapsed_seconds"],
                        "cost": result.metadata["best_score"]["cost"],
                    }
                )
    write_csv(root / "serial_timing.csv", rows)


def append_timing_reports(root):
    records = list(csv.DictReader((root / "serial_timing.csv").open(encoding="utf-8", newline="")))
    groups = {}
    for row in records:
        groups.setdefault((row["dataset"], row["arm"]), []).append(float(row["elapsed_seconds"]))
    markdown = [
        "",
        "## Serial timing sample",
        "",
        "Three serial repeats use 1,000 evaluations, seed 7 and rotating method order.",
        "The paper inertia denominator is 62. Preprocessing and plotting are excluded.",
        "",
        "| Matrix | Method | Mean seconds | Median seconds | SD seconds |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    html = [
        (
            "<h2>Serial timing sample</h2><p>Three repeats at 1,000 evaluations with seed 7. "
            "Preprocessing, plotting and diagnostic observers are excluded. Paper inertia "
            "uses denominator 62.</p><table><tr><th>Matrix</th><th>Method</th><th>Mean seconds</th>"
            "<th>Median seconds</th><th>SD seconds</th></tr>"
        )
    ]
    for (dataset, arm), values in groups.items():
        markdown.append(
            f"| {dataset} | {arm} | {mean(values):.4f} | {median(values):.4f} | {pstdev(values):.4f} |"
        )
        html.append(
            f"<tr><td>{escape(dataset)}</td><td>{escape(arm)}</td>"
            f"<td>{mean(values):.4f}</td><td>{median(values):.4f}</td>"
            f"<td>{pstdev(values):.4f}</td></tr>"
        )
    html.append("</table>")
    for label in ("primary", "sensitivity"):
        output = root / label
        path = output / "report.md"
        text = path.read_text(encoding="utf-8").split("\n## Serial timing sample", 1)[0]
        path.write_text(text + "\n".join(markdown) + "\n", encoding="utf-8")
        path = output / "report.html"
        text = path.read_text(encoding="utf-8").split("<h2>Serial timing sample", 1)[0]
        text = text.removesuffix("</html>")
        path.write_text(text + "".join(html) + "</html>", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    execution = tomllib.loads((ROOT / "configs/optimizer_study.toml").read_text(encoding="utf-8"))[
        "execution"
    ]
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = str(execution["blas_threads"])
    from scripts.tune_optimizer_variants import freeze_json

    if args.report_only:
        saved = json.loads((args.output / "study.json").read_text(encoding="utf-8"))
        protocol = saved["protocol"]
        for label in ("primary", "sensitivity"):
            output = args.output / label
            trials = json.loads((output / "trials.json").read_text(encoding="utf-8"))
            matched = json.loads((output / "matched_trials.json").read_text(encoding="utf-8"))
            directories = [output / Path(row["directory"]).name / row["arm"] for row in trials]
            directories.extend(
                output
                / Path(row["directory"]).parent.name
                / Path(row["directory"]).name
                / row["arm"]
                for row in matched
            )
            report(output, directories, protocol, primary=None if label == "primary" else True)
        if (args.output / "serial_timing.csv").is_file():
            append_timing_reports(args.output)
        return
    protocol, configs, datasets = frozen_inputs()
    args.output.mkdir(parents=True, exist_ok=args.resume)
    source_hash = hashlib.sha256()
    for path in sorted((ROOT / "src/iga_iba").rglob("*.py")):
        source_hash.update(path.relative_to(ROOT).as_posix().encode())
        source_hash.update(path.read_bytes())
    freeze_json(
        args.output / "study.json",
        {
            "protocol": protocol,
            "configs": configs,
            "datasets": datasets,
            "selected_config_sha256": hashlib.sha256(
                (DEVELOPMENT / "selected_config.toml").read_bytes()
            ).hexdigest(),
            "algorithm_source_sha256": source_hash.hexdigest(),
            "platform": platform.platform(),
            "logical_cpus": os.cpu_count(),
            "primary_budget": 10000,
            "sensitivity_budget": 20000,
            "sensitivity_seeds": SENSITIVITY_SEEDS,
            "sensitivity_rule": "Frozen controls plus any standalone winning a primary matrix",
        },
    )
    started = perf_counter()
    with ProcessPoolExecutor(max_workers=execution["workers"]) as pool:
        output, directories = run_comparison(
            pool,
            args.output,
            "primary",
            configs,
            datasets,
            protocol,
            budget=10000,
            seeds=protocol["holdout"]["optimizer_seeds"],
        )
        summary, _ = report(output, directories, protocol)
        selected_controls = SENSITIVITY_CONTROLS | {
            row["strongest_standalone"] for row in summary["datasets"]
        }
        secondary = {name: configs[name] for name in configs if name in selected_controls}
        freeze_json(args.output / "sensitivity_configs.json", secondary)
        output, directories = run_comparison(
            pool,
            args.output,
            "sensitivity",
            secondary,
            datasets,
            protocol,
            budget=20000,
            seeds=SENSITIVITY_SEEDS,
        )
        report(output, directories, protocol, primary=True)
    if not (args.output / "execution.json").exists():
        freeze_json(
            args.output / "execution.json",
            {
                "parallel_wall_seconds": perf_counter() - started,
                "includes_preprocessing_and_reporting": True,
                "workers": execution["workers"],
                "blas_threads": execution["blas_threads"],
            },
        )
    if not (args.output / "serial_timing.csv").exists():
        serial_timing(args.output, configs, datasets)
    append_timing_reports(args.output)
    print(f"Final artifacts: {args.output.resolve()}", flush=True)


if __name__ == "__main__":
    main()
