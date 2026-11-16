"""Validate the frozen scaled bat-only candidate on new matrices."""

import argparse
import base64
import hashlib
import io
import json
import os
import tomllib
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from html import escape
from pathlib import Path
from statistics import mean, median, pstdev

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/optimizer_study/scaled_hybrid_ablation"
ARMS = ("scaled_bat_only", "original_iba")
MATRIX_SEEDS = (8209, 9043, 10007, 11003, 12007, 13001, 14009, 15013)
OPTIMIZER_SEEDS = (101, 131, 173, 211)
CRITERIA = {
    "minimum_synthetic_gain": 0.01,
    "maximum_synthetic_recovery_loss": 0.02,
    "maximum_real_mean_regression": 0.02,
    "maximum_real_matrix_regression": 0.05,
    "bootstrap_draws": 10000,
    "bootstrap_seed": 1207,
}


def recommendation_checks(gain, lower, recovery, real, criteria):
    return {
        "minimum_synthetic_gain": gain >= criteria["minimum_synthetic_gain"],
        "positive_synthetic_interval": lower > 0,
        "synthetic_recovery_margin": recovery >= -criteria["maximum_synthetic_recovery_loss"],
        "real_mean_margin": mean(real) >= -criteria["maximum_real_mean_regression"],
        "each_real_matrix_margin": min(real) >= -criteria["maximum_real_matrix_regression"],
    }


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frozen_inputs(output):
    from iga_iba.config import load_config
    from iga_iba.data import load_expression, make_synthetic
    from iga_iba.results import dataset_fingerprint
    from scripts.prepare_geo_validation import DATA, SERIES

    previous = json.loads((SOURCE / "study.json").read_text(encoding="utf-8"))
    prior_trials = json.loads((SOURCE / "trials.json").read_text(encoding="utf-8"))
    source_hash = hashlib.sha256()
    for path in sorted((ROOT / "src/iga_iba").rglob("*.py")):
        source_hash.update(path.relative_to(ROOT).as_posix().encode())
        source_hash.update(path.read_bytes())
    if source_hash.hexdigest() != previous["source_sha256"]:
        raise ValueError("Optimizer code differs from the frozen development candidate")
    candidate_path = SOURCE / "synthetic_42/bat_only.toml"
    candidate = load_config(candidate_path)
    saved = {r["arm"]: r["config"] for r in prior_trials if r["dataset"] == "synthetic_42"}
    if candidate != saved["bat_only"]:
        raise ValueError("Candidate differs from the full-budget development bat-only run")
    configs = dict(zip(ARMS, (candidate, saved["original_iba"]), strict=True))
    protocol = tomllib.loads((ROOT / "configs/optimizer_study.toml").read_text(encoding="utf-8"))
    used = set(protocol["development"]["matrix_seeds"]) | set(protocol["holdout"]["matrix_seeds"])
    if used.intersection(MATRIX_SEEDS) or set(SERIES).intersection(
        protocol["holdout"]["real_accessions"]
    ):
        raise ValueError("Validation matrix overlaps a previous study")
    datasets, jobs = {}, []
    for accession, seed in [
        *((None, seed) for seed in MATRIX_SEEDS),
        *((key, None) for key in SERIES),
    ]:
        if accession is None:
            name = f"synthetic_{seed}"
            data, _ = make_synthetic(seed=seed)
            source = {"source": "synthetic", "path": "", "synthetic_seed": seed}
            provenance = None
        else:
            name = f"{accession.lower()}_orf256"
            path = DATA / f"{name}.csv"
            data = load_expression(path)
            source = {"source": "csv", "path": path.as_posix(), "synthetic_seed": 42}
            provenance = json.loads(
                path.with_suffix(".provenance.json").read_text(encoding="utf-8")
            )
            if (
                provenance["accession"] != accession
                or provenance["platform"] != SERIES[accession][0]
                or tuple(r["accession"] for r in provenance["samples"]) != SERIES[accession][1]
                or data.condition_ids != SERIES[accession][1]
                or data.values.shape != (256, 7)
                or sha(path) != provenance["processed_sha256"]
                or sha(DATA / provenance["raw_file"]) != provenance["raw_sha256"]
                or sha(DATA / provenance["platform_file"]) != provenance["platform_sha256"]
                or dataset_fingerprint(data) != provenance["matrix_fingerprint"]
            ):
                raise ValueError(f"Real matrix failed provenance validation for {accession}")
        datasets[name] = {
            "shape": list(data.values.shape),
            "fingerprint": dataset_fingerprint(data),
            "domain": "synthetic" if accession is None else "real",
            "provenance": provenance,
        }
        for label, template in configs.items():
            if template["search"]["max_evaluations"] != 10000:
                raise ValueError(f"Unexpected frozen evaluation budget for {label}")
            config = deepcopy(template)
            config["experiment"].update(name=label, seeds=list(OPTIMIZER_SEEDS))
            config["data"] = source.copy()
            jobs.append((output / name, label, config))
    return {
        "candidate_sha256": sha(candidate_path),
        "source_sha256": source_hash.hexdigest(),
        "datasets": datasets,
        "criteria": CRITERIA,
        "optimizer_seeds": list(OPTIMIZER_SEEDS),
        "evaluation_budget": 10000,
    }, jobs


def comparison(groups, criteria):
    import numpy as np

    rows = []
    for dataset, arms in groups.items():
        a, b = ({r.metadata["seed"]: r.metadata for r in arms[label]} for label in ARMS)
        costs = [a[s]["best_score"]["cost"] for s in a]
        reference = [b[s]["best_score"]["cost"] for s in a]
        differences = [y - x for x, y in zip(costs, reference, strict=True)]
        recovery = [
            (a[s]["metrics"]["cell_jaccard"]["value"], b[s]["metrics"]["cell_jaccard"]["value"])
            for s in a
        ]
        synthetic = dataset.startswith("synthetic_")
        row = {
            "dataset": dataset,
            "domain": "synthetic" if synthetic else "real",
            "scaled_mean_cost": mean(costs),
            "original_mean_cost": mean(reference),
            "scaled_median_cost": median(costs),
            "original_median_cost": median(reference),
            "scaled_sd_cost": pstdev(costs),
            "original_sd_cost": pstdev(reference),
            "paired_cost_gain": mean(differences),
            "relative_cost_gain": mean(differences) / mean(reference),
            "wins": sum(x > 1e-12 for x in differences),
            "ties": sum(abs(x) <= 1e-12 for x in differences),
            "losses": sum(x < -1e-12 for x in differences),
            "recovery_change": mean(x - y for x, y in recovery) if synthetic else None,
        }
        for name, arm in (("scaled", a), ("original", b)):
            for field in (
                "mean_correlation",
                "correlation_std",
                "gene_count",
                "condition_count",
                "gene_penalty",
                "condition_penalty",
            ):
                row[f"{name}_{field}"] = mean(r["best_score"][field] for r in arm.values())
        rows.append(row)
    synth = [r for r in rows if r["domain"] == "synthetic"]
    real = [r["relative_cost_gain"] for r in rows if r["domain"] == "real"]
    gains = [r["relative_cost_gain"] for r in synth]
    rng = np.random.default_rng(criteria["bootstrap_seed"])
    bootstrap = rng.choice(gains, size=(criteria["bootstrap_draws"], len(gains))).mean(axis=1)
    interval = np.quantile(bootstrap, [0.025, 0.975]).tolist()
    recovery_change = mean(r["recovery_change"] for r in synth)
    checks = recommendation_checks(mean(gains), interval[0], recovery_change, real, criteria)
    return rows, {
        "synthetic_gain": mean(gains),
        "synthetic_95_percent_interval": interval,
        "synthetic_recovery_change": recovery_change,
        "real_mean_gain": mean(real),
        "criteria_passed": checks,
        "recommend_for_synthetic_use": all(checks.values()),
    }


def report(output, jobs):
    from iga_iba.plots import plot_heatmap
    from iga_iba.results import load_experiment
    from scripts.benchmark_optimizer_variants import load_paired_results, write_convergence
    from scripts.final_optimizer_benchmark import export_memberships
    from scripts.study_original_iba_refinement import validate_saved_job
    from scripts.tune_optimizer_variants import freeze_json, write_csv

    study = json.loads((output / "study.json").read_text(encoding="utf-8"))
    expected = {(dataset, arm) for dataset in study["datasets"] for arm in ARMS}
    if len(jobs) != len(expected) or {(d.name, a) for d, a, _ in jobs} != expected:
        raise ValueError("Incomplete validation trial grid")
    for job in jobs:
        _, _, config = job
        if (
            config["search"]["max_evaluations"] != study["evaluation_budget"]
            or config["experiment"]["seeds"] != study["optimizer_seeds"]
        ):
            raise ValueError("Validation job budget or seed list differs from the study")
        validate_saved_job(job, study["datasets"][job[0].name])
    directories = [d / a for d, a, _ in jobs]
    groups = load_paired_results(output, directories, render_heatmaps=False)
    if len(groups) != len(study["datasets"]) or any(
        set(arms) != set(ARMS) for arms in groups.values()
    ):
        raise ValueError("Incomplete validation dataset coverage")
    rows, summary = comparison(groups, study["criteria"])
    write_csv(output / "comparison.csv", rows)
    freeze_json(output / "analysis.json", summary)
    export_memberships(output, directories)
    figures = []

    def figure(path, label):
        encoded = base64.b64encode(path.read_bytes()).decode()
        caption = escape(label)
        figures.append(
            f'<figure><img alt="{caption}" src="data:image/png;base64,{encoded}"><figcaption>{caption}</figcaption></figure>'
        )

    for dataset, arms in groups.items():
        write_convergence(output, dataset, arms, mark_iga=False)
        figure(output / f"{dataset}_convergence.png", f"{dataset} convergence")
    for directory, label, _ in jobs:
        if study["datasets"][directory.name]["domain"] != "real":
            continue
        data, runs, _ = load_experiment(directory / label)
        run = next(r for r in runs if r.metadata["seed"] == study["optimizer_seeds"][0])
        destination = directory / label / "figures"
        plot_heatmap(data, run, destination, label=label)
        figure(
            destination / f"{run.metadata['run_id']}_heatmap.png",
            f"{directory.name} · {label} · seed {run.metadata['seed']}",
        )

    table_body = io.StringIO()
    for row in rows:
        recovery = row["recovery_change"]
        values = (
            row["dataset"],
            f"{row['scaled_mean_cost']:.6f}",
            f"{row['original_mean_cost']:.6f}",
            f"{row['relative_cost_gain']:+.2%}",
            f"{row['wins']}/{row['ties']}/{row['losses']}",
            "Unavailable" if recovery is None else f"{recovery:+.4f}",
        )
        table_body.write("<tr>" + "".join(f"<td>{escape(str(v))}</td>" for v in values) + "</tr>")
    backgrounds = " · ".join(
        f'<a href="{escape(row["dataset"])}_background_genes.txt">{escape(row["dataset"])} eligible genes</a>'
        for row in rows
        if row["domain"] == "real"
    )
    low, high = summary["synthetic_95_percent_interval"]
    criteria_labels = {
        "minimum_synthetic_gain": "Synthetic mean gain of at least 1%",
        "positive_synthetic_interval": "Positive lower synthetic bootstrap limit",
        "synthetic_recovery_margin": "Synthetic cell-Jaccard loss at most 0.02",
        "real_mean_margin": "Mean real cost regression at most 2%",
        "each_real_matrix_margin": "Cost regression at most 5% on each real matrix",
    }
    checks = "".join(
        f"<li>{criteria_labels[key]} · {'passed' if result else 'failed'}</li>"
        for key, result in summary["criteria_passed"].items()
    )
    verdict = (
        "The candidate passed the recommendation criteria."
        if summary["recommend_for_synthetic_use"]
        else "The candidate fell short of the recommendation criteria."
    )
    document = (
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        "<title>Fresh validation of scaled bat-only IBA</title><style>body{font:16px system-ui,sans-serif;max-width:1180px;margin:32px auto;padding:0 22px;color:#172033}img{width:100%;height:auto}table{border-collapse:collapse;width:100%}td,th{padding:8px;text-align:left;border-bottom:1px solid #ddd}figure{margin:28px 0}</style>"
        "<h1>Fresh validation of scaled bat-only IBA</h1><p>Each method uses 10,000 evaluations and four paired optimizer seeds on eight synthetic matrices and two independent yeast expression subsets. Positive cost gain favors scaled bat-only. W/T/L counts paired wins, ties and losses.</p>"
        f"<p>Mean synthetic gain {summary['synthetic_gain']:+.2%} with a 95% matrix bootstrap interval of [{low:+.2%}, {high:+.2%}]. Mean synthetic recovery change {summary['synthetic_recovery_change']:+.4f}. Mean biological gain {summary['real_mean_gain']:+.2%}.</p>"
        f"<p>{verdict}</p><ul>{checks}</ul>"
        "<table><tr><th>Matrix</th><th>Scaled cost</th><th>Original IBA cost</th><th>Cost gain</th><th>W/T/L</th><th>Cell-Jaccard change</th></tr>"
        + table_body.getvalue()
        + '</table><p>Gene expression sources: <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28">GSE28</a> and <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13097">GSE13097</a>.</p>'
        + '<p><a href="comparison.csv">Paired comparisons and objective components</a> · <a href="summary.csv">Per-run results</a> · <a href="selected_memberships.csv">Selected gene and condition IDs</a> · <a href="study.json">Frozen provenance</a></p>'
        + f"<p>{backgrounds}</p>"
        + "".join(figures)
        + "</html>"
    )
    (output / "report.html").write_text(document, encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"
    from scripts.final_optimizer_benchmark import run_jobs
    from scripts.study_original_iba_refinement import read_jobs, serialize_jobs
    from scripts.tune_optimizer_variants import freeze_json

    output = args.output
    if args.report_only:
        report(output, read_jobs(output, "trials.json"))
        return
    study, jobs = frozen_inputs(output)
    output.mkdir(parents=True, exist_ok=args.resume)
    freeze_json(output / "study.json", study)
    freeze_json(output / "trials.json", serialize_jobs(output, jobs))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        run_jobs(pool, jobs)
    report(output, jobs)


if __name__ == "__main__":
    main()
