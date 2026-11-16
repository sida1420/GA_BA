"""Compare fixed and dimension-scaled mutation in the selected hybrid."""

import argparse
import base64
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from html import escape
from pathlib import Path
from statistics import mean
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SELECTED = ROOT / "results/optimizer_study/active_retuning/selected_config.toml"
HYBRIDS = ("fixed_hybrid", "scaled_hybrid")
ARMS = (*HYBRIDS, "original_iba")


class GuidedMutationCounts:
    """Observe the original operator's draw and output before mask repair."""

    def __init__(self):
        self.totals = dict.fromkeys(
            ("proposals", "gated_bits", "changed_from_proposal", "changed_from_guide"), 0
        )

    def mutate(self, proposal, guide, rng, *, probability):
        from numpy import count_nonzero

        from iga_iba.algorithms.iba import best_guided_mutation

        counts = self.totals

        class ObservedDraw:
            def random(self, shape):
                values = rng.random(shape)
                counts["gated_bits"] += int(count_nonzero(values < probability))
                return values

        mutated = best_guided_mutation(proposal, guide, ObservedDraw(), probability=probability)
        counts["proposals"] += 1
        counts["changed_from_proposal"] += int(count_nonzero(mutated != proposal))
        counts["changed_from_guide"] += int(count_nonzero(mutated != guide))
        return mutated


def configurations():
    from iga_iba.config import load_config

    fixed = load_config(SELECTED)
    if (
        fixed["experiment"]["algorithms"] != ["hybrid"]
        or fixed["iba"]["mutation_probability"] != 2 / 52
        or fixed["iba"]["inertia_schedule"] != "paper_arctan"
        or fixed["iba"]["inertia_horizon"] != 624
        or fixed["hybrid"]["bat_mutation"] != "best_guided_flip"
        or fixed["search"]["population_size"] != 32
        or fixed["search"]["max_evaluations"] != 10000
    ):
        raise ValueError("Selected hybrid differs from the declared comparison")
    scaled = deepcopy(fixed)
    scaled["iba"]["mutation_probability"] = "auto"
    original = load_config(ROOT / "configs/ba_iba_comparison.toml")
    original["experiment"]["algorithms"] = ["iba"]
    return dict(zip(ARMS, (fixed, scaled, original), strict=True))


def run_job(job):
    from iga_iba.algorithms import hybrid
    from scripts.benchmark_optimizer_variants import population_digest
    from scripts.hybrid_ablation import DiagnosticContext, run_arm

    if job[1] == "original_iba":
        return run_arm(job)
    observer = GuidedMutationCounts()

    class ObservedContext(DiagnosticContext):
        def initialize(self, masks=None):
            for key in observer.totals:
                observer.totals[key] = 0
            population = super().initialize(masks)
            self.initial_digest = population_digest(population)
            return population

        def result(self, **kwargs):
            if observer.totals["proposals"] != kwargs["phase_evaluations"]["iba"]:
                raise RuntimeError("Guided mutation counts differ from bat evaluation counts")
            return super().result(
                **kwargs,
                guided_mutation_counts=observer.totals.copy(),
                initialization_sha256=self.initial_digest,
            )

    with patch.object(hybrid, "best_guided_mutation", observer.mutate):
        return run_arm(job, context_type=ObservedContext)


def freeze_study(output, jobs):
    from iga_iba.data import load_expression, make_synthetic
    from iga_iba.results import dataset_fingerprint
    from scripts.tune_optimizer_variants import freeze_json

    datasets = {}
    for directory, _, config in jobs:
        if directory.name in datasets:
            continue
        source = config["data"]
        data = (
            make_synthetic(seed=source["synthetic_seed"])[0]
            if source["source"] == "synthetic"
            else load_expression(Path(source["path"]))
        )
        datasets[directory.name] = {
            "shape": list(data.values.shape),
            "fingerprint": dataset_fingerprint(data),
        }
    digest = hashlib.sha256()
    for path in sorted((ROOT / "src/iga_iba").rglob("*.py")):
        digest.update(path.relative_to(ROOT).as_posix().encode())
        digest.update(path.read_bytes())
    freeze_json(
        output / "study.json",
        {
            "datasets": datasets,
            "source_sha256": digest.hexdigest(),
            "selected_config_sha256": hashlib.sha256(SELECTED.read_bytes()).hexdigest(),
        },
    )


def load_groups(output, jobs):
    from iga_iba.results import load_experiment
    from scripts.study_original_iba_refinement import validate_saved_job

    frozen = json.loads((output / "study.json").read_text(encoding="utf-8"))
    groups = {}
    for job in jobs:
        directory, arm, _ = job
        validate_saved_job(job, frozen["datasets"][directory.name])
        _, runs, manifest = load_experiment(directory / arm)
        groups.setdefault(manifest["dataset_id"], {})[arm] = runs
    for arms in groups.values():
        if tuple(arms) != ARMS:
            raise ValueError("Incomplete mutation comparison")
        fixed = {r.metadata["seed"]: r.metadata for r in arms["fixed_hybrid"]}
        for result in arms["scaled_hybrid"]:
            meta = result.metadata
            if meta["initialization_sha256"] != fixed[meta["seed"]]["initialization_sha256"]:
                raise ValueError("Hybrid arms started from different scored populations")
    return groups


def run_rows(groups):
    rows = []
    for dataset, arms in groups.items():
        for arm, runs in arms.items():
            for result in runs:
                meta = result.metadata
                length = sum(meta["dataset_shape"])
                counts = meta.get("guided_mutation_counts")
                phase = meta.get("phase_evaluations", {})
                row = {
                    "dataset": dataset,
                    "arm": arm,
                    "seed": meta["seed"],
                    "evaluations": meta["evaluations"],
                    "mask_length": length,
                    "cell_jaccard": meta["metrics"]["cell_jaccard"]["value"],
                    "bat_evaluations": phase.get(
                        "iba", meta["evaluations"] - meta["settings"]["population_size"]
                    ),
                    "iga_evaluations": phase.get("iga", 0),
                    **meta["best_score"],
                }
                eta = meta["settings"].get("iba", meta["settings"])["mutation_probability"]
                row.update(mutation_probability=eta, expected_gates=eta * length)
                if arm in HYBRIDS:
                    n = counts["proposals"]
                    if n != row["bat_evaluations"] or n <= 0:
                        raise ValueError("Invalid saved mutation proposal count")
                    for key in ("gated_bits", "changed_from_proposal", "changed_from_guide"):
                        if not 0 <= counts[key] <= length * n:
                            raise ValueError("Invalid saved mutation bit count")
                        row[f"mean_{key}"] = counts[key] / n
                    if (
                        counts["changed_from_guide"] > counts["gated_bits"]
                        or counts["gated_bits"] > counts["changed_from_proposal"]
                    ):
                        raise ValueError("Mutation distances disagree with gate counts")
                    row.update(counts)
                    row["bat_archive_improvements"] = meta["phase_diagnostics"]["iba"][
                        "improvements"
                    ]
                rows.append(row)
    return rows


def compare(rows):
    groups = {}
    for row in rows:
        groups.setdefault(row["dataset"], {}).setdefault(row["arm"], {})[row["seed"]] = row
    effects = []
    for dataset, arms in groups.items():
        scaled = arms["scaled_hybrid"]
        for reference in ("fixed_hybrid", "original_iba"):
            baseline = arms[reference]
            if set(scaled) != set(baseline):
                raise ValueError("Comparison seeds differ")
            paired = [(scaled[s], baseline[s]) for s in scaled]
            deltas = [b["cost"] - a["cost"] for a, b in paired]
            domain_recovery = [
                a["cell_jaccard"] - b["cell_jaccard"]
                for a, b in paired
                if a["cell_jaccard"] is not None and b["cell_jaccard"] is not None
            ]
            baseline_cost = mean(b["cost"] for _, b in paired)
            effects.append(
                {
                    "dataset": dataset,
                    "reference": reference,
                    "scaled_mean_cost": mean(a["cost"] for a, _ in paired),
                    "reference_mean_cost": baseline_cost,
                    "mean_cost_gain": mean(deltas),
                    "relative_cost_gain": mean(deltas) / baseline_cost,
                    "wins": sum(d > 1e-12 for d in deltas),
                    "ties": sum(abs(d) <= 1e-12 for d in deltas),
                    "losses": sum(d < -1e-12 for d in deltas),
                    "recovery_change": mean(domain_recovery) if domain_recovery else None,
                }
            )
    return effects


def write_report(output, jobs):
    from iga_iba.plots import plot_heatmap
    from iga_iba.results import load_experiment
    from scripts.benchmark_optimizer_variants import write_convergence
    from scripts.tune_optimizer_variants import freeze_json, write_csv

    groups = load_groups(output, jobs)
    rows = run_rows(groups)
    effects = compare(rows)
    write_csv(output / "summary.csv", rows)
    write_csv(output / "comparison.csv", effects)
    freeze_json(output / "analysis.json", effects)

    diagnostic_fields = (
        "expected_gates",
        "mean_gated_bits",
        "mean_changed_from_proposal",
        "mean_changed_from_guide",
        "bat_evaluations",
        "iga_evaluations",
        "bat_archive_improvements",
    )
    diagnostics = []
    for dataset in groups:
        for arm in HYBRIDS:
            runs = [r for r in rows if r["dataset"] == dataset and r["arm"] == arm]
            diagnostics.append(
                {
                    "dataset": dataset,
                    "arm": arm,
                    **{key: mean(r[key] for r in runs) for key in diagnostic_fields},
                }
            )
    write_csv(output / "mutation_diagnostics.csv", diagnostics)

    def table(headers, values):
        heading = "".join(f"<th>{escape(h)}</th>" for h in headers)
        body = "".join(
            "<tr>" + "".join(f"<td>{escape(str(v))}</td>" for v in row) + "</tr>" for row in values
        )
        return f"<table><tr>{heading}</tr>{body}</table>"

    def figure(path, caption):
        data = base64.b64encode(path.read_bytes()).decode("ascii")
        label = escape(caption)
        return f'<figure><img alt="{label}" src="data:image/png;base64,{data}"><figcaption>{label}</figcaption></figure>'

    overview = (
        "Each arm uses 10,000 objective evaluations and optimizer seeds 0, 11 and 29 "
        "on three synthetic development matrices and the yeast CDC15 development matrix. "
        "The paired hybrids use bat mutation probabilities 2/52 and 1/(genes + conditions). "
        "They use the same scored "
        "initial populations and paper inertia horizon of 624. Original IBA uses its own "
        "population, initialization, inertia, acoustics and ordinary bit flips."
    )
    interpretation = (
        "A gated bit flips the incoming proposal bit. Every other bit copies the guide. "
        "The two distance columns measure changes from the incoming proposal and from the guide "
        "before repair. The displayed means give each seed equal weight. "
        "The schedule can assign different amounts of bat and genetic work as trajectories diverge."
    )
    comparisons = table(
        (
            "Matrix",
            "Reference",
            "Scaled cost",
            "Reference cost",
            "Cost gain",
            "W/T/L",
            "Cell-Jaccard change",
        ),
        [
            (
                r["dataset"],
                r["reference"],
                f"{r['scaled_mean_cost']:.6f}",
                f"{r['reference_mean_cost']:.6f}",
                f"{r['relative_cost_gain']:+.2%}",
                f"{r['wins']}/{r['ties']}/{r['losses']}",
                "Unavailable" if r["recovery_change"] is None else f"{r['recovery_change']:+.4f}",
            )
            for r in effects
        ],
    )
    diagnostics_table = table(
        (
            "Matrix",
            "Hybrid",
            "Expected gates",
            "Observed gates",
            "Changed from proposal",
            "Changed from guide",
            "Bat calls",
            "IGA calls",
            "Bat archive gains",
        ),
        [
            [r["dataset"], r["arm"], *(f"{r[key]:.2f}" for key in diagnostic_fields)]
            for r in diagnostics
        ],
    )
    figures = []
    for dataset, arms in groups.items():
        write_convergence(output, dataset, arms)
        figures.append(figure(output / f"{dataset}_convergence.png", f"{dataset} convergence"))
    for directory, arm, config in jobs:
        if config["data"]["source"] != "csv":
            continue
        run_directory = directory / arm
        data, runs, _ = load_experiment(run_directory)
        run = next(r for r in runs if r.metadata["seed"] == 11)
        destination = run_directory / "figures"
        plot_heatmap(data, run, destination, label=arm)
        path = destination / f"{run.metadata['run_id']}_heatmap.png"
        figures.append(figure(path, f"CDC15 · {arm} · seed 11"))

    title = "Bat mutation scaling in the selected hybrid"
    document = (
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" '
        'content="width=device-width,initial-scale=1">'
        f"<title>{title}</title><style>body{{font:16px system-ui,sans-serif;max-width:1280px;margin:"
        "32px auto;padding:0 20px;color:#172033}img{width:100%;height:auto}"
        "table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:8px;text-align:left;"
        "border-bottom:1px solid #d8dee9}th{background:#edf2f7}figure{margin:28px 0}</style>"
        f"<h1>{title}</h1><p>{overview}</p>"
        "<h2>Paired final results</h2><p>Positive gain means lower cost. "
        "W/T/L counts wins, ties and losses for the scaled hybrid.</p>"
        + comparisons
        + f"<h2>Mutation measurements</h2><p>{interpretation}</p>"
        + diagnostics_table
        + '<p><a href="comparison.csv">Paired results</a> · <a href="summary.csv">Per-run data and '
        'objective components</a> · <a href="mutation_diagnostics.csv">Mutation measurements</a></p>'
        + "".join(figures)
        + "</html>"
    )
    (output / "report.html").write_text(document, encoding="utf-8")
    for row in effects:
        print(f"{row['dataset']} vs {row['reference']}: {row['relative_cost_gain']:+.3%}")
    print(f"Report: {output / 'report.html'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"

    from scripts.study_original_iba_refinement import make_jobs, read_jobs, serialize_jobs
    from scripts.tune_optimizer_variants import completed_job, freeze_json

    output = args.output
    if args.report_only:
        jobs = read_jobs(output, "trials.json")
    else:
        jobs = make_jobs(output, configurations())
        output.mkdir(parents=True, exist_ok=args.resume)
        freeze_study(output, jobs)
        freeze_json(output / "trials.json", serialize_jobs(output, jobs))
        pending = [job for job in jobs if completed_job(job, recover=True) is None]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(run_job, pending))
    write_report(output, jobs)


if __name__ == "__main__":
    main()
