"""Test IGA on the scaled hybrid at equal total and equal bat work."""

import argparse
import base64
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from html import escape
from pathlib import Path
from shutil import copytree
from statistics import mean

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/optimizer_study/hybrid_mutation_scaling"
ARMS = ("scaled_hybrid", "bat_only", "matched_bat", "original_iba")


def bat_only_config(config, label, budget, seeds):
    from scripts.benchmark_optimizer_variants import phase_control

    control = phase_control(config, "iba", budget)
    control["experiment"].update(name=label, seeds=list(seeds))
    return control


def verify_pair(hybrid, full, matched):
    on, off, prefix = (r.metadata for r in (hybrid, full, matched))
    work = on["phase_evaluations"]
    if (
        len({m["seed"] for m in (on, off, prefix)}) != 1
        or len({m["inertia_horizon"] for m in (on, off, prefix)}) != 1
        or off["evaluations"] != on["evaluations"]
        or prefix["evaluations"] != work["initialization"] + work["iba"]
        or prefix["phase_evaluations"] != {**work, "iga": 0}
        or off["phase_evaluations"]
        != {
            "initialization": work["initialization"],
            "iba": work["iba"] + work["iga"],
            "iga": 0,
        }
    ):
        raise ValueError("Ablation seeds, phase budgets or inertia horizons differ")
    if len({m["initialization_sha256"] for m in (on, off, prefix)}) != 1:
        raise ValueError("Ablation runs started from different scored populations")
    history = {p.evaluations: p.scores for p in full.history}
    for point in matched.history:
        if point.evaluations in history and point.scores != history[point.evaluations]:
            raise ValueError("Matched bat control disagrees with full bat-only history")
    capture = off["matched_archive"].get(str(prefix["evaluations"]))
    bic = matched.biclusters[0]
    if capture != {
        "cost": prefix["best_score"]["cost"],
        "rows": list(bic.rows),
        "columns": list(bic.columns),
    }:
        raise ValueError("Matched bat control disagrees with the full run at its exact budget")


def run_control(job, cutoffs):
    from iga_iba.encoding import decode
    from scripts.benchmark_optimizer_variants import population_digest
    from scripts.hybrid_ablation import DiagnosticContext, run_arm

    class BatContext(DiagnosticContext):
        def initialize(self, masks=None):
            self.matched_archive = {}
            population = super().initialize(masks)
            self.initial_digest = population_digest(population)
            return population

        def evaluate(self, mask):
            evaluated = super().evaluate(mask)
            if self.evaluations in cutoffs:
                bic = decode(self.best_mask, **self.dimensions)
                self.matched_archive[str(self.evaluations)] = {
                    "cost": self.best_score.cost,
                    "rows": list(bic.rows),
                    "columns": list(bic.columns),
                }
            return evaluated

        def result(self, **kwargs):
            return super().result(
                **kwargs,
                matched_archive=self.matched_archive,
                initialization_sha256=self.initial_digest,
            )

    return run_arm(job, context_type=BatContext)


def prepare_jobs(output, source):
    from iga_iba.results import load_experiment
    from scripts.study_original_iba_refinement import read_jobs, validate_saved_job

    study = json.loads((source / "study.json").read_text(encoding="utf-8"))
    source_hash = hashlib.sha256()
    for path in sorted((ROOT / "src/iga_iba").rglob("*.py")):
        source_hash.update(path.relative_to(ROOT).as_posix().encode())
        source_hash.update(path.read_bytes())
    if source_hash.hexdigest() != study["source_sha256"]:
        raise ValueError("Optimizer source differs from the observed scaled hybrid")
    refs, new = [], []
    for job in read_jobs(source, "trials.json"):
        directory, label, config = job
        if label not in ("scaled_hybrid", "original_iba"):
            continue
        dataset = directory.name
        validate_saved_job(job, study["datasets"][dataset])
        _, runs, _ = load_experiment(directory / label)
        dest = output / dataset
        refs.append(((dest, label, config), directory / label))
        if label != "scaled_hybrid":
            continue
        search = config["search"]
        if (
            search["max_evaluations"],
            search["population_size"],
            config["iba"].get("inertia_horizon"),
        ) != (10000, 32, 624):
            raise ValueError("Unexpected scaled hybrid evaluation budget or inertia settings")
        if (
            config["iba"]["mutation_probability"] != "auto"
            or config["hybrid"]["bat_mutation"] != "best_guided_flip"
        ):
            raise ValueError("Scaled hybrid lacks automatic best-guided mutation")
        full = bat_only_config(
            config, "bat_only", search["max_evaluations"], config["experiment"]["seeds"]
        )
        cutoffs = set()
        for run in runs:
            work = run.metadata["phase_evaluations"]
            budget = work["initialization"] + work["iba"]
            seed = run.metadata["seed"]
            cutoffs.add(budget)
            matched = bat_only_config(config, "matched_bat", budget, [seed])
            new.append(((dest / f"seed_{seed}", "matched_bat", matched), ()))
        new.append(((dest, "bat_only", full), sorted(cutoffs)))
    return deepcopy(study), refs, new


def load_groups(output, jobs):
    from iga_iba.results import load_experiment
    from scripts.study_original_iba_refinement import validate_saved_job

    study = json.loads((output / "study.json").read_text(encoding="utf-8"))
    groups, seen_datasets = {}, set()
    for job in jobs:
        directory, label, _ = job
        dataset = directory.relative_to(output).parts[0]
        seen_datasets.add(dataset)
        validate_saved_job(job, study["datasets"][dataset])
        _, runs, manifest = load_experiment(directory / label)
        arm = groups.setdefault(manifest["dataset_id"], {}).setdefault(label, {})
        for run in runs:
            seed = run.metadata["seed"]
            if seed in arm:
                raise ValueError("Repeated seed in frozen ablation")
            arm[seed] = run
    if seen_datasets != set(study["datasets"]) or len(groups) != len(seen_datasets):
        raise ValueError("Incomplete frozen dataset coverage")
    for arms in groups.values():
        if set(arms) != set(ARMS) or any(
            set(runs) != set(arms["scaled_hybrid"]) for runs in arms.values()
        ):
            raise ValueError("Incomplete ablation pair")
        for seed, run in arms["scaled_hybrid"].items():
            verify_pair(run, arms["bat_only"][seed], arms["matched_bat"][seed])
    return groups


def summarize(groups):
    rows, effects = [], []
    for dataset, arms in groups.items():
        for label in ARMS:
            for seed, run in arms[label].items():
                meta = run.metadata
                size = meta["settings"]["population_size"]
                work = meta.get("phase_evaluations", {"iba": meta["evaluations"] - size, "iga": 0})
                rows.append(
                    {
                        "dataset": dataset,
                        "arm": label,
                        "seed": seed,
                        "evaluations": meta["evaluations"],
                        "bat_evaluations": work["iba"],
                        "iga_evaluations": work["iga"],
                        "iga_improvements": meta.get("phase_diagnostics", {})
                        .get("iga", {})
                        .get("improvements", 0),
                        "cell_jaccard": meta["metrics"]["cell_jaccard"]["value"],
                        **meta["best_score"],
                    }
                )
        for candidate, reference in (
            ("scaled_hybrid", "bat_only"),
            ("scaled_hybrid", "matched_bat"),
            ("scaled_hybrid", "original_iba"),
            ("bat_only", "original_iba"),
        ):
            paired = [(run, arms[reference][seed]) for seed, run in arms[candidate].items()]
            costs = [
                (a.metadata["best_score"]["cost"], b.metadata["best_score"]["cost"])
                for a, b in paired
            ]
            gains = [b - a for a, b in costs]
            recovery = [
                (
                    a.metadata["metrics"]["cell_jaccard"]["value"],
                    b.metadata["metrics"]["cell_jaccard"]["value"],
                )
                for a, b in paired
            ]
            differences = [a - b for a, b in recovery if a is not None and b is not None]
            baseline = mean(b for _, b in costs)
            effects.append(
                {
                    "dataset": dataset,
                    "candidate": candidate,
                    "reference": reference,
                    "mean_cost": mean(a for a, _ in costs),
                    "reference_cost": baseline,
                    "absolute_gain": mean(gains),
                    "relative_gain": mean(gains) / baseline,
                    "wins": sum(d > 1e-12 for d in gains),
                    "ties": sum(abs(d) <= 1e-12 for d in gains),
                    "losses": sum(d < -1e-12 for d in gains),
                    "recovery_change": mean(differences) if differences else None,
                }
            )
    return rows, effects


def report(output, jobs):
    import matplotlib

    from scripts.benchmark_optimizer_variants import write_convergence
    from scripts.tune_optimizer_variants import freeze_json, write_csv

    matplotlib.use("Agg")
    groups = load_groups(output, jobs)
    rows, effects = summarize(groups)
    write_csv(output / "summary.csv", rows)
    write_csv(output / "comparison.csv", effects)
    freeze_json(output / "analysis.json", effects)
    figures = []

    def add_plot(dataset, arms):
        write_convergence(output, dataset, arms)
        encoded = base64.b64encode((output / f"{dataset}_convergence.png").read_bytes()).decode()
        label = escape(dataset)
        figures.append(
            f'<figure><img alt="{label} convergence" src="data:image/png;base64,{encoded}"><figcaption>{label}</figcaption></figure>'
        )

    for dataset, arms in groups.items():
        add_plot(dataset, {name: list(arms[name].values()) for name in ARMS})
    pilot = "spellman_cdc15_orf256"
    pilot_runs = {name: groups[pilot][name][29] for name in ARMS}
    add_plot(f"{pilot}_optimizer_seed_29", {name: [run] for name, run in pilot_runs.items()})
    hybrid = pilot_runs["scaled_hybrid"]
    events = hybrid.metadata["phase_events"]
    first_iga = next(event["start"] for event in events if event["phase"] == 2)
    bat_clock = hybrid.metadata["phase_evaluations"]["initialization"]
    bat_history = {p.evaluations: p.scores["best_cost"] for p in pilot_runs["bat_only"].history}
    divergence = ""
    for event, point in zip(events, hybrid.history, strict=True):
        if event["phase"] == 1:
            bat_clock += event["end"] - event["start"]
            if bat_clock in bat_history and bat_history[bat_clock] != point.scores["best_cost"]:
                divergence = f"The first cost difference at a shared bat checkpoint occurred at {bat_clock:,} bat-plus-initialization evaluations ({point.evaluations:,} total for the hybrid)."
                break
    pilot_costs = {name: run.metadata["best_score"]["cost"] for name, run in pilot_runs.items()}
    pilot_work = hybrid.metadata["phase_diagnostics"]["iga"]
    pilot_note = (
        f"CDC15 seed 29 ended at cost {pilot_costs['scaled_hybrid']:.6f} with IGA, "
        f"{pilot_costs['bat_only']:.6f} with full bat-only, {pilot_costs['matched_bat']:.6f} with matched bat-only "
        f"and {pilot_costs['original_iba']:.6f} with original IBA. The first genetic burst started after {first_iga:,} evaluations. "
        f"IGA spent {pilot_work['evaluations']} evaluations and made {pilot_work['improvements']} direct archive improvements. {divergence}"
    )
    full_rows = [r for r in rows if r["arm"] == "scaled_hybrid"]
    phase_note = (
        f"IGA made {sum(r['iga_improvements'] for r in full_rows)} direct archive improvements across "
        f"{sum(r['iga_evaluations'] for r in full_rows):,} charged evaluations. Matched bat convergence uses each "
        "seed's final best cost after that seed reaches its own cutoff."
    )

    table_rows = []
    for row in effects:
        recovery = row["recovery_change"]
        values = (
            row["dataset"],
            row["candidate"],
            row["reference"],
            f"{row['mean_cost']:.6f}",
            f"{row['reference_cost']:.6f}",
            f"{row['relative_gain']:+.2%}",
            f"{row['wins']}/{row['ties']}/{row['losses']}",
            "Unavailable" if recovery is None else f"{recovery:+.4f}",
        )
        table_rows.append(
            "<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in values) + "</tr>"
        )
        print(
            f"{row['dataset']} {row['candidate']} vs {row['reference']}: {row['relative_gain']:+.3%}"
        )
    document = (
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        "<title>Scaled hybrid IGA ablation</title><style>body{font:16px system-ui,sans-serif;max-width:1250px;margin:32px auto;padding:0 20px;color:#172033}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:8px;text-align:left;border-bottom:1px solid #ddd}figure{margin:28px 0}</style>"
        "<h1>Scaled hybrid IGA ablation</h1><p>The scaled hybrid, bat-only control and original IBA use 10,000 evaluations. The matched bat control stops after initialization and exactly the hybrid's bat work for each seed. Each scaled arm starts from the same 32 scored masks, uses automatic best-guided mutation and keeps paper inertia horizon 624.</p>"
        "<p>Results pair optimizer seeds 0, 11 and 29 on four development matrices. Positive cost gain favors the candidate. W/T/L counts paired wins, ties and losses.</p>"
        "<table><tr><th>Matrix</th><th>Candidate</th><th>Reference</th><th>Candidate cost</th><th>Reference cost</th><th>Cost gain</th><th>W/T/L</th><th>Cell-Jaccard change</th></tr>"
        + "".join(table_rows)
        + f"</table><p>{phase_note}</p><h2>CDC15 seed 29</h2><p>{pilot_note}</p>"
        + '<p><a href="comparison.csv">Paired effects</a> · <a href="summary.csv">Per-seed cost, phase work and objective components</a></p>'
        + "".join(figures)
        + "</html>"
    )
    (output / "report.html").write_text(document, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--reference", type=Path, default=SOURCE)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[name] = "1"
    from scripts.study_original_iba_refinement import read_jobs, serialize_jobs
    from scripts.tune_optimizer_variants import completed_job, freeze_json

    output = args.output
    if args.report_only:
        report(output, read_jobs(output, "trials.json"))
        return
    study, refs, new = prepare_jobs(output, args.reference)
    output.mkdir(parents=True, exist_ok=args.resume)
    jobs = [job for job, _ in [*refs, *new]]
    freeze_json(output / "study.json", study)
    freeze_json(output / "trials.json", serialize_jobs(output, jobs))
    for job, source in refs:
        directory, label, _ = job
        if completed_job(job, recover=True) is None:
            copytree(source, directory / label)
    pending = [(job, cutoffs) for job, cutoffs in new if completed_job(job, recover=True) is None]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(run_control, (job for job, _ in pending), (cuts for _, cuts in pending)))
    report(output, jobs)


if __name__ == "__main__":
    main()
