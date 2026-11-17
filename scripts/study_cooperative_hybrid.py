"""Develop and evaluate persistent cooperative IGA–IBA using completed searches."""

import argparse
import base64
import csv
import hashlib
import io
import json
import os
import tomllib
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import deepcopy
from dataclasses import asdict
from html import escape
from pathlib import Path
from statistics import mean

import numpy as np

from iga_iba.config import load_config, resolved_settings
from iga_iba.data import load_expression, make_synthetic
from iga_iba.metrics import cell_jaccard
from iga_iba.results import (
    canonical_json,
    dataset_fingerprint,
    load_experiment,
    read_json,
    write_json,
)
from iga_iba.types import Bicluster, ExpressionData

ROOT = Path(__file__).resolve().parents[1]


def freeze_json(path, value):
    path = Path(path)
    if path.exists():
        if canonical_json(read_json(path)) != canonical_json(value):
            raise ValueError(f"Inputs differ from frozen {path}")
        return
    temporary = path.with_suffix(path.suffix + ".tmp")
    write_json(temporary, value)
    temporary.replace(path)


def make_study_synthetic(pattern, shape, noise, seed):
    if pattern not in ("linear", "nonlinear", "competing"):
        raise ValueError("Unknown planted pattern")
    if len(shape) != 2 or min(shape) < 8 or not np.isfinite(noise) or noise < 0:
        raise ValueError("Invalid study matrix dimensions or noise")
    rng = np.random.default_rng(seed)
    g, c = shape
    values = rng.normal(size=shape)
    size, columns = round(0.2 * g), c // 2
    selected = rng.choice(g, size=size * (2 if pattern == "competing" else 1), replace=False)
    blocks = []
    kinds = ("linear", "nonlinear") if pattern == "competing" else (pattern,)
    for i, kind in enumerate(kinds):
        rows = tuple(sorted(int(x) for x in selected[i * size : (i + 1) * size]))
        cols = tuple(sorted(int(x) for x in rng.choice(c, size=columns, replace=False)))
        u = np.linspace(0, 1, columns)
        profile = 2 * u - 1 if kind == "linear" else np.sin(2 * np.pi * u)
        block = rng.uniform(0.5, 2, size=(size, 1)) * profile
        block += rng.normal(size=(size, 1))
        block += rng.normal(scale=noise, size=(size, columns))
        values[np.ix_(rows, cols)] = block
        blocks.append(Bicluster(rows, cols))
    return ExpressionData(
        values, tuple(f"g{i}" for i in range(g)), tuple(f"c{i}" for i in range(c))
    ), blocks


def save_matrix(path, data):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream)
    writer.writerow(["gene_id", *data.condition_ids])
    writer.writerows(
        [gene, *(format(float(v), ".17g") for v in values)]
        for gene, values in zip(data.gene_ids, data.values, strict=True)
    )
    payload = stream.getvalue().encode("utf-8")
    if path.exists() and path.read_bytes() != payload:
        raise ValueError(f"Matrix differs from frozen input: {path}")
    path.write_bytes(payload)


def write_config(path, config):
    lines = []
    for section, values in config.items():
        lines.append(f"[{section}]")
        lines.extend(f"{key} = {json.dumps(value)}" for key, value in values.items())
        lines.append("")
    text = "\n".join(lines)
    if tomllib.loads(text) != config:
        raise ValueError("Trial TOML does not reproduce configuration")
    path.write_text(text, encoding="utf-8")


def source_fingerprint():
    files = sorted((ROOT / "src/iga_iba").rglob("*.py")) + [Path(__file__).resolve()]
    digest = hashlib.sha256()
    for path in files:
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def source_files():
    paths = sorted((ROOT / "src/iga_iba").rglob("*.py")) + [Path(__file__).resolve()]
    return {
        str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths
    }


def prepare_datasets(study, stage, output):
    if stage == "confirmation" and len(set(study[stage]["real_matrices"])) != 3:
        raise ValueError("Confirmation requires three declared independent real matrices")
    directory = output / "matrices"
    directory.mkdir(exist_ok=True)
    cases = []
    if stage == "development":
        for seed in study[stage]["matrix_seeds"]:
            data, truth = make_synthetic(seed=seed)
            path = directory / f"synthetic_{seed}.csv"
            save_matrix(path, data)
            cases.append({"name": f"synthetic_{seed}", "path": str(path), "truth": [asdict(truth)]})
    else:
        seed = study[stage]["first_matrix_seed"]
        for pattern in ("linear", "nonlinear", "competing"):
            for shape in ((40, 12), (128, 20)):
                for noise in (0.05, 0.20):
                    data, truths = make_study_synthetic(pattern, shape, noise, seed)
                    name = f"{pattern}_{shape[0]}x{shape[1]}_noise{noise}_{seed}"
                    path = directory / f"{name}.csv"
                    save_matrix(path, data)
                    cases.append(
                        {"name": name, "path": str(path), "truth": [asdict(t) for t in truths]}
                    )
                    seed += 1
    for relative in study[stage]["real_matrices"]:
        path = (ROOT / relative).resolve()
        data = load_expression(path)
        if stage == "confirmation" and (data.values.shape[0] < 256 or data.values.shape[1] < 10):
            raise ValueError("Confirmation GEO matrix must have at least 256 genes and 10 samples")
        cases.append({"name": path.stem, "path": str(path), "truth": []})
    for case in cases:
        case["fingerprint"] = dataset_fingerprint(load_expression(Path(case["path"])))
    return cases


def configurations(study, stage, output):
    if stage == "confirmation":
        selected = read_json(output.parent / "development/selection.json")
        if not selected["development_pass"]:
            raise ValueError("The candidate has not passed development selection")
        if selected.get("source") != source_fingerprint():
            raise ValueError("Source differs from the frozen development selection")
        return selected["configurations"], selected["primary_refs"]
    base = load_config(ROOT / "configs/hybrid_cooperative.toml")
    base["search"]["max_generations"] = study["search"]["max_rounds"]
    if "warmup_patience" in study["search"]:
        base["hybrid"]["warmup_patience"] = study["search"]["warmup_patience"]
    configs = {}
    for bat, genetic in study[stage]["round_steps"]:
        cfg = deepcopy(base)
        cfg["hybrid"].update(iba_sweeps_per_round=bat, iga_generations_per_round=genetic)
        label = f"hybrid_{bat}_{genetic}"
        configs[label] = cfg
        disabled = deepcopy(cfg)
        disabled["hybrid"]["exchange_enabled"] = False
        configs[f"independent_{bat}_{genetic}"] = disabled
    for name in ("iba", "iga"):
        cfg = deepcopy(base)
        cfg.pop("hybrid")
        cfg["experiment"]["algorithms"] = [name]
        if name == "iga":
            cfg["search"]["population_size"] = base["hybrid"]["iga_population_size"]
        factor = base["hybrid"][
            f"{name}_sweeps_per_round" if name == "iba" else "iga_generations_per_round"
        ]
        cfg["search"]["max_generations"] *= factor
        cfg["search"]["stagnation_patience"] = study["search"]["standalone_patience"]
        configs[f"component_{name}"] = cfg
    for name, file in (
        ("original_iba", "ba_iba_comparison"),
        ("original_iga", "ga_iga_comparison"),
        ("tuned_iba", "iba_tuned"),
        ("tuned_iga", "iga_tuned"),
    ):
        cfg = load_config(ROOT / "configs" / f"{file}.toml")
        cfg["experiment"]["algorithms"] = [name.split("_")[-1]]
        cfg["search"].update(
            max_evaluations=1000000, stagnation_patience=study["search"]["standalone_patience"]
        )
        configs[name] = cfg
    return configs, {}


def build_trials(study, stage):
    trials = []
    for case in study["datasets"]:
        for arm, template in study["configurations"].items():
            for seed in study[stage]["optimizer_seeds"]:
                config = deepcopy(template)
                directory = Path(study["output"]) / case["name"] / arm / f"seed_{seed}"
                config["experiment"].update(name=arm, seeds=[seed], output_dir=str(directory))
                config["data"].update(source="csv", path=case["path"])
                trials.append(
                    {
                        "dataset": case["name"],
                        "arm": arm,
                        "seed": seed,
                        "config": config,
                        "fingerprint": case["fingerprint"],
                        "truth": case["truth"],
                        "output": str(directory),
                        "source": study["source"],
                    }
                )
    return trials


def run_trial(trial):
    from iga_iba.experiments import run_experiment

    directory = Path(trial["output"])
    stamp = hashlib.sha256(canonical_json(trial).encode()).hexdigest()
    if source_fingerprint() != trial["source"]:
        raise ValueError("Numerical source differs from the frozen study")
    if directory.exists() and not (directory / "trial_fingerprint.txt").exists():
        suffix = 1
        preserved = directory.with_name(f"{directory.name}.incomplete_{suffix}")
        while preserved.exists():
            suffix += 1
            preserved = directory.with_name(f"{directory.name}.incomplete_{suffix}")
        if preserved.resolve().parent != directory.resolve().parent:
            raise ValueError("Incomplete trial recovery must stay in its parent directory")
        directory.rename(preserved)
    if not directory.exists():
        directory.parent.mkdir(parents=True, exist_ok=True)
        path = directory.parent / f"seed_{trial['seed']}.toml"
        write_config(path, trial["config"])
        run_experiment(path, output_dir=directory)
        _, completed, _ = load_experiment(directory)
        if len(completed) != 1:
            raise ValueError(f"Trial failed and remains available for retry: {directory}")
        (directory / "trial_fingerprint.txt").write_text(stamp, encoding="utf-8")
    return read_trial(trial)


def read_trial(trial):
    directory = Path(trial["output"])
    marker = directory / "trial_fingerprint.txt"
    stamp = hashlib.sha256(canonical_json(trial).encode()).hexdigest()
    if not marker.is_file() or marker.read_text(encoding="utf-8") != stamp:
        raise ValueError(f"Incomplete or mismatched frozen trial: {directory}")
    _, runs, manifest = load_experiment(directory)
    if len(runs) != 1 or manifest["dataset_fingerprint"] != trial["fingerprint"]:
        raise ValueError(f"Trial did not yield the expected valid result: {directory}")
    result = runs[0]
    expected = resolved_settings(
        trial["config"], result.metadata["dataset_shape"], algorithm=result.metadata["algorithm"]
    )
    if expected != result.metadata["settings"] or result.metadata["seed"] != trial["seed"]:
        raise ValueError(f"Trial settings differ from frozen inputs: {directory}")
    score = result.metadata["best_score"]
    truth = [Bicluster(tuple(t["rows"]), tuple(t["columns"])) for t in trial["truth"]]
    return {
        "dataset": trial["dataset"],
        "arm": trial["arm"],
        "seed": trial["seed"],
        "cost": score["cost"],
        "genes": score["gene_count"],
        "conditions": score["condition_count"],
        "correlation": score["mean_correlation"],
        "dispersion": score["correlation_std"],
        "recovery": max(cell_jaccard(result.biclusters[0], t) for t in truth) if truth else None,
        "evaluations": result.metadata["evaluations"],
        "stop_reason": result.metadata["stop_reason"],
        "elapsed_seconds": result.metadata["elapsed_seconds"],
        "output": str(directory),
    }


def validate_coverage(trials, rows):
    expected = {(r["dataset"], r["arm"], r["seed"]) for r in trials}
    observed = {(r["dataset"], r["arm"], r["seed"]) for r in rows}
    if len(expected) != len(trials) or len(observed) != len(rows) or expected != observed:
        raise ValueError(
            "Incomplete study or duplicate trial identities; final selection requires all frozen trials"
        )


def summarize_quality(rows, primary_refs):
    costs, recovery, seeds = {}, {}, {}
    for row in rows:
        key = row["dataset"], row["arm"]
        costs.setdefault(key, []).append(float(row["cost"]))
        seeds.setdefault(key, set()).add(row["seed"])
        if row.get("recovery") is not None:
            recovery.setdefault(key, []).append(float(row["recovery"]))
    datasets = sorted({d for d, arm in costs if arm == "hybrid"})
    if not datasets:
        raise ValueError("No hybrid outcomes available")
    comparisons = []
    for comparator in (primary_refs["iga"], primary_refs["iba"], "exchange_disabled"):
        gains = []
        for dataset in datasets:
            if seeds.get((dataset, comparator)) != seeds[dataset, "hybrid"]:
                raise ValueError("Primary comparisons have different seed coverage")
            reference = mean(costs[dataset, comparator])
            gains.append((reference - mean(costs[dataset, "hybrid"])) / reference)
        rng = np.random.default_rng(1207)
        bootstrap = np.mean(rng.choice(gains, size=(10000, len(gains)), replace=True), axis=1)
        lower = float(np.quantile(bootstrap, 0.05 / 3))
        threshold = 0.0 if comparator == "exchange_disabled" else 0.01
        comparisons.append(
            {
                "reference": comparator,
                "mean_gain": mean(gains),
                "lower_quantile": 0.05 / 3,
                "adjusted_lower_bound": lower,
                "interval": np.quantile(bootstrap, [0.025, 0.975]).tolist(),
                "wins": sum(g > 1e-12 for g in gains),
                "ties": sum(abs(g) <= 1e-12 for g in gains),
                "losses": sum(g < -1e-12 for g in gains),
                "passed": mean(gains) >= threshold
                and lower > 0
                and (
                    comparator == "exchange_disabled"
                    or sum(g > 1e-12 for g in gains) > len(gains) / 2
                ),
                "datasets": dict(zip(datasets, gains, strict=True)),
            }
        )
    recovery_differences = {}
    for comparator in primary_refs.values():
        differences = [
            mean(recovery[d, "hybrid"]) - mean(recovery[d, comparator])
            for d in datasets
            if (d, "hybrid") in recovery
        ]
        recovery_differences[comparator] = mean(differences) if differences else None
    recovery_pass = all(value is None or value >= -0.02 for value in recovery_differences.values())
    safety_limited = sum(
        r["arm"] in {"hybrid", "exchange_disabled", *primary_refs.values()}
        and r.get("stop_reason", "stagnation") != "stagnation"
        for r in rows
    )
    return {
        "comparisons": comparisons,
        "recovery_difference": recovery_differences,
        "recovery_pass": recovery_pass,
        "safety_limited_runs": safety_limited,
        "success": len(datasets) >= 2
        and all(c["passed"] for c in comparisons)
        and recovery_pass
        and not safety_limited,
    }


def choose_reference(rows, names):
    datasets = sorted({row["dataset"] for row in rows})
    averages = {
        (d, n): mean(r["cost"] for r in rows if r["dataset"] == d and r["arm"] == n)
        for d in datasets
        for n in names
    }

    def rank(name):
        ranks = [1 + sum(averages[d, n] < averages[d, name] for n in names) for d in datasets]
        normalized = [averages[d, name] / min(averages[d, n] for n in names) for d in datasets]
        return mean(ranks), mean(normalized), name

    return min(names, key=rank)


def development_eligible(analysis):
    """Select a promising pilot; confidence decisions belong to confirmation."""
    return (
        analysis["recovery_pass"]
        and not analysis["safety_limited_runs"]
        and all(row["mean_gain"] > 0 and row["losses"] == 0 for row in analysis["comparisons"])
    )


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def report(output, rows, analysis, primary_refs, stage):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    from iga_iba.plots import plot_heatmap

    panels, summaries, contributions = [], [], []
    datasets = sorted({r["dataset"] for r in rows})
    arms = sorted({r["arm"] for r in rows})
    for dataset in datasets:
        figure, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
        groups = [[r for r in rows if r["dataset"] == dataset and r["arm"] == arm] for arm in arms]
        axes[0].boxplot([[r["cost"] for r in group] for group in groups], tick_labels=arms)
        axes[0].tick_params(axis="x", labelrotation=55, labelsize=7)
        axes[0].set_ylabel("Final cost (lower is better)")
        for group in groups:
            representative = sorted(group, key=lambda r: r["cost"])[len(group) // 2]
            data, runs, _ = load_experiment(Path(representative["output"]))
            result = runs[0]
            axes[1].step(
                [p.evaluations for p in result.history],
                [p.scores.get("best_cost", np.nan) for p in result.history],
                where="post",
                label=representative["arm"],
                linewidth=1.2,
            )
            axes[1].scatter(
                result.metadata["evaluations"], result.metadata["best_score"]["cost"], s=13
            )
            summaries.append(
                {
                    "dataset": dataset,
                    "arm": representative["arm"],
                    "mean_cost": mean(r["cost"] for r in group),
                    "mean_recovery": mean(r["recovery"] for r in group if r["recovery"] is not None)
                    if group[0]["recovery"] is not None
                    else None,
                    "mean_genes": mean(r["genes"] for r in group),
                    "mean_conditions": mean(r["conditions"] for r in group),
                }
            )
            for row in group:
                _, saved, _ = load_experiment(Path(row["output"]))
                events = saved[0].metadata.get("exchanges", [])
                if events:
                    contributions.append(
                        {
                            "dataset": dataset,
                            "arm": row["arm"],
                            "seed": row["seed"],
                            "genetic_guides": sum(
                                e["direction"] == "iga_to_iba" and e["archive_accepted"]
                                for e in events
                            ),
                            "bat_migrants": sum(
                                e["direction"] == "iba_to_iga" and e["population_accepted"]
                                for e in events
                            ),
                        }
                    )
            if representative["arm"] == "hybrid":
                images = plot_heatmap(data, result, output / "figures" / dataset, label=dataset)
                heatmap = next(p for p in images if p.suffix == ".png")
                panels.append((f"{dataset}, representative hybrid heatmap", heatmap))
        axes[1].set(
            xlabel="Actual objective evaluations",
            ylabel="Best cost",
            title="Run nearest each arm's median final cost",
        )
        axes[1].legend(fontsize=6)
        for axis in axes:
            axis.grid(alpha=0.2)
        figure.suptitle(dataset)
        image = output / f"{dataset}_quality.png"
        figure.savefig(image, dpi=140)
        plt.close(figure)
        panels.append((f"{dataset}, completed-run quality and actual endpoints", image))
    write_csv(output / "comparison.csv", summaries)
    write_csv(output / "contributions.csv", contributions)

    def table(records):
        if not records:
            return "<p>No accepted exchange records.</p>"
        columns = list(records[0])

        def display(value, column):
            if value is None:
                return "Unavailable"
            if isinstance(value, bool):
                return "Pass" if value else "Fail"
            if isinstance(value, float):
                return (
                    f"{value:+.2%}"
                    if column in ("mean_gain", "adjusted_lower_bound")
                    else f"{value:.4f}"
                )
            return escape(str(value))

        return (
            "<div class='scroll'><table><thead><tr>"
            + "".join(f"<th>{escape(k.replace('_', ' '))}</th>" for k in columns)
            + "</tr></thead><tbody>"
            + "".join(
                "<tr>" + "".join(f"<td>{display(row[k], k)}</td>" for k in columns) + "</tr>"
                for row in records
            )
            + "</tbody></table></div>"
        )

    figures = "".join(
        f'<figure><img alt="{escape(caption)}" src="data:image/png;base64,{base64.b64encode(path.read_bytes()).decode()}"><figcaption>{escape(caption)}</figcaption></figure>'
        for caption, path in panels
    )
    comparisons = [
        {
            k: row[k]
            for k in (
                "reference",
                "mean_gain",
                "adjusted_lower_bound",
                "wins",
                "ties",
                "losses",
                "passed",
            )
        }
        for row in analysis["comparisons"]
    ]
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Cooperative IGA–IBA {stage}</title><style>body{{font:16px/1.5 system-ui;max-width:1250px;margin:30px auto;padding:0 20px;color:#182a39}}.scroll{{overflow-x:auto}}table{{border-collapse:collapse;font-size:12px;width:100%}}td,th{{padding:8px;border-bottom:1px solid #d9e1e8;text-align:left}}img{{width:100%;height:auto}}figure{{margin:24px 0}}figcaption{{font-size:13px;color:#526476}}</style>
<h1>Cooperative IGA–IBA · {stage}</h1><p>Confirmation success criteria passed: {analysis["success"]}. Each method uses its own stopping settings. Final outcomes use actual endpoints. Convergence lines represent the seed nearest the median endpoint within each arm.</p>
<p>Primary IGA reference {escape(primary_refs["iga"])}. Primary IBA reference {escape(primary_refs["iba"])}. Recovery margin passed: {analysis["recovery_pass"]}. Safety-limited primary runs: {analysis["safety_limited_runs"]}.</p>
<h2>Quality comparisons</h2>{table(comparisons)}<h2>Dataset outcomes</h2>{table(summaries)}<h2>Useful exchange</h2><p>Accepted genetic guides and bat migrants describe observed transfers. Later bat-block gains in the saved runs are associations. The exchange-disabled comparison tests the aggregate benefit of interaction.</p>{table(contributions)}<h2>Shared figures</h2>{figures}</html>"""
    (output / "report.html").write_text(html, encoding="utf-8")


def finish(output, rows, configs, refs, stage):
    if stage == "development":
        refs = {
            name: choose_reference(
                rows,
                [arm for arm in configs if arm.endswith(name) and not arm.startswith("hybrid")],
            )
            for name in ("iga", "iba")
        }
        candidates = [arm for arm in configs if arm.startswith("hybrid_")]
        analyses = []
        for arm in candidates:
            aliases = {arm: "hybrid", arm.replace("hybrid_", "independent_"): "exchange_disabled"}
            normalized = [
                {**r, "arm": aliases.get(r["arm"], r["arm"])}
                for r in rows
                if r["arm"] in {*aliases, *refs.values()}
            ]
            analysis = summarize_quality(normalized, refs)
            analyses.append((arm, analysis, normalized))
        selected, analysis, normalized = min(
            analyses,
            key=lambda pair: (
                not development_eligible(pair[1]),
                -min(r["mean_gain"] for r in pair[1]["comparisons"]),
            ),
        )
        chosen = {
            "hybrid": configs[selected],
            "exchange_disabled": configs[selected.replace("hybrid_", "independent_")],
            **{name: configs[name] for name in refs.values()},
        }
        frozen_source = read_json(output / "study.json")["source"]
        eligible = development_eligible(analysis)
        if eligible:
            saved_files = read_json(output / "source_files.json")
            saved_package = {
                name: digest for name, digest in saved_files.items() if name.startswith("src")
            }
            current_package = {
                name: digest for name, digest in source_files().items() if name.startswith("src")
            }
            if current_package != saved_package:
                raise ValueError("Optimizer package source changed since the development pilot")
        write_json(
            output / "selection.json",
            {
                "selected": selected,
                "development_pass": eligible,
                "source": source_fingerprint(),
                "development_source": frozen_source,
                "primary_refs": refs,
                "configurations": chosen,
            },
        )
        write_json(output / "candidate_comparisons.json", {a: result for a, result, _ in analyses})
    else:
        normalized = rows
        analysis = summarize_quality(rows, refs)
    write_json(output / "analysis.json", analysis)
    report(output, normalized, analysis, refs, stage)
    print(
        json.dumps(
            {
                "success": analysis["success"],
                "primary_refs": refs,
                "comparisons": [
                    {
                        "reference": r["reference"],
                        "gain": r["mean_gain"],
                        "lower": r["adjusted_lower_bound"],
                    }
                    for r in analysis["comparisons"]
                ],
            },
            indent=2,
        ),
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("development", "confirmation"), default="development")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--config", type=Path, default=ROOT / "configs/cooperative_study.toml")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = "1"
    output = args.output.resolve()
    if args.report_only:
        manifest = read_json(output / "study.json")
        if manifest["stage"] == "confirmation" and manifest["source"] != source_fingerprint():
            raise ValueError("Analysis source differs from the frozen confirmation study")
        trials = read_json(output / "trials.json")
        rows = [read_trial(trial) for trial in trials]
        validate_coverage(trials, rows)
        finish(
            output, rows, manifest["configurations"], manifest["primary_refs"], manifest["stage"]
        )
        return
    if output.exists() and not args.resume:
        raise ValueError("Output already exists. Use --resume to validate and reuse saved runs")
    output.mkdir(parents=True, exist_ok=args.resume)
    study = tomllib.loads(args.config.read_text(encoding="utf-8"))
    configs, refs = configurations(study, args.stage, output)
    study.update(
        stage=args.stage,
        output=str(output),
        source=source_fingerprint(),
        configurations=configs,
        primary_refs=refs,
    )
    study["datasets"] = prepare_datasets(study, args.stage, output)
    trials = build_trials(study, args.stage)
    freeze_json(output / "study.json", study)
    freeze_json(output / "source_files.json", source_files())
    freeze_json(output / "trials.json", trials)
    rows = []
    with ProcessPoolExecutor(max_workers=study["execution"]["workers"]) as pool:
        pending = [pool.submit(run_trial, trial) for trial in trials]
        for future in as_completed(pending):
            row = future.result()
            rows.append(row)
            write_json(
                output / "summary.json",
                sorted(rows, key=lambda r: (r["dataset"], r["arm"], r["seed"])),
            )
            print(
                f"{len(rows)}/{len(trials)} {row['dataset']} {row['arm']} seed={row['seed']} cost={row['cost']:.6f} stop={row['stop_reason']}",
                flush=True,
            )
    write_csv(
        output / "summary.csv", sorted(rows, key=lambda r: (r["dataset"], r["arm"], r["seed"]))
    )
    validate_coverage(trials, rows)
    finish(output, rows, configs, refs, args.stage)


if __name__ == "__main__":
    main()
