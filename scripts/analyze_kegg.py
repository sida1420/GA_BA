"""Report KEGG over-representation in the saved fresh-validation biclusters."""

import argparse
import base64
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from datetime import date
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VALIDATION = ROOT / "results/optimizer_study/scaled_iba_validation"
SNAPSHOT = ROOT / "data/kegg_sce_20261116"
FILES = {
    "genes.tsv": "https://rest.kegg.jp/list/sce",
    "pathways.tsv": "https://rest.kegg.jp/list/pathway/sce",
    "links.tsv": "https://rest.kegg.jp/link/pathway/sce",
    "release.txt": "https://rest.kegg.jp/info/pathway",
}
MIN_BACKGROUND_GENES = 3
ALPHA = 0.05


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_snapshot(directory):
    genes = {
        line.split("\t", 1)[0].removeprefix("sce:")
        for line in (directory / "genes.tsv").read_text(encoding="utf-8").splitlines()
    }
    names = {}
    for line in (directory / "pathways.tsv").read_text(encoding="utf-8").splitlines():
        pathway, name = line.split("\t", 1)
        pathway = pathway.removeprefix("path:")
        if not re.fullmatch(r"sce\d{5}", pathway) or pathway in names:
            raise ValueError(f"Invalid or repeated KEGG pathway ID {pathway}")
        names[pathway] = name.removesuffix(" - Saccharomyces cerevisiae (budding yeast)")
    pathways = {pathway: set() for pathway in names}
    for line in (directory / "links.tsv").read_text(encoding="utf-8").splitlines():
        entry, pathway = line.split("\t")
        gene = entry.removeprefix("sce:")
        if not entry.startswith("sce:") or gene not in genes:
            raise ValueError(f"Unrecognized yeast gene in KEGG links: {entry}")
        pathway = pathway.removeprefix("path:")
        if pathway not in pathways:
            raise ValueError(f"Unrecognized KEGG pathway in links: {pathway}")
        pathways[pathway].add(gene)
    if not genes or not pathways or not any(pathways.values()):
        raise ValueError("Incomplete KEGG snapshot")
    return genes, names, pathways


def load_biclusters(validation):
    from iga_iba.results import load_experiment
    from scripts.study_original_iba_refinement import read_jobs, validate_saved_job

    study = json.loads((validation / "study.json").read_text(encoding="utf-8"))
    real = {name: spec for name, spec in study["datasets"].items() if spec["domain"] == "real"}
    selected, backgrounds = {}, {}
    expected = Counter()
    for job in read_jobs(validation, "trials.json"):
        directory, arm, _ = job
        if directory.name not in real:
            continue
        validate_saved_job(job, real[directory.name])
        data, runs, manifest = load_experiment(directory / arm)
        dataset = manifest["dataset_id"]
        background = (validation / f"{dataset}_background_genes.txt").read_text().splitlines()
        if len(background) != 256 or tuple(background) != data.gene_ids:
            raise ValueError(f"Eligible background differs from saved gene IDs for {dataset}")
        backgrounds[dataset] = set(background)
        for run in runs:
            seed = run.metadata["seed"]
            key = (dataset, arm, seed)
            if key in selected:
                raise ValueError(f"Repeated saved bicluster {key}")
            bic = run.biclusters[0]
            selected[key] = {data.gene_ids[index] for index in bic.rows}
            for kind, identifiers, indices in (
                ("gene", data.gene_ids, bic.rows),
                ("condition", data.condition_ids, bic.columns),
            ):
                expected.update((dataset, arm, seed, kind, identifiers[i]) for i in indices)
    expected_keys = {
        (dataset, arm, seed)
        for dataset in real
        for arm in ("scaled_bat_only", "original_iba")
        for seed in study["optimizer_seeds"]
    }
    if set(selected) != expected_keys or len(selected) != 16 or len(backgrounds) != 2:
        raise ValueError("Incomplete fresh-validation biological bicluster grid")
    with (validation / "selected_memberships.csv").open(encoding="utf-8", newline="") as stream:
        actual = Counter(
            (r["dataset"], r["arm"], int(r["seed"]), r["kind"], r["identifier"])
            for r in csv.DictReader(stream)
        )
    if actual != expected:
        raise ValueError("Exported gene or condition IDs differ from saved biclusters")
    return selected, backgrounds


def pathway_tests(selected, backgrounds, pathways):
    from scipy.stats import false_discovery_control, hypergeom

    within_background = {
        dataset: {
            pathway: members
            for pathway, genes in pathways.items()
            if len(members := genes & background) >= MIN_BACKGROUND_GENES
        }
        for dataset, background in backgrounds.items()
    }
    rows = []
    for (dataset, arm, seed), genes in sorted(selected.items()):
        background = backgrounds[dataset]
        if not genes or not genes <= background:
            raise ValueError(
                f"Empty gene set or selected gene outside its eligible background for {dataset}"
            )
        for pathway, members in sorted(within_background[dataset].items()):
            shared = sorted(genes & members)
            population, pathway_size, selected_size = len(background), len(members), len(genes)
            expected = selected_size * pathway_size / population
            rows.append(
                {
                    "dataset": dataset,
                    "arm": arm,
                    "seed": seed,
                    "pathway": pathway,
                    "background_genes": population,
                    "pathway_genes": pathway_size,
                    "selected_genes": selected_size,
                    "overlap": len(shared),
                    "expected_overlap": expected,
                    "fold_enrichment": len(shared) / expected,
                    "p_value": float(
                        hypergeom.sf(len(shared) - 1, population, pathway_size, selected_size)
                    ),
                    "overlap_orfs": ";".join(shared),
                }
            )
    if not rows:
        raise ValueError("No pathways have enough genes in the eligible backgrounds")
    adjusted = false_discovery_control([r["p_value"] for r in rows], method="by")
    for row, probability in zip(rows, adjusted, strict=True):
        row["adjusted_p"] = float(probability)
        row["significant"] = bool(probability <= ALPHA)
    return rows


def summarize(rows, names):
    groups = defaultdict(list)
    for r in rows:
        r["pathway_name"] = names[r["pathway"]]
        groups[r["dataset"], r["arm"], r["pathway"]].append(r)
    recurrence = []
    for (dataset, arm, pathway), runs in sorted(groups.items()):
        recurrence.append(
            {
                "dataset": dataset,
                "arm": arm,
                "pathway": pathway,
                "pathway_name": names[pathway],
                "seeds_tested": len(runs),
                "seeds_with_overlap": sum(r["overlap"] > 0 for r in runs),
                "seeds_with_nominal_p_below_0_05": sum(r["p_value"] < ALPHA for r in runs),
                "seeds_with_adjusted_p_at_most_0_05": sum(r["significant"] for r in runs),
                "minimum_p_value": min(r["p_value"] for r in runs),
                "minimum_adjusted_p": min(r["adjusted_p"] for r in runs),
            }
        )
    return recurrence


def plot_results(output, rows, names, dataset):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    hits = [r for r in rows if r["dataset"] == dataset and r["overlap"]]
    ranked = sorted(hits, key=lambda r: (r["p_value"], r["pathway"]))
    pathways = list(dict.fromkeys(r["pathway"] for r in ranked))[:6]
    seeds = sorted({r["seed"] for r in rows if r["dataset"] == dataset})
    offsets = {seed: (i - (len(seeds) - 1) / 2) * 0.08 for i, seed in enumerate(seeds)}
    figure, axis = plt.subplots(figsize=(10, 4.8), layout="constrained")
    styles = {
        "original_iba": ("Original IBA", "#146D76", -0.20),
        "scaled_bat_only": ("Scaled bat-only", "#B65329", 0.20),
    }
    for arm, (label, color, shift) in styles.items():
        matching = [r for r in hits if r["arm"] == arm and r["pathway"] in pathways]
        axis.scatter(
            [r["fold_enrichment"] for r in matching],
            [pathways.index(r["pathway"]) + shift + offsets[r["seed"]] for r in matching],
            s=[15 + 11 * r["overlap"] for r in matching],
            c=color,
            edgecolors=["black" if r["significant"] else "white" for r in matching],
            alpha=0.78,
            label=label,
        )
    axis.axvline(1, color="#7b8792", linewidth=1, linestyle="--")
    axis.set_yticks(range(len(pathways)), [names[p] for p in pathways])
    axis.invert_yaxis()
    axis.set(xlabel="Observed overlap / expected overlap", title=dataset)
    axis.grid(axis="x", alpha=0.2)
    axis.legend()
    for extension in ("png", "svg"):
        figure.savefig(output / f"{dataset}_pathways.{extension}", dpi=150)
    plt.close(figure)
    return output / f"{dataset}_pathways.png"


def html_report(output, rows, recurrence, coverage, names, summary):
    def table(headers, values):
        heading = "".join(f"<th>{escape(h)}</th>" for h in headers)
        body = "".join(
            "<tr>" + "".join(f"<td>{escape(str(v))}</td>" for v in row) + "</tr>" for row in values
        )
        return f"<table><tr>{heading}</tr>{body}</table>"

    datasets = sorted({r["dataset"] for r in rows})
    plots, candidates = [], []
    for dataset in datasets:
        best = sorted(
            (r for r in rows if r["dataset"] == dataset),
            key=lambda r: (r["adjusted_p"], r["p_value"], r["pathway"], r["arm"], r["seed"]),
        )
        shown = [r for r in best if r["significant"]]
        if not shown:
            distinct = {}
            for r in best:
                if r["overlap"]:
                    distinct.setdefault(r["pathway"], r)
            shown = list(distinct.values())[:5]
        for r in shown:
            candidates.append(
                (
                    dataset,
                    r["pathway"],
                    r["pathway_name"],
                    r["arm"],
                    r["seed"],
                    r["overlap"],
                    f"{r['expected_overlap']:.2f}",
                    f"{r['p_value']:.4g}",
                    f"{r['adjusted_p']:.4g}",
                    r["overlap_orfs"].replace(";", ", "),
                )
            )
        image = base64.b64encode(plot_results(output, rows, names, dataset).read_bytes()).decode()
        plots.append(
            f'<figure><img alt="Pathway overlap for {escape(dataset)}" src="data:image/png;base64,{image}"></figure>'
        )
    group_table = table(
        (
            "Matrix",
            "Eligible genes",
            "Recognized KEGG ORFs",
            "With a pathway link",
            "Pathways tested per run",
        ),
        [
            (
                d,
                256,
                coverage[d]["recognized"],
                coverage[d]["pathway_annotated"],
                summary["pathways_per_bicluster"][d],
            )
            for d in datasets
        ],
    )
    candidate_table = table(
        (
            "Matrix",
            "KEGG ID",
            "Pathway",
            "Method",
            "Seed",
            "Overlap",
            "Expected",
            "Raw p",
            "Adjusted p",
            "Overlapping genes",
        ),
        candidates,
    )
    recurring = [r for r in recurrence if r["seeds_with_nominal_p_below_0_05"] > 1]
    recurrence_table = (
        table(
            (
                "Matrix",
                "Method",
                "Pathway",
                "Seeds with raw p < 0.05",
                "Seeds with adjusted p ≤ 0.05",
            ),
            [
                (
                    r["dataset"],
                    r["arm"],
                    r["pathway_name"],
                    f"{r['seeds_with_nominal_p_below_0_05']}/{r['seeds_tested']}",
                    f"{r['seeds_with_adjusted_p_at_most_0_05']}/{r['seeds_tested']}",
                )
                for r in recurring
            ],
        )
        if recurring
        else "<p>No pathway had raw p &lt; 0.05 on multiple seeds within a matrix and method.</p>"
    )
    document = (
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        "<title>KEGG enrichment of validation biclusters</title><style>body{font:16px system-ui,sans-serif;max-width:1220px;margin:32px auto;padding:0 20px;color:#172033}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:8px;text-align:left;border-bottom:1px solid #ddd}figure{margin:24px 0}</style>"
        "<h1>KEGG enrichment of validation biclusters</h1>"
        f"<p>{summary['significant_tests']} of {summary['tests']} tests met the global adjusted p ≤ 0.05 criterion "
        f"across {summary['biclusters']} biclusters. The smallest adjusted p-value was {summary['minimum_adjusted_p']:.4g}.</p>"
        "<p>For each bicluster, the right-tail hypergeometric test uses the matrix’s 256 eligible ORFs as the background. "
        "All pathways with at least three background genes enter the Benjamini–Yekutieli adjustment, including tests with no selected overlap. "
        "Optimizer seeds repeat the search on each matrix and provide a stability check.</p>"
        "<p>The test measures overlap with recorded pathway membership. Terms such as activity, activation and inhibition require expression direction or other biological evidence. Unmatched genes remain in the eligible denominator and contribute no recorded pathway memberships.</p>"
        + group_table
        + "<h2>Pathway results</h2><p>The table shows all adjusted hits per study. For studies with no adjusted hits it shows the strongest nominal result for each of the top five pathways.</p>"
        + candidate_table
        + "<h2>Recurring nominal signals</h2><p>Counts describe repeated optimizer outputs within a matrix. They represent computational stability on the same expression data.</p>"
        + recurrence_table
        + "<p>Each point represents one run and pathway. Size shows overlap count. Vertical offsets distinguish seeds with identical fold enrichment. Black outlines mark adjusted p ≤ 0.05. The plots show up to six pathways per matrix ranked by the smallest nominal p-value, and display positive overlaps.</p>"
        + "".join(plots)
        + '<p><a href="pathway_tests.csv">All tests and overlapping ORFs</a> · <a href="mapping_coverage.csv">Mapping coverage</a> · <a href="pathway_recurrence.csv">Recurrence across seeds</a> · <a href="protocol.json">Frozen inputs and methods</a></p>'
        + '<p>Annotation source: <a href="https://www.kegg.jp/kegg/rest/">KEGG REST</a> · <a href="https://www.kegg.jp/kegg-bin/show_organism?org=sce">Budding yeast reference</a></p></html>'
    )
    (output / "report.html").write_text(document, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--validation", type=Path, default=VALIDATION)
    parser.add_argument("--snapshot", type=Path, default=SNAPSHOT)
    parser.add_argument("--retrieved-on", type=date.fromisoformat, default="2026-11-16")
    args = parser.parse_args()
    from scripts.tune_optimizer_variants import freeze_json, write_csv

    selected, backgrounds = load_biclusters(args.validation)
    recognized, names, pathways = load_snapshot(args.snapshot)
    annotated = set().union(*pathways.values())
    args.output.mkdir(parents=True, exist_ok=True)
    protocol = {
        "organism": "sce",
        "retrieved_on": args.retrieved_on.isoformat(),
        "pathway_release": (args.snapshot / "release.txt").read_text(encoding="utf-8"),
        "kegg_inputs": {
            file: {"url": url, "sha256": sha(args.snapshot / file)} for file, url in FILES.items()
        },
        "validation_inputs": {
            file: sha(args.validation / file)
            for file in (
                "study.json",
                "trials.json",
                "selected_memberships.csv",
                *(f"{d}_background_genes.txt" for d in sorted(backgrounds)),
            )
        },
        "minimum_background_genes": MIN_BACKGROUND_GENES,
        "adjustment": "Benjamini–Yekutieli across every pathway × bicluster test, including zero overlaps",
        "adjusted_p_threshold": ALPHA,
    }
    freeze_json(args.output / "protocol.json", protocol)
    rows = pathway_tests(selected, backgrounds, pathways)
    recurrence = summarize(rows, names)
    coverage = {
        d: {"recognized": len(b & recognized), "pathway_annotated": len(b & annotated)}
        for d, b in backgrounds.items()
    }
    mapping = [
        {
            "dataset": d,
            "arm": arm,
            "seed": seed,
            "background_genes": len(backgrounds[d]),
            "background_recognized": coverage[d]["recognized"],
            "background_with_pathway": coverage[d]["pathway_annotated"],
            "selected_genes": len(genes),
            "selected_recognized": len(genes & recognized),
            "selected_with_pathway": len(genes & annotated),
            "unrecognized_selected_orfs": ";".join(sorted(genes - recognized)),
            "unrecognized_background_orfs": ";".join(sorted(backgrounds[d] - recognized)),
        }
        for (d, arm, seed), genes in sorted(selected.items())
    ]
    top = min(
        rows,
        key=lambda r: (
            r["adjusted_p"],
            r["p_value"],
            r["dataset"],
            r["arm"],
            r["seed"],
            r["pathway"],
        ),
    )
    summary = {
        "biclusters": len(selected),
        "tests": len(rows),
        "significant_tests": sum(r["significant"] for r in rows),
        "pathways_per_bicluster": {
            d: len({r["pathway"] for r in rows if r["dataset"] == d}) for d in sorted(backgrounds)
        },
        "minimum_adjusted_p": top["adjusted_p"],
        "strongest_test": top,
        "background_mapping": coverage,
    }
    freeze_json(args.output / "analysis.json", summary)
    write_csv(args.output / "pathway_tests.csv", rows)
    write_csv(args.output / "mapping_coverage.csv", mapping)
    write_csv(args.output / "pathway_recurrence.csv", recurrence)
    html_report(args.output, rows, recurrence, coverage, names, summary)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
