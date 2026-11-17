"""Build a portable offline HTML report from validated experiment artifacts."""

import base64
import json
from html import escape
from pathlib import Path

from .plots import plot_comparison, plot_convergence, plot_heatmap
from .results import load_experiment, read_json


def render_report(experiment_dir: Path) -> Path:
    """Regenerate all figures and an offline report using saved artifacts only."""
    directory = Path(experiment_dir).resolve()
    data, results, manifest = load_experiment(directory)
    results.sort(key=lambda r: (r.metadata["algorithm"], r.metadata["seed"]))
    config = read_json(directory / "effective_config.json")
    options = manifest["visualization"]
    paths = []
    for result in results:
        paths.extend(plot_heatmap(data, result, directory / "figures", **options))
    paths.extend(plot_convergence(results, directory / "figures", **options))
    paths.extend(plot_comparison(results, directory / "figures", **options))
    panels = []
    # Place aggregate charts before individual heatmaps, consistently across regenerations.
    images = sorted(
        (p for p in paths if p.suffix == ".png"), key=lambda p: ("heatmap" in p.stem, p.name)
    )
    for image in images:
        encoded = base64.b64encode(image.read_bytes()).decode("ascii")
        caption = escape(image.stem.replace("_", " "))
        panels.append(
            f'<figure><img alt="{caption}" src="data:image/png;base64,{encoded}">'
            f"<figcaption>{caption}</figcaption></figure>"
        )
    rows, metric_rows, failure_rows, identifier_sections, cooperation_rows = [], [], [], [], []
    for result in results:
        meta, bic = result.metadata, result.biclusters[0]
        values = (
            meta["algorithm"].upper(),
            str(meta["seed"]),
            f"{meta['best_score']['cost']:.6f}",
            str(len(bic.rows)),
            str(len(bic.columns)),
            f"{meta['elapsed_seconds']:.3f}",
            str(meta["evaluations"]),
        )
        rows.append("<tr>" + "".join(f"<td>{escape(value)}</td>" for value in values) + "</tr>")
        identity_tables = []
        for label, indices, ids in (
            ("Genes", bic.rows, data.gene_ids),
            ("Conditions", bic.columns, data.condition_ids),
        ):
            id_rows = "".join(
                f"<tr><td>{index}</td><td><code>{escape(ids[index])}</code></td></tr>"
                for index in indices
            )
            identity_tables.append(
                f"<h3>{label}</h3><div class='scroll'><table><thead><tr>"
                f"<th>Zero-based index</th><th>Complete identifier</th>"
                f"</tr></thead><tbody>{id_rows}</tbody></table></div>"
            )
        identifier_sections.append(
            f"<details><summary>{escape(meta['run_id'])}: selected identifiers"
            f"</summary>{''.join(identity_tables)}</details>"
        )
        for name, metric in sorted(meta["metrics"].items()):
            value = metric["value"]
            display = f"{value:.6f}" if value is not None else "Unavailable"
            values = (meta["run_id"], name, display, metric.get("reason") or metric["status"])
            metric_rows.append(
                "<tr>" + "".join(f"<td>{escape(str(v))}</td>" for v in values) + "</tr>"
            )
        if meta.get("variant") == "cooperative_iga_iba_v1":
            events = meta["exchanges"]
            counts = (
                meta["run_id"],
                meta["stop_reason"],
                str(meta["completed_rounds"]),
                str(sum(e["direction"] == "iga_to_iba" and e["archive_accepted"] for e in events)),
                str(
                    sum(e["direction"] == "iba_to_iga" and e["population_accepted"] for e in events)
                ),
            )
            cooperation_rows.append(
                "<tr>" + "".join(f"<td>{escape(v)}</td>" for v in counts) + "</tr>"
            )
    for entry in manifest["runs"]:
        if entry["status"] == "failed":
            error = read_json(directory / entry["path"])
            failure_rows.append(
                f"<li>{escape(entry['algorithm'].upper())}, seed {entry['seed']}: "
                f"{escape(error['reason'])}</li>"
            )
    best = min((r.metadata["best_score"]["cost"] for r in results), default=None)
    best_text = (
        (f"{best:.6g}" if best >= 1e6 else f"{best:.6f}") if best is not None else "Unavailable"
    )
    empty = (
        "<p class='notice'>No successful runs. See the failure records below.</p>"
        if not results
        else ""
    )
    failures = "<h2>Failed runs</h2><ul>" + "".join(failure_rows) + "</ul>" if failure_rows else ""
    config_text = escape(json.dumps(config, indent=2, ensure_ascii=False))
    objective_text = escape(json.dumps(manifest["objective"], sort_keys=True))
    cooperation = (
        "<h2>Cooperation</h2><p>Both populations keep their search state. "
        "Accepted genetic guides improve the bat archive. Bat migrants enter the genetic population.</p>"
        "<div class='scroll'><table><thead><tr><th>Run</th><th>Stop reason</th>"
        "<th>Completed rounds</th><th>Genetic guides accepted</th><th>Bat migrants accepted</th>"
        "</tr></thead><tbody>" + "".join(cooperation_rows) + "</tbody></table></div>"
        if cooperation_rows
        else ""
    )
    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Biclustering experiment results</title><style>
*{{box-sizing:border-box}}body{{margin:0;background:#f1f5f9;color:#172033;font:16px/1.6 'Segoe UI',sans-serif}}
main{{max-width:1180px;margin:auto;padding:38px 24px}}header{{border-bottom:3px solid #2563eb;margin-bottom:24px}}
h1{{font-size:32px;line-height:1.2;margin:8px 0}}h2{{font-size:22px;margin-top:30px}}
.subtitle,.caption{{color:#53627a}}.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:14px}}
.card,figure,details{{background:white;border:1px solid #dce4ee;border-radius:10px;padding:18px}}
.card strong{{display:block;font-size:25px}}figure{{margin:20px 0}}img{{display:block;width:100%;height:auto}}
figcaption{{color:#53627a;text-transform:capitalize}}.scroll{{overflow:auto}}table{{width:100%;border-collapse:collapse;background:white;font-size:14px}}
th,td{{text-align:left;padding:10px 12px;border-bottom:1px solid #dce4ee}}th{{background:#e8eef7}}
code,pre{{overflow-wrap:anywhere;white-space:pre-wrap;font-size:12px}}summary{{cursor:pointer;font-weight:600}}
.notice{{background:#fff3d5;border-left:4px solid #c18400;padding:14px}}footer{{margin:30px 0;color:#53627a;font-size:13px}}
</style></head><body><main>
<header><p class="subtitle">GENE EXPRESSION / SHARED RESULTS</p><h1>Biclustering experiment</h1>
<p>{escape(manifest["dataset_id"])}</p></header>
<div class="cards"><div class="card">Successful runs<strong>{len(results)} / {len(manifest["runs"])}</strong></div>
<div class="card">Input matrix<strong>{data.values.shape[0]} x {data.values.shape[1]}</strong></div>
<div class="card">Best cost (lower is better)<strong>{best_text}</strong></div></div>
{empty}<h2>Run summary</h2><div class="scroll"><table><thead><tr>
<th>Algorithm</th><th>Seed</th><th>Cost</th><th>Genes</th><th>Conditions</th><th>Seconds</th><th>Evaluations</th>
</tr></thead><tbody>{"".join(rows)}</tbody></table></div>
{failures}{cooperation}<h2>Shared visualizations</h2><p class="caption">Convergence uses objective evaluations. Bands show the interquartile range across seeds within their common observed interval. Runtime excludes loading and plotting.</p>
{"".join(panels)}<h2>Selected identifiers</h2><p class="caption">Complete gene and condition IDs are embedded below. Bracketed heatmap numbers refer to zero-based dataset indices.</p>
{"".join(identifier_sections)}<h2>Metric eligibility</h2><div class="scroll"><table><thead><tr>
<th>Run</th><th>Metric</th><th>Value</th><th>Status / explanation</th></tr></thead><tbody>{"".join(metric_rows)}</tbody></table></div>
<h2>Provenance</h2><p>Dataset SHA-256: <code>{escape(manifest["dataset_fingerprint"])}</code></p>
<p>Objective: <code>{objective_text}</code></p>
<details><summary>Effective configuration</summary><pre>{config_text}</pre></details>
<footer>Generated from saved experiment artifacts. All images are embedded for offline sharing. PNG and SVG exports remain available separately in the figures directory. The objective uses the project's declared ddof=0 dispersion interpretation.</footer>
</main></body></html>"""
    target = directory / "report.html"
    target.write_text(html, encoding="utf-8")
    return target
