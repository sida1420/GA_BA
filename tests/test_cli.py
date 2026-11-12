import base64
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


def invoke(*arguments):
    return subprocess.run(
        [sys.executable, "-m", "iga_iba", *map(str, arguments)],
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
        env={**os.environ, "MPLBACKEND": "Agg"},
    )


def test_help_describes_configured_optimizers():
    result = invoke("--help")
    assert result.returncode == 0
    assert "configured optimizers" in result.stdout


@pytest.mark.parametrize(
    "fixture,algorithms", [("ga_iga_config", ("ga", "iga")), ("ba_iba_config", ("ba", "iba"))]
)
def test_comparison_cli_report_renders_real_runs_and_regenerates_from_disk(
    fixture, algorithms, tmp_path, request
):
    output = tmp_path / "comparison"
    run = invoke("run", "--config", request.getfixturevalue(fixture), "--output", output)
    assert run.returncode == 0, run.stderr
    assert "4/4 successful runs" in run.stdout
    report = output / "report.html"
    html = report.read_text(encoding="utf-8")
    ids = {f"{algorithm}_seed_{seed}" for algorithm in algorithms for seed in (0, 1)}
    figures = {"convergence", "quality", "resources"} | {f"{run_id}_heatmap" for run_id in ids}
    for name in figures:
        assert (output / "figures" / f"{name}.png").is_file()
        assert (output / "figures" / f"{name}.svg").is_file()
    assert html.count('src="data:image/png;base64,') == 7
    assert all(f"{run_id}: selected identifiers" in html for run_id in ids)
    assert 'src="http' not in html
    report.unlink()
    script = """
import sys
from iga_iba import algorithms
from iga_iba.cli import main
def forbidden(*args, **kwargs):
    raise AssertionError("visualize must not optimize")
for name in sys.argv[2:]:
    getattr(algorithms, name.upper()).optimize = forbidden
raise SystemExit(main(["visualize", "--results", sys.argv[1]]))
"""
    result = subprocess.run(
        [sys.executable, "-c", script, str(output), *algorithms],
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert report.read_text(encoding="utf-8").count('src="data:image/png;base64,') == 7


def test_actual_mixed_cli_report_has_all_figures_and_identifiers(completed_mixed_experiment):
    from html import escape

    from iga_iba.results import load_experiment

    output = completed_mixed_experiment
    data, results, manifest = load_experiment(output)
    assert len(results) == len(manifest["runs"]) == 4
    names = ["convergence", "quality", "resources"]
    names.extend(result.metadata["run_id"] + "_heatmap" for result in results)
    for name in names:
        for suffix in ("png", "svg"):
            assert (output / "figures" / f"{name}.{suffix}").is_file()
    html = (output / "report.html").read_text(encoding="utf-8")
    assert html.count('src="data:image/png;base64,') == 7
    assert html.count(": selected identifiers") == 4
    assert 'src="http' not in html
    for result in results:
        assert result.metadata["run_id"] in html
        bic = result.biclusters[0]
        for identifier in [
            *(data.gene_ids[i] for i in bic.rows),
            *(data.condition_ids[i] for i in bic.columns),
        ]:
            assert escape(identifier) in html


def test_mixed_visualize_uses_only_disk_artifacts(completed_mixed_experiment, tmp_path):
    output = tmp_path / "mixed_copy"
    shutil.copytree(completed_mixed_experiment, output)
    (output / "report.html").unlink()
    script = """
import sys
from iga_iba.algorithms.ga import GA
from iga_iba.algorithms.ba import BA
def forbidden(*args, **kwargs):
    raise AssertionError("visualize must not call either optimizer")
GA.optimize = BA.optimize = forbidden
from iga_iba.cli import main
raise SystemExit(main(["visualize", "--results", sys.argv[1]]))
"""
    result = subprocess.run(
        [sys.executable, "-c", script, str(output)],
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "4/4 successful runs" in result.stdout
    assert (output / "report.html").exists()


def test_ba_only_cli_report(mixed_config, tmp_path):
    import re

    text = mixed_config.read_text().replace('algorithms = ["ga", "ba"]', 'algorithms = ["ba"]')
    mixed_config.write_text(re.sub(r"\n\[ga\].*?(?=\n\[)", "", text, flags=re.DOTALL))
    output = tmp_path / "ba_only_report"
    result = invoke("run", "--config", mixed_config, "--output", output)
    assert result.returncode == 0, result.stderr
    assert "2/2 successful runs" in result.stdout
    html = (output / "report.html").read_text(encoding="utf-8")
    assert "ba_seed_0: selected identifiers" in html
    assert html.count('src="data:image/png;base64,') == 5


def test_mixed_cli_reports_partial_failure(mixed_config, tmp_path, monkeypatch, capsys):
    from iga_iba.algorithms.ba import BA
    from iga_iba.cli import main

    original = BA.optimize

    def optimize(self, data, *, seed):
        if seed == 0:
            raise ValueError("controlled BA failure")
        return original(self, data, seed=seed)

    monkeypatch.setattr(BA, "optimize", optimize)
    output = tmp_path / "partial"
    assert main(["run", "--config", str(mixed_config), "--output", str(output)]) == 0
    assert "3/4 successful runs" in capsys.readouterr().out
    html = (output / "report.html").read_text(encoding="utf-8")
    assert "BA, seed 0: controlled BA failure" in html
    assert html.count(": selected identifiers") == 3


def test_mixed_all_failed_cli(mixed_config, tmp_path):
    (tmp_path / "constant.csv").write_text("gene_id,x,y\na,1,1\nb,2,2\n")
    text = mixed_config.read_text().replace('source = "synthetic"', 'source = "csv"')
    mixed_config.write_text(text.replace('path = ""', 'path = "constant.csv"'))
    output = tmp_path / "mixed_failed"
    result = invoke("run", "--config", mixed_config, "--output", output)
    assert result.returncode == 1, result.stderr
    assert "0/4 successful runs" in result.stdout
    html = (output / "report.html").read_text(encoding="utf-8")
    assert "GA, seed 0: no valid bicluster" in html
    assert "BA, seed 0: no valid bicluster" in html


def test_mixed_visualize_rejects_different_ba_objective(completed_mixed_experiment, tmp_path):
    output = tmp_path / "incompatible"
    shutil.copytree(completed_mixed_experiment, output)
    path = output / "runs/ba_seed_0/result.json"
    content = json.loads(path.read_text())
    content["metadata"]["objective"]["m2"] = 99
    path.write_text(json.dumps(content))
    result = invoke("visualize", "--results", output)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


@pytest.fixture(scope="module")
def completed_experiment(tmp_path_factory):
    root = tmp_path_factory.mktemp("complete")
    text = (Path(__file__).parents[1] / "config.toml").read_text()
    text = text.replace("population_size = 50", "population_size = 6")
    text = text.replace("max_generations = 200", "max_generations = 2")
    text = text.replace("max_evaluations = 10000", "max_evaluations = 20")
    text = text.replace("seeds = [0, 1, 2, 3, 4]", "seeds = [0, 1]")
    config = root / "config.toml"
    config.write_text(text)
    output = root / "experiment"
    result = invoke("run", "--config", config, "--output", output)
    assert result.returncode == 0, result.stderr
    return output


def test_cli_run_creates_shared_report_and_all_figures(completed_experiment):
    output = completed_experiment
    for name in ("convergence", "quality", "resources", "ga_seed_0_heatmap", "ga_seed_1_heatmap"):
        assert (output / "figures" / f"{name}.png").is_file()
        assert (output / "figures" / f"{name}.svg").is_file()
    assert (output / "report.html").is_file()


def test_report_is_self_contained(completed_experiment):
    import re

    html = (completed_experiment / "report.html").read_text(encoding="utf-8")
    images = re.findall(r'src="data:image/png;base64,([^"]+)"', html)
    assert len(images) == 5
    assert all(base64.b64decode(value).startswith(b"\x89PNG\r\n\x1a\n") for value in images)
    assert 'src="http' not in html and 'src="figures/' not in html
    assert "No reference partition" in html


def test_visualize_works_in_fresh_process_without_optimizer(completed_experiment, tmp_path):
    output = tmp_path / "copy"
    shutil.copytree(completed_experiment, output)
    (output / "report.html").unlink()
    script = """
import sys
from iga_iba.algorithms.ga import GA
def forbidden(*args, **kwargs):
    raise AssertionError("visualize must not call the optimizer")
GA.optimize = forbidden
from iga_iba.experiments import main
raise SystemExit(main(["visualize", "--results", sys.argv[1]]))
"""
    result = subprocess.run(
        [sys.executable, "-c", script, str(output)],
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert (output / "report.html").exists()


@pytest.mark.parametrize("corruption", ["data", "missing", "objective"])
def test_visualize_rejects_bad_artifacts(completed_experiment, tmp_path, corruption):
    output = tmp_path / "bad"
    shutil.copytree(completed_experiment, output)
    path = output / "runs/ga_seed_0/result.json"
    if corruption == "data":
        (output / "dataset.npz").write_bytes(b"not a dataset")
    elif corruption == "missing":
        path.unlink()
    else:
        payload = json.loads(path.read_text())
        payload["metadata"]["objective"]["m2"] = 99
        path.write_text(json.dumps(payload))
    result = invoke("visualize", "--results", output)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_report_escapes_special_text(completed_experiment, tmp_path):
    from iga_iba.report import render_report

    output = tmp_path / "special"
    shutil.copytree(completed_experiment, output)
    manifest = json.loads((output / "manifest.json").read_text())
    manifest["dataset_id"] = "test <sample> & data"
    (output / "manifest.json").write_text(json.dumps(manifest))
    for entry in manifest["runs"]:
        path = output / entry["path"]
        content = json.loads(path.read_text())
        content["metadata"]["dataset_id"] = manifest["dataset_id"]
        path.write_text(json.dumps(content))
    html = render_report(output).read_text(encoding="utf-8")
    assert "test &lt;sample&gt; &amp; data" in html
    assert "test <sample> & data" not in html


def test_all_failed_experiment_has_report_and_nonzero_exit(small_config, tmp_path):
    csv_path = tmp_path / "constant.csv"
    csv_path.write_text("gene_id,x,y\na,1,1\nb,2,2\n")
    text = small_config.read_text().replace('source = "synthetic"', 'source = "csv"')
    small_config.write_text(text.replace('path = ""', 'path = "constant.csv"'))
    output = tmp_path / "failed"
    result = invoke("run", "--config", small_config, "--output", output)
    assert result.returncode == 1, result.stderr
    html = (output / "report.html").read_text(encoding="utf-8")
    assert "no valid bicluster" in html
    assert "No successful runs" in html


def test_existing_experiment_is_not_overwritten(completed_experiment):
    result = invoke(
        "run",
        "--config",
        Path(__file__).parents[1] / "config.toml",
        "--output",
        completed_experiment,
    )
    assert result.returncode == 2
    assert (completed_experiment / "report.html").exists()


def test_standalone_report_embeds_full_selected_identifiers(completed_experiment, tmp_path):
    from html import escape

    import numpy as np

    from iga_iba.report import render_report
    from iga_iba.results import dataset_fingerprint
    from iga_iba.types import ExpressionData

    output = tmp_path / "long_ids"
    shutil.copytree(completed_experiment, output)
    with np.load(output / "dataset.npz", allow_pickle=False) as arrays:
        values = arrays["values"]
    genes = tuple(f"shared_prefix_{'x' * 60}_{i}<gene>" for i in range(values.shape[0]))
    conditions = tuple(f"shared_prefix_{'y' * 60}_{i}<condition>" for i in range(values.shape[1]))
    data = ExpressionData(values, genes, conditions)
    fingerprint = dataset_fingerprint(data)
    np.savez_compressed(
        output / "dataset.npz", values=values, gene_ids=genes, condition_ids=conditions
    )
    manifest_path = output / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["dataset_fingerprint"] = fingerprint
    manifest_path.write_text(json.dumps(manifest))
    selected = []
    for entry in manifest["runs"]:
        path = output / entry["path"]
        record = json.loads(path.read_text())
        record["metadata"]["dataset_fingerprint"] = fingerprint
        path.write_text(json.dumps(record))
        bic = record["biclusters"][0]
        selected.extend(genes[i] for i in bic["rows"])
        selected.extend(conditions[i] for i in bic["columns"])
    html = render_report(output).read_text(encoding="utf-8")
    assert selected
    assert all(escape(identifier) in html for identifier in selected)


def test_large_finite_costs_can_be_visualized(small_config, tmp_path):
    matrix = tmp_path / "large.csv"
    matrix.write_text("gene_id,a,b,c,d\nx,1,2,3,4\ny,2,4,6,8\n")
    text = small_config.read_text().replace('source = "synthetic"', 'source = "csv"')
    text = text.replace('path = ""', 'path = "large.csv"')
    text = text.replace("m1 = 1.0", "m1 = 1e308").replace("m2 = 10.0", "m2 = 1e308")
    text = text.replace("max_evaluations = 20", "max_evaluations = 6")
    small_config.write_text(text)
    output = tmp_path / "large_result"
    result = invoke("run", "--config", small_config, "--output", output)
    assert result.returncode == 0, result.stderr
    assert "Warning" not in result.stderr
    assert (output / "figures/quality.svg").exists()
    assert (output / "report.html").exists()
