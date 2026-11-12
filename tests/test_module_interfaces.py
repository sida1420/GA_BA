"""Public module interfaces keep experiments and saved results usable after the split."""

import importlib
import subprocess
import sys

import pytest

from iga_iba import experiments


def test_configuration_can_be_resolved_without_running_search(small_config):
    config = importlib.import_module("iga_iba.config")
    settings = config.resolved_settings(config.load_config(small_config), (40, 12))
    assert settings["population_size"] == 6
    assert settings["mutation_probability"] == 1 / 52
    assert experiments.load_config is config.load_config


def test_result_module_round_trips_existing_experiment(small_config, tmp_path):
    results = importlib.import_module("iga_iba.results")
    output = experiments.run_experiment(small_config, output_dir=tmp_path / "experiment")
    data, records, manifest = results.load_experiment(output)
    assert len(records) == 2
    assert results.dataset_fingerprint(data) == manifest["dataset_fingerprint"]
    assert experiments.read_result is results.read_result
    assert experiments.validate_result is results.validate_result


def test_cli_and_legacy_entrypoint_print_help(capsys):
    cli = importlib.import_module("iga_iba.cli")
    for entrypoint in (cli.main, experiments.main):
        with pytest.raises(SystemExit) as exit_info:
            entrypoint(["--help"])
        assert exit_info.value.code == 0
        output = capsys.readouterr().out
        assert "run" in output and "visualize" in output


def test_legacy_report_wrapper_renders_saved_results(small_config, tmp_path):
    from iga_iba.plots import render_report

    directory = experiments.run_experiment(small_config, output_dir=tmp_path / "experiment")
    report = render_report(directory)
    assert report == directory / "report.html"
    assert "data:image/png;base64," in report.read_text(encoding="utf-8")


def test_nonvisual_modules_do_not_load_the_plotting_stack():
    script = """
import sys
from iga_iba.config import load_config
from iga_iba.results import read_result
from iga_iba.cli import main
assert 'matplotlib.pyplot' not in sys.modules
assert 'iga_iba.report' not in sys.modules
"""
    process = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, check=False, timeout=30
    )
    assert process.returncode == 0, process.stderr
