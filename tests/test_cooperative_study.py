"""Study comparisons use completed outcomes and independent matrix units."""

from dataclasses import asdict

import numpy as np
import pytest


def test_study_generator_replays_and_has_separate_truth():
    from scripts.study_cooperative_hybrid import make_study_synthetic

    for pattern in ("linear", "nonlinear", "competing"):
        data, truth = make_study_synthetic(pattern, (40, 12), 0.05, 170003)
        replay, repeated = make_study_synthetic(pattern, (40, 12), 0.05, 170003)
        np.testing.assert_array_equal(data.values, replay.values)
        assert [asdict(t) for t in truth] == [asdict(t) for t in repeated]
        assert len(truth) == (2 if pattern == "competing" else 1)
        assert truth[0].rows != tuple(range(8))
        assert len(truth[0].rows) == 8 and len(truth[0].columns) == 6
        assert np.isfinite(data.values).all()


def test_study_weights_matrices_and_fixes_comparison_family():
    from scripts.study_cooperative_hybrid import summarize_quality

    rows = []
    for dataset, seeds, hybrid_cost in (("a", 100, 0.5), ("b", 2, 1.3), ("c", 2, 1.3)):
        for arm in ("hybrid", "iga_ref", "iba_ref", "exchange_disabled", "extra"):
            for seed in range(seeds):
                rows.append(
                    {
                        "dataset": dataset,
                        "arm": arm,
                        "seed": seed,
                        "cost": hybrid_cost if arm == "hybrid" else 1.0,
                        "recovery": 0.8 if arm != "iga_ref" else 0.9,
                    }
                )
    result = summarize_quality(rows, {"iga": "iga_ref", "iba": "iba_ref"})
    assert len(result["comparisons"]) == 3
    for comparison in result["comparisons"]:
        assert np.isclose(comparison["mean_gain"], (0.5 - 0.3 - 0.3) / 3)
        assert comparison["wins"] == 1
        assert comparison["lower_quantile"] == 0.05 / 3
    assert not result["success"]
    assert not result["recovery_pass"]


def test_resume_rejects_changed_inputs(tmp_path):
    from scripts.study_cooperative_hybrid import freeze_json

    path = tmp_path / "frozen.json"
    freeze_json(path, {"dataset": "a"})
    freeze_json(path, {"dataset": "a"})
    import pytest

    with pytest.raises(ValueError, match="frozen"):
        freeze_json(path, {"dataset": "b"})


def test_resume_retries_an_interrupted_trial(tmp_path):
    from pathlib import Path

    from iga_iba.config import load_config
    from iga_iba.data import make_synthetic
    from iga_iba.results import dataset_fingerprint
    from scripts.study_cooperative_hybrid import run_trial, save_matrix, source_fingerprint

    config = load_config(Path(__file__).parents[1] / "configs/ba_iba_comparison.toml")
    config["experiment"].update(algorithms=["iba"], seeds=[7])
    config["search"].update(max_generations=2, max_evaluations=200, population_size=6)
    data, _ = make_synthetic(seed=42)
    matrix = tmp_path / "matrix.csv"
    save_matrix(matrix, data)
    config["data"].update(source="csv", path=str(matrix))
    directory = tmp_path / "trial"
    config["experiment"]["output_dir"] = str(directory)
    directory.mkdir()
    (directory / "partial.txt").write_text("interrupted", encoding="utf-8")
    trial = {
        "dataset": "matrix",
        "arm": "iba",
        "seed": 7,
        "config": config,
        "fingerprint": dataset_fingerprint(data),
        "truth": [],
        "output": str(directory),
        "source": source_fingerprint(),
    }
    row = run_trial(trial)
    assert row["cost"] > 0
    assert (tmp_path / "trial.incomplete_1/partial.txt").read_text() == "interrupted"
    assert run_trial(trial) == row


def test_partial_study_cannot_be_selected():
    import pytest

    from scripts.study_cooperative_hybrid import validate_coverage

    trials = [
        {"dataset": d, "arm": a, "seed": s}
        for d in ("first", "second")
        for a in ("hybrid", "iba")
        for s in (1, 2)
    ]
    with pytest.raises(ValueError, match="Incomplete"):
        validate_coverage(trials, [row for row in trials if row["dataset"] == "first"])
    with pytest.raises(ValueError, match="Incomplete"):
        validate_coverage(trials, [*trials[:-1], trials[0]])
    validate_coverage(trials, trials)


def test_promising_pilot_is_separate_from_confirmation_success():
    from scripts.study_cooperative_hybrid import development_eligible

    pilot = {
        "recovery_pass": True,
        "safety_limited_runs": 0,
        "success": False,
        "comparisons": [{"mean_gain": gain, "losses": 0} for gain in (0.03, 0.04, 0.002)],
    }
    assert development_eligible(pilot)
    assert pilot["success"] is False
    pilot["comparisons"][2]["mean_gain"] = -0.001
    assert not development_eligible(pilot)


def test_confirmation_report_rejects_changed_analysis_source(tmp_path, monkeypatch):
    import json
    import sys

    import pytest

    from scripts.study_cooperative_hybrid import main

    (tmp_path / "study.json").write_text(
        json.dumps({"stage": "confirmation", "source": "old"}), encoding="utf-8"
    )
    monkeypatch.setattr(sys, "argv", ["study", "--report-only", "--output", str(tmp_path)])
    with pytest.raises(ValueError, match="frozen"):
        main()


@pytest.mark.parametrize("change", ["added", "removed", "modified"])
def test_development_selection_requires_the_exact_frozen_package(tmp_path, monkeypatch, change):
    from scripts import study_cooperative_hybrid as study

    package = tmp_path / "src/iga_iba"
    package.mkdir(parents=True)
    module = package / "algorithm.py"
    module.write_text("version = 1\n", encoding="utf-8")
    driver = tmp_path / "study.py"
    driver.write_text("# study driver\n", encoding="utf-8")
    monkeypatch.setattr(study, "ROOT", tmp_path)
    monkeypatch.setattr(study, "__file__", str(driver))
    # Selection is the boundary under test; omit the expensive saved-run figures.
    monkeypatch.setattr(study, "report", lambda *args: None)
    study.write_json(tmp_path / "study.json", {"source": study.source_fingerprint()})
    study.write_json(tmp_path / "source_files.json", study.source_files())
    if change == "added":
        (package / "new_algorithm.py").write_text("version = 1\n", encoding="utf-8")
    elif change == "removed":
        module.unlink()
    else:
        module.write_text("version = 2\n", encoding="utf-8")
    costs = {
        "component_iga": 1.2,
        "component_iba": 1.3,
        "hybrid_10_5": 1.0,
        "independent_10_5": 1.1,
    }
    rows = [
        {"dataset": dataset, "arm": arm, "seed": 7, "cost": cost, "recovery": 0.8}
        for dataset in ("a", "b")
        for arm, cost in costs.items()
    ]
    with pytest.raises(ValueError, match="package source changed"):
        study.finish(tmp_path, rows, {arm: {} for arm in costs}, {}, "development")
    assert not (tmp_path / "selection.json").exists()


def test_study_keeps_heatmaps_separate_when_seeds_repeat(tmp_path):
    import re

    from scripts import study_cooperative_hybrid as study

    config = study.load_config(study.ROOT / "configs/hybrid_cooperative.toml")
    config["search"].update(population_size=6, max_generations=2, max_evaluations=40)
    config["iga"]["tournament_size"] = 2
    config["hybrid"].update(
        iga_population_size=4, iba_sweeps_per_round=1, iga_generations_per_round=1
    )
    rows = []
    for matrix_seed in (42, 607):
        data, _ = study.make_synthetic(seed=matrix_seed)
        matrix = tmp_path / f"matrix_{matrix_seed}.csv"
        study.save_matrix(matrix, data)
        output = tmp_path / f"run_{matrix_seed}"
        config["experiment"].update(algorithms=["hybrid"], seeds=[7], output_dir=str(output))
        config["data"].update(source="csv", path=str(matrix))
        rows.append(
            study.run_trial(
                {
                    "dataset": f"matrix_{matrix_seed}",
                    "arm": "hybrid",
                    "seed": 7,
                    "config": config,
                    "fingerprint": study.dataset_fingerprint(data),
                    "truth": [],
                    "output": str(output),
                    "source": study.source_fingerprint(),
                }
            )
        )
    analysis = {
        "comparisons": [],
        "success": False,
        "recovery_pass": True,
        "safety_limited_runs": 0,
    }
    study.report(tmp_path, rows, analysis, {"iga": "iga", "iba": "iba"}, "development")
    assert len(list(tmp_path.rglob("*_heatmap.png"))) == 2
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert html.count("<img ") == 4
    heatmaps = re.findall(r'alt="[^"]*heatmap" src="data:image/png;base64,([^"]+)"', html)
    assert len(set(heatmaps)) == 2
