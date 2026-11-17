"""Natural stopping counts complete steps without changing legacy searches."""

from copy import deepcopy

import numpy as np
import pytest

from iga_iba.algorithms import IBA, IGA, base
from iga_iba.config import load_config, resolved_settings


def test_stagnation_counts_steps_and_accumulates_small_improvements():
    tracker = base.StagnationTracker(2)
    assert not tracker.update(None)
    assert not tracker.update(1.0)
    assert not tracker.update(0.9999996)
    assert not tracker.update(0.9999988)
    assert not tracker.update(0.9999988)
    assert tracker.update(0.9999988)


@pytest.mark.parametrize("patience", [True, 0, -1, 1.5])
def test_stagnation_rejects_invalid_patience(patience):
    with pytest.raises(ValueError, match="patience"):
        base.StagnationTracker(patience)


@pytest.mark.parametrize("optimizer,fixture", [(IGA, "iga_config"), (IBA, "iba_config")])
def test_constant_best_stops_after_complete_steps(
    optimizer, fixture, request, expression_data, monkeypatch
):
    settings = {
        **request.getfixturevalue(fixture),
        "max_evaluations": 1000,
        "max_generations": 20,
        "stagnation_patience": 2,
    }
    initialize = base.SearchContext.initialize

    def initialize_optimum(context, masks=None):
        masks = [np.ones(6, dtype=bool) for _ in range(settings["population_size"])]
        return initialize(context, masks)

    monkeypatch.setattr(base.SearchContext, "initialize", initialize_optimum)
    result = optimizer(settings).optimize(expression_data, seed=7)
    work = settings["population_size"] - settings.get("elite_count", 0)
    assert result.metadata["stop_reason"] == "stagnation"
    assert len(result.history) == 3
    assert result.metadata["evaluations"] == settings["population_size"] + 2 * work


@pytest.mark.parametrize("fixture,algorithm", [("ga_iga_config", "iga"), ("ba_iba_config", "iba")])
def test_stagnation_flows_through_normal_experiments(fixture, algorithm, request, tmp_path):
    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_experiment

    path = request.getfixturevalue(fixture)
    text = path.read_text(encoding="utf-8").replace("[search]", "[search]\nstagnation_patience = 1")
    path.write_text(text, encoding="utf-8")
    config = load_config(path)
    settings = resolved_settings(config, (40, 12), algorithm=algorithm)
    assert settings["stagnation_patience"] == 1
    output = run_experiment(path, output_dir=tmp_path / "natural_stop")
    _, runs, _ = load_experiment(output)
    assert any(run.metadata["algorithm"] == algorithm for run in runs)


@pytest.mark.parametrize("value", [True, 0, -3, 1.5])
def test_optional_stagnation_settings_are_validated(iga_config, expression_data, value):
    settings = deepcopy(iga_config)
    settings["stagnation_patience"] = value
    with pytest.raises(ValueError, match="patience"):
        IGA(settings).optimize(expression_data, seed=7)


def test_partial_bat_sweep_keeps_evaluation_stop(iba_config, expression_data, monkeypatch):
    initialize = base.SearchContext.initialize

    def initialize_optimum(context, masks=None):
        return initialize(context, [np.ones(6, dtype=bool) for _ in range(6)])

    monkeypatch.setattr(base.SearchContext, "initialize", initialize_optimum)
    settings = {**iba_config, "max_evaluations": 13, "stagnation_patience": 2}
    result = IBA(settings).optimize(expression_data, seed=7)
    assert result.metadata["evaluations"] == 13
    assert result.metadata["stop_reason"] == "max_evaluations"
