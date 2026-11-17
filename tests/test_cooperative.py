"""Cooperation must transfer information while preserving independent state."""

from copy import deepcopy

import numpy as np
import pytest

from iga_iba.algorithms.base import Population, SearchContext
from iga_iba.encoding import decode
from iga_iba.objectives import score_bicluster


@pytest.fixture
def cooperative_config(iga_config, iba_config):
    iba = {**iba_config, "max_generations": 10, "max_evaluations": 1000, "inertia_horizon": 10}
    iga = {**iga_config, "population_size": 4, "max_generations": 5, "max_evaluations": 1000}
    return {
        **{
            k: iba[k]
            for k in (
                "population_size",
                "max_evaluations",
                "min_rows",
                "min_columns",
                "m1",
                "m2",
                "variance_epsilon",
            )
        },
        "max_generations": 5,
        "schedule": "cooperative",
        "iga_population_size": 4,
        "iba_sweeps_per_round": 2,
        "iga_generations_per_round": 1,
        "patience_rounds": 2,
        "exchange_enabled": True,
        "iba": iba,
        "iga": iga,
    }


def test_transfer_copies_masks_and_reuses_scores(expression_data, iga_config):
    from iga_iba.algorithms.cooperative import offer_to_genetic

    context = SearchContext(expression_data, iga_config, np.random.default_rng(7))
    mask = np.ones(6, dtype=bool)
    score = score_bicluster(expression_data, decode(mask, n_genes=2, n_conditions=4), m1=1, m2=10)
    population = Population([np.array([1, 1, 1, 1, 0, 0], dtype=bool)], [])
    population.scores = [
        score_bicluster(
            expression_data, decode(population.masks[0], n_genes=2, n_conditions=4), m1=1, m2=10
        )
    ]
    assert offer_to_genetic(population, context, mask, score) == (True, True)
    assert context.evaluations == 0
    assert not np.shares_memory(mask, context.best_mask)
    assert not np.shares_memory(mask, population.masks[0])
    assert not np.shares_memory(context.best_mask, population.masks[0])
    assert context.offer_best(mask, score) is False
    assert offer_to_genetic(population, context, mask, score) == (False, False)
    mask[:] = False
    assert context.best_mask.all() and population.masks[0].all()


@pytest.mark.parametrize("invalid_members", [False, True])
def test_genetic_transfer_replaces_first_tied_worst_member(
    expression_data, iga_config, invalid_members
):
    from iga_iba.algorithms.cooperative import offer_to_genetic
    from iga_iba.types import ExpressionData

    data = expression_data
    if invalid_members:
        data = ExpressionData(
            np.array([[1.0, 1.0, 2.0, 2.0], [2.0, 2.0, 4.0, 4.0]]),
            data.gene_ids,
            data.condition_ids,
        )
    masks = [
        np.array([1, 1, 1, 1, 0, 0], dtype=bool),
        np.array([1, 1, 0, 0, 1, 1], dtype=bool),
    ]
    scores = [
        score_bicluster(data, decode(mask, n_genes=2, n_conditions=4), m1=1, m2=10)
        for mask in masks
    ]
    assert scores[0].cost == scores[1].cost
    assert all(score.valid != invalid_members for score in scores)
    population = Population(list(masks), list(scores))
    candidate = np.ones(6, dtype=bool)
    score = score_bicluster(data, decode(candidate, n_genes=2, n_conditions=4), m1=1, m2=10)
    context = SearchContext(data, iga_config, np.random.default_rng(7))
    assert offer_to_genetic(population, context, candidate, score) == (True, True)
    np.testing.assert_array_equal(population.masks[0], candidate)
    assert population.masks[1] is masks[1] and population.scores[1] is scores[1]
    assert context.evaluations == 0


def test_cooperative_retains_bats_and_uses_genetic_guide(
    expression_data, cooperative_config, monkeypatch
):
    from iga_iba.algorithms import cooperative
    from iga_iba.algorithms.iga import GeneticStepResult

    observed = []
    original_initialize = SearchContext.initialize

    def initialize(context, masks=None):
        bad = np.array([1, 1, 1, 1, 0, 0], dtype=bool)
        return original_initialize(
            context, [bad.copy() for _ in range(context.cfg["population_size"])]
        )

    def bat_step(population, state, context, **kwargs):
        observed.append(
            (
                context.best_mask.copy(),
                state.velocities.copy(),
                state.loudness.copy(),
                id(population),
            )
        )
        for mask in population.masks:
            context.evaluate(mask)
        state.velocities[:] = 3
        state.loudness[:] = 0.42

    def genetic_step(population, context, **kwargs):
        for _ in range(len(population.masks) - kwargs["cfg"]["elite_count"]):
            context.evaluate(np.ones(6, dtype=bool))
        return GeneticStepResult(population, tuple(range(len(population.masks))))

    monkeypatch.setattr(SearchContext, "initialize", initialize)
    monkeypatch.setattr(cooperative, "bat_step", bat_step)
    monkeypatch.setattr(cooperative, "genetic_step", genetic_step)
    config = {**cooperative_config, "max_generations": 2}
    result = cooperative.CooperativeIGAIBA(config).optimize(expression_data, seed=7)
    assert observed[0][0].sum() == 4
    assert observed[2][0].all()
    assert np.all(observed[2][1] == 3)
    assert np.all(observed[2][2] == 0.42)
    assert len({row[3] for row in observed}) == 1
    assert result.metadata["best_score"]["condition_count"] == 4
    assert sum(result.metadata["component_evaluations"].values()) == result.metadata["evaluations"]
    assert any(
        r["direction"] == "iga_to_iba" and r["archive_accepted"]
        for r in result.metadata["exchanges"]
    )

    observed.clear()
    config["exchange_enabled"] = False
    result = cooperative.CooperativeIGAIBA(config).optimize(expression_data, seed=7)
    assert all(row[0].sum() == 4 for row in observed)
    assert result.metadata["best_score"]["condition_count"] == 4
    assert result.metadata["exchanges"] == []


@pytest.mark.parametrize("cap", [10, 11, 23, 25, 1000])
def test_cooperative_limits_rounds_and_preserves_best(expression_data, cooperative_config, cap):
    from iga_iba.algorithms.cooperative import CooperativeIGAIBA

    config = deepcopy(cooperative_config)
    config["max_evaluations"] = cap
    for phase in ("iba", "iga"):
        config[phase]["max_evaluations"] = cap
    result = CooperativeIGAIBA(config).optimize(expression_data, seed=7)
    assert result.metadata["evaluations"] <= cap
    assert result.history[-1].evaluations == result.metadata["evaluations"]
    assert result.history[-1].scores["best_cost"] == result.metadata["best_score"]["cost"]
    assert sum(result.metadata["phase_evaluations"].values()) == result.metadata["evaluations"]
    assert all(a.evaluations < b.evaluations for a, b in zip(result.history, result.history[1:]))
    if cap < 25:
        assert result.metadata["stop_reason"] == "max_evaluations"
    bat_calls = result.metadata["phase_evaluations"]["iba"]
    gen_calls = result.metadata["phase_evaluations"]["iga"]
    assert result.metadata["iba_sweeps"] == bat_calls // 6
    assert result.metadata["iga_generations"] == gen_calls // 3
    assert result.metadata["completed_rounds"] == min(bat_calls // 12, gen_calls // 3)


def test_cooperative_invalid_data_terminates(cooperative_config):
    from iga_iba.algorithms.cooperative import CooperativeIGAIBA
    from iga_iba.types import ExpressionData

    data = ExpressionData(np.ones((2, 4)), ("a", "b"), ("a", "b", "c", "d"))
    with pytest.raises(ValueError, match="no valid"):
        CooperativeIGAIBA(cooperative_config).optimize(data, seed=7)


def test_exchange_can_wait_for_independent_stagnation(
    expression_data, cooperative_config, monkeypatch
):
    from iga_iba.algorithms.cooperative import CooperativeIGAIBA

    initialize = SearchContext.initialize

    def optimum(context, masks=None):
        return initialize(
            context, [np.ones(6, dtype=bool) for _ in range(context.cfg["population_size"])]
        )

    monkeypatch.setattr(SearchContext, "initialize", optimum)
    config = {**cooperative_config, "warmup_patience": 2}
    result = CooperativeIGAIBA(config).optimize(expression_data, seed=7)
    assert result.metadata["exchanges"]
    assert min(event["round"] for event in result.metadata["exchanges"]) == 3
    assert result.metadata["completed_rounds"] >= 4


def test_cooperative_normal_run_roundtrip_and_report(tmp_path):
    from pathlib import Path

    from iga_iba.experiments import run_experiment
    from iga_iba.plots import render_report
    from iga_iba.results import load_experiment, validate_result

    text = (Path(__file__).parents[1] / "configs/hybrid_cooperative.toml").read_text(
        encoding="utf-8"
    )
    for before, after in (
        ("population_size = 50", "population_size = 6"),
        ("iga_population_size = 32", "iga_population_size = 4"),
        ("tournament_size = 7", "tournament_size = 3"),
        ("max_generations = 500", "max_generations = 2"),
        ("seeds = [0, 11, 29]", "seeds = [7]"),
    ):
        text = text.replace(before, after)
    config = tmp_path / "cooperative.toml"
    config.write_text(text, encoding="utf-8")
    output = run_experiment(config, output_dir=tmp_path / "result")
    _, runs, _ = load_experiment(output)
    assert len(runs) == 1
    result = runs[0]
    assert result.metadata["variant"] == "cooperative_iga_iba_v1"
    assert result.metadata["population_capacity"] == 10
    validate_result(result)
    legacy = deepcopy(result)
    legacy.metadata["bat_blocks"] = [
        {key: block[key] for key in ("round", "start_guide", "best_before", "best_after")}
        for block in legacy.metadata["bat_blocks"]
    ]
    validate_result(legacy)
    report = render_report(output)
    assert "data:image/png;base64," in report.read_text(encoding="utf-8")
    assert "Genetic guides accepted" in report.read_text(encoding="utf-8")
    damaged = deepcopy(result)
    damaged.metadata["component_evaluations"]["iga"] += 1
    with pytest.raises(ValueError, match="Cooperative"):
        validate_result(damaged)
    for key, value in (
        ("iba_sweeps", -1),
        ("iga_generations", -1),
        ("completed_rounds", 0),
        ("completed_rounds", 99),
        ("bat_blocks", "invalid"),
    ):
        damaged = deepcopy(result)
        damaged.metadata[key] = value
        with pytest.raises(ValueError, match="Cooperative"):
            validate_result(damaged)
