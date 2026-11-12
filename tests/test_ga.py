import itertools
from dataclasses import asdict

import numpy as np
import pytest

from iga_iba.algorithms import ga
from iga_iba.objectives import score_bicluster
from iga_iba.types import ExpressionData


def test_tournament_prefers_lower_cost_and_deterministic_ties():
    rng = np.random.default_rng(0)
    assert ga.tournament_select([5.0, None, 2.0], rng, size=3) == 2
    assert ga.tournament_select([2.0, 2.0, 2.0], rng, size=3) == 0
    assert ga.tournament_select([None, None], rng, size=2) == 0


def test_crossover_and_mutation_do_not_alias_parents():
    rng = np.random.default_rng(0)
    a, b = np.zeros(8, dtype=bool), np.ones(8, dtype=bool)
    left, right = ga.one_point_crossover(a, b, rng, probability=1)
    assert 0 < left.sum() < 8
    np.testing.assert_array_equal(left ^ right, np.ones(8, dtype=bool))
    assert not np.shares_memory(left, a) and not np.shares_memory(right, b)
    skipped, _ = ga.one_point_crossover(a, b, rng, probability=0)
    skipped[0] = True
    assert not a.any()
    np.testing.assert_array_equal(ga.bit_flip_mutation(a, rng, probability=1), b)
    kept = ga.bit_flip_mutation(a, rng, probability=0)
    kept[0] = True
    assert not a.any()


def test_same_seed_is_reproducible_and_input_unchanged(expression_data, ga_config):
    before = expression_data.values.copy()
    first = ga.GA(ga_config).optimize(expression_data, seed=0)
    second = ga.GA(ga_config).optimize(expression_data, seed=0)
    assert first.biclusters == second.biclusters
    assert [(x.evaluations, x.scores) for x in first.history] == [
        (x.evaluations, x.scores) for x in second.history
    ]
    np.testing.assert_array_equal(expression_data.values, before)
    assert len(first.biclusters) == 1
    bic = first.biclusters[0]
    assert len(bic.rows) >= 2 and len(bic.columns) >= 2
    score = score_bicluster(expression_data, bic, m1=1, m2=10)
    assert first.metadata["best_score"] == asdict(score)


@pytest.mark.parametrize("extra_budget", [0, 1, 4, 6, 19])
def test_budget_boundary_and_odd_offspring(expression_data, ga_config, extra_budget):
    settings = {**ga_config, "max_evaluations": 6 + extra_budget}
    result = ga.GA(settings).optimize(expression_data, seed=1)
    assert result.history[-1].evaluations == 6 + extra_budget
    assert result.metadata["evaluations"] == 6 + extra_budget
    counts = [p.evaluations for p in result.history]
    assert all(b > a for a, b in itertools.pairwise(counts))
    best = [p.scores["best_cost"] for p in result.history]
    assert all(b <= a for a, b in itertools.pairwise(best))
    assert all(np.isfinite(v) for point in result.history for v in point.scores.values())


def test_all_invalid_population_has_clear_failure(ga_config):
    data = ExpressionData(np.ones((2, 4)), ("a", "b"), ("w", "x", "y", "z"))
    with pytest.raises(ValueError, match="no valid bicluster"):
        ga.GA(ga_config).optimize(data, seed=0)


@pytest.mark.parametrize(
    "key,value",
    [
        ("population_size", 1),
        ("max_evaluations", 1),
        ("max_generations", True),
        ("tournament_size", 8),
        ("elite_count", 2),
        ("crossover_probability", -0.1),
        ("mutation_probability", np.nan),
        ("min_rows", 3),
        ("m1", 0),
        ("typo", 1),
    ],
)
def test_direct_call_rejects_invalid_settings(expression_data, ga_config, key, value):
    with pytest.raises(ValueError):
        ga.GA({**ga_config, key: value}).optimize(expression_data, seed=0)


def test_champion_is_not_lost_when_all_children_flip(expression_data, ga_config):
    result = ga.GA({**ga_config, "mutation_probability": 1.0}).optimize(expression_data, seed=4)
    actual = score_bicluster(expression_data, result.biclusters[0], m1=1, m2=10)
    assert actual.cost == result.history[-1].scores["best_cost"]
    assert actual.cost <= result.history[0].scores["best_cost"]


def test_large_finite_costs_keep_population_statistics_finite(expression_data, ga_config):
    import json

    settings = {**ga_config, "m1": 1e308, "m2": 1e308, "max_evaluations": 6}
    with np.errstate(over="raise", invalid="raise"):
        result = ga.GA(settings).optimize(expression_data, seed=0)
    assert np.isfinite(result.metadata["best_score"]["cost"])
    assert np.isfinite(result.history[0].scores["mean_cost"])
    json.dumps(asdict(result), allow_nan=False)
