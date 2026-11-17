import itertools
from types import SimpleNamespace

import numpy as np
import pytest

from iga_iba.algorithms import ba
from iga_iba.types import ObjectiveScore


def score(cost):
    return ObjectiveScore(
        cost,
        1.0 if cost is not None else None,
        0.0 if cost is not None else None,
        0.5 if cost is not None else None,
        2.5 if cost is not None else None,
        2,
        4,
        cost is not None,
        None if cost is not None else "constant_profile",
    )


def test_transfer_probability_matches_hand_calculation():
    velocities = np.array([-1e308, -2 / np.pi, 0.0, 2 / np.pi, 1e308])
    with np.errstate(all="raise"):
        probabilities = ba.transfer_probability(velocities)
    np.testing.assert_allclose(probabilities, [1.0, 0.5, 0.0, 0.5, 1.0])
    assert np.all((probabilities >= 0) & (probabilities <= 1))
    assert np.all(np.diff(ba.transfer_probability(np.array([0.0, 0.1, 1.0, 10.0]))) > 0)


@pytest.mark.parametrize("velocities", [np.array([np.nan]), np.array([np.inf]), np.array([True])])
def test_transfer_rejects_invalid_values(velocities):
    with pytest.raises(ValueError):
        ba.transfer_probability(velocities)


def test_global_zero_velocity_and_boolean_subtraction():
    mask = np.array([True, False])
    best = ~mask
    velocity = np.zeros(2)
    rng = np.random.default_rng(0)
    candidate, new_velocity = ba.propose_global(
        mask, velocity, best, rng, frequency=2.0, velocity_limit=6.0
    )
    np.testing.assert_array_equal(new_velocity, [2.0, -2.0])
    assert candidate.dtype == bool
    np.testing.assert_array_equal(mask, [True, False])
    np.testing.assert_array_equal(velocity, [0.0, 0.0])
    unchanged, stationary = ba.propose_global(
        mask, velocity, mask, rng, frequency=0.0, velocity_limit=6.0
    )
    np.testing.assert_array_equal(unchanged, mask)
    np.testing.assert_array_equal(stationary, velocity)
    assert not np.shares_memory(unchanged, mask)


def test_global_velocity_is_clipped_and_inputs_unchanged():
    mask = np.array([True, False])
    velocity = np.array([5.0, -5.0])
    _, next_velocity = ba.propose_global(
        mask, velocity, ~mask, np.random.default_rng(0), frequency=2.0, velocity_limit=6.0
    )
    np.testing.assert_array_equal(next_velocity, [6.0, -6.0])
    np.testing.assert_array_equal(velocity, [5.0, -5.0])


@pytest.mark.parametrize("frequency,limit", [(-1, 6), (np.inf, 6), (1, 0), (1, np.nan)])
def test_global_invalid_parameters_rejected(frequency, limit):
    mask = np.array([True, False])
    with pytest.raises(ValueError):
        ba.propose_global(
            mask,
            np.zeros(2),
            mask,
            np.random.default_rng(0),
            frequency=frequency,
            velocity_limit=limit,
        )


def test_local_proposal_is_seeded_and_never_aliases_best():
    best = np.ones(52, dtype=bool)
    first = ba.propose_local(best, np.random.default_rng(3), mean_loudness=0.9)
    second = ba.propose_local(best, np.random.default_rng(3), mean_loudness=0.9)
    np.testing.assert_array_equal(first, second)
    kept = ba.propose_local(best, np.random.default_rng(0), mean_loudness=0.0)
    np.testing.assert_array_equal(kept, best)
    assert not np.shares_memory(kept, best)


@pytest.mark.parametrize(
    "current,candidate,draw,expected",
    [
        (5.0, 3.0, 0.2, True),
        (5.0, 3.0, 0.95, False),
        (3.0, 3.0, 0.2, False),
        (3.0, 5.0, 0.2, False),
        (None, 3.0, 0.2, True),
        (3.0, None, 0.2, False),
        (None, None, 0.2, False),
        (5.0, 3.0, 0.9, False),
    ],
)
def test_acceptance_is_strict_improvement_and_loudness_gate(current, candidate, draw, expected):
    assert (
        ba.accept_candidate(score(current), score(candidate), loudness=0.9, draw=draw) is expected
    )


def test_acoustic_update_matches_hand_calculation_and_saturates():
    loudness, pulse = ba.update_acoustics(
        1.0, alpha=0.5, pulse_rate_max=0.5, gamma=float(np.log(2)), generation=1
    )
    assert loudness == 0.5
    assert pulse == pytest.approx(0.25)
    rates = [
        ba.update_acoustics(0.9, alpha=0.9, pulse_rate_max=0.5, gamma=0.9, generation=t)[1]
        for t in (1, 2, 3)
    ]
    assert rates[0] < rates[1] < rates[2] < 0.5
    _, saturated = ba.update_acoustics(
        0.9, alpha=0.9, pulse_rate_max=0.5, gamma=1e308, generation=1000
    )
    assert saturated == 0.5


@pytest.mark.parametrize(
    "generation,gamma,expected_exponent",
    [(10**400, 0.9, 745.0), (2**1030, 2.0**-1074, 2.0**-44)],
    ids=["saturates", "small_product"],
)
def test_acoustics_handle_huge_generation_without_losing_small_products(
    generation, gamma, expected_exponent
):
    import math

    loudness, pulse = ba.update_acoustics(
        0.9, alpha=0.9, pulse_rate_max=0.5, gamma=gamma, generation=generation
    )
    assert loudness == pytest.approx(0.81)
    assert pulse == pytest.approx(-0.5 * math.expm1(-expected_exponent), rel=1e-12, abs=0.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"alpha": 0},
        {"generation": True},
        {"gamma": np.inf},
        {"pulse_rate_max": 2},
    ],
)
def test_invalid_acoustic_parameters_rejected(kwargs):
    settings = {"alpha": 0.9, "pulse_rate_max": 0.5, "gamma": 0.9, "generation": 1}
    settings.update(kwargs)
    with pytest.raises(ValueError):
        ba.update_acoustics(0.9, **settings)


def test_ba_reproducibility_feasibility_and_unchanged_input(expression_data, ba_config):
    from dataclasses import asdict

    from iga_iba.objectives import score_bicluster

    before = expression_data.values.copy()
    first = ba.BA(ba_config).optimize(expression_data, seed=0)
    second = ba.BA(ba_config).optimize(expression_data, seed=0)
    assert first.biclusters == second.biclusters
    assert [(p.evaluations, p.scores) for p in first.history] == [
        (p.evaluations, p.scores) for p in second.history
    ]
    np.testing.assert_array_equal(expression_data.values, before)
    assert len(first.biclusters) == 1
    bic = first.biclusters[0]
    assert len(bic.rows) >= 2 and len(bic.columns) >= 2
    assert first.metadata["best_score"] == asdict(
        score_bicluster(expression_data, bic, m1=1, m2=10)
    )
    assert first.metadata["variant"] == "binary_v_atan_v1"


@pytest.mark.parametrize(
    "budget,counts", [(6, [6]), (7, [6, 7]), (13, [6, 12, 13]), (25, [6, 12, 18, 24, 25])]
)
def test_ba_counted_budget_and_partial_sweep(expression_data, ba_config, budget, counts):
    result = ba.BA({**ba_config, "max_evaluations": budget}).optimize(expression_data, seed=1)
    assert [p.evaluations for p in result.history] == counts
    assert result.metadata["evaluations"] == budget
    assert result.metadata["stop_reason"] == "max_evaluations"
    costs = [p.scores["best_cost"] for p in result.history]
    assert all(right <= left for left, right in itertools.pairwise(costs))
    assert all(np.isfinite(value) for p in result.history for value in p.scores.values())


def test_ba_generation_limit(expression_data, ba_config):
    result = ba.BA({**ba_config, "max_evaluations": 100, "max_generations": 2}).optimize(
        expression_data, seed=0
    )
    assert result.metadata["evaluations"] == 18
    assert result.metadata["stop_reason"] == "max_generations"


def test_ba_initial_population_matches_ga(expression_data, ba_config, ga_config):
    from iga_iba.algorithms.ga import GA

    ga_result = GA({**ga_config, "max_evaluations": 6}).optimize(expression_data, seed=2)
    ba_result = ba.BA({**ba_config, "max_evaluations": 6}).optimize(expression_data, seed=2)
    assert ba_result.biclusters == ga_result.biclusters
    assert ba_result.metadata["best_score"] == ga_result.metadata["best_score"]
    assert ba_result.history[0].scores == ga_result.history[0].scores


@pytest.mark.parametrize(
    "key,value",
    [
        ("alpha", 0),
        ("gamma", np.inf),
        ("frequency_min", -1),
        ("velocity_limit", True),
        ("pulse_rate_max", 2),
        ("min_rows", 3),
        ("typo", 1),
    ],
)
def test_ba_direct_settings_validation(expression_data, ba_config, key, value):
    with pytest.raises(ValueError):
        ba.BA({**ba_config, key: value}).optimize(expression_data, seed=0)


@pytest.mark.parametrize("seed", [-1, True, 0.5])
def test_ba_seed_validation(expression_data, ba_config, seed):
    with pytest.raises(ValueError):
        ba.BA(ba_config).optimize(expression_data, seed=seed)


def test_ba_all_invalid_has_explicit_failure(ba_config):
    from iga_iba.types import ExpressionData

    data = ExpressionData(np.ones((2, 4)), ("a", "b"), ("w", "x", "y", "z"))
    with pytest.raises(ValueError, match="no valid bicluster"):
        ba.BA(ba_config).optimize(data, seed=0)


def test_rejected_candidate_updates_archive_without_changing_accepted_state(
    expression_data, ba_config, monkeypatch
):
    observed = []
    loudness_means = []

    def proposal(mask, velocity, best, rng, *, frequency, velocity_limit):
        observed.append((mask.copy(), velocity.copy(), best.copy()))
        return np.ones_like(mask), velocity + 1

    def local(best, rng, *, mean_loudness):
        loudness_means.append(mean_loudness)
        return np.ones_like(best)

    monkeypatch.setattr(ba, "propose_global", proposal)
    monkeypatch.setattr(ba, "propose_local", local)
    monkeypatch.setattr(ba, "accept_candidate", lambda *args, **kwargs: False)
    settings = {**ba_config, "population_size": 2, "max_generations": 2, "max_evaluations": 6}
    result = ba.BA(settings).optimize(expression_data, seed=0)
    assert result.history[0].scores["best_cost"] > 3
    assert result.metadata["best_score"]["cost"] == pytest.approx(3)
    assert result.biclusters[0].columns == (0, 1, 2, 3)
    assert all(
        p.scores["mean_cost"] == result.history[0].scores["mean_cost"] for p in result.history
    )
    assert loudness_means == [0.9] * 4
    np.testing.assert_array_equal(observed[0][0], observed[2][0])
    np.testing.assert_array_equal(observed[2][1], np.ones(6))
    assert observed[1][2].all()  # Next bat sees the archive even though the first rejected it.


def test_large_finite_objective_keeps_ba_history_finite(expression_data, ba_config):
    import json
    from dataclasses import asdict

    result = ba.BA({**ba_config, "m1": 1e308, "m2": 1e308}).optimize(expression_data, seed=0)
    json.dumps(asdict(result), allow_nan=False)
    assert np.isfinite(result.history[-1].scores["mean_cost"])


def test_invalid_initial_population_can_recover(ba_config, monkeypatch):
    from iga_iba.types import ExpressionData

    # With seed 0 and P=2 the initial conditions are (0,1) and (1,3), both constant.
    data = ExpressionData(
        np.array([[1.0, 1.0, 2.0, 1.0], [2.0, 2.0, 4.0, 2.0]]), ("a", "b"), ("w", "x", "y", "z")
    )
    monkeypatch.setattr(ba, "propose_local", lambda best, rng, **kwargs: np.ones_like(best))
    result = ba.BA({**ba_config, "population_size": 2, "max_evaluations": 3}).optimize(data, seed=0)
    assert result.history[0].scores == {"valid_count": 0.0}
    assert result.history[-1].scores["best_cost"] == pytest.approx(3.0)
    assert result.metadata["evaluations"] == 3


@pytest.mark.parametrize(
    "acceptance,timing,first_cost,draw,first_accepted,second_guide",
    [
        ("current_bat", "immediate", 1.5, 0.2, True, 1.0),
        ("global_best", "immediate", 1.5, 0.2, False, 1.0),
        ("global_best", "immediate", 0.9, 0.9, False, 0.9),
        ("global_best", "immediate", 0.9, 0.2, True, 0.9),
        ("global_best", "end_of_sweep", 0.9, 0.2, True, 1.0),
        ("valid_replace", "end_of_sweep", 3.0, 0.9, True, 1.0),
        ("valid_replace", "end_of_sweep", None, 0.9, False, 1.0),
    ],
)
def test_bat_acceptance_uses_pre_evaluation_guide(
    ba_config, monkeypatch, acceptance, timing, first_cost, draw, first_accepted, second_guide
):
    old_guide = np.array([True, False])
    new_guide = np.array([False, True])
    current = np.array([True, True])
    population = ba.Population([current.copy(), current.copy()], [score(2.0), score(2.0)])
    state = ba.make_bat_state(2, 2, loudness_initial=0.8)
    context = SimpleNamespace(
        remaining=2,
        rng=SimpleNamespace(random=lambda: draw),
        best_mask=old_guide.copy(),
        best_score=score(1.0),
    )
    guides = []

    def global_proposal(mask, velocity, guide, rng, **kwargs):
        guides.append(guide.copy())
        return new_guide, velocity

    scores = iter((score(first_cost), score(1.7)))

    def evaluate(mask):
        result = next(scores)
        context.remaining -= 1
        if result.valid and result.cost < context.best_score.cost:
            context.best_mask, context.best_score = mask.copy(), result
        return mask, result

    context.evaluate = evaluate
    monkeypatch.setattr(ba, "propose_global", global_proposal)
    mutation_guides = []

    def mutate(mask, guide, rng, *, probability):
        assert probability == 0.1
        mutation_guides.append(guide.copy())
        return mask

    monkeypatch.setattr(ba, "best_guided_mutation", mutate)
    ba.bat_step(
        population,
        state,
        context,
        cfg={
            **ba_config,
            "local_search": "none",
            "acceptance": acceptance,
            "guide_update": timing,
            "bat_mutation": "best_guided_flip",
            "mutation_probability": 0.1,
        },
        sweep=1,
        total_sweeps=1,
    )
    assert population.scores[0].cost == (first_cost if first_accepted else 2.0)
    assert context.best_score.cost == min(1.0, first_cost if first_cost is not None else 1.0)
    np.testing.assert_array_equal(guides, [old_guide, new_guide if second_guide < 1 else old_guide])
    np.testing.assert_array_equal(mutation_guides, guides)
    assert bool(state.loudness[0] < 0.8) == (first_accepted and acceptance != "valid_replace")
