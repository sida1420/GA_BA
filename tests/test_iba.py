import numpy as np
import pytest

from iga_iba.algorithms import ba, base, iba
from iga_iba.data import make_synthetic
from iga_iba.types import ExpressionData


def test_inertia_schedule_reaches_bounds_and_decreases():
    weights = [iba.inertia_weight(i, 3, inertia_max=0.9, inertia_min=0.4) for i in (1, 2, 3)]
    assert weights[0] == 0.9
    assert weights[1] == pytest.approx(0.482466, abs=1e-6)
    assert weights[2] == 0.4
    assert weights[0] > weights[1] > weights[2]
    assert iba.inertia_weight(1, 1, inertia_max=0.9, inertia_min=0.4) == 0.9
    assert iba.inertia_weight(2, 3, inertia_max=0.7, inertia_min=0.7) == 0.7


@pytest.mark.parametrize(
    "sweep,total,high,low",
    [
        (0, 3, 0.9, 0.4),
        (4, 3, 0.9, 0.4),
        (1, 0, 0.9, 0.4),
        (True, 3, 0.9, 0.4),
        (1, 3, float("inf"), 0.4),
        (1, 3, 0.4, 0.9),
        (1, 3, 1.1, 0.4),
        (1, 3, 0.9, True),
    ],
)
def test_inertia_rejects_invalid_indices_and_bounds(sweep, total, high, low):
    with pytest.raises(ValueError):
        iba.inertia_weight(sweep, total, inertia_max=high, inertia_min=low)


def numerical(result):
    return (
        result.biclusters,
        result.metadata["best_score"],
        [(point.evaluations, point.scores) for point in result.history],
        result.metadata["stop_reason"],
    )


@pytest.mark.parametrize("budget", [6, 13, 25])
def test_iba_disabled_operators_match_ba(ba_config, iba_config, budget):
    data, _ = make_synthetic(seed=42)
    expected = ba.BA({**ba_config, "max_evaluations": budget}).optimize(data, seed=2)
    actual = iba.IBA(
        {
            **iba_config,
            "max_evaluations": budget,
            "inertia_schedule": "fixed",
            "mutation_probability": 0,
        }
    ).optimize(data, seed=2)
    assert numerical(actual) == numerical(expected)
    assert actual.metadata["evaluations"] == expected.metadata["evaluations"] == budget
    assert actual.metadata["algorithm"] == "iba"
    assert actual.metadata["variant"] == "binary_v_atan_iba_v1"


@pytest.mark.parametrize("budget,expected", [(6, []), (7, [(1, 1)]), (13, [(1, 2), (2, 2)])])
def test_iba_inertia_uses_reachable_sweeps(iba_config, monkeypatch, budget, expected):
    data, _ = make_synthetic(seed=42)
    schedule = iba.inertia_weight
    observed = []

    def record(sweep, total_sweeps, **kwargs):
        observed.append((sweep, total_sweeps))
        return schedule(sweep, total_sweeps, **kwargs)

    monkeypatch.setattr(iba, "inertia_weight", record)
    result = iba.IBA(
        {
            **iba_config,
            "max_evaluations": budget,
            "max_generations": 500,
            "mutation_probability": 0,
        }
    ).optimize(data, seed=0)
    assert result.metadata["evaluations"] == budget
    assert observed == expected


def test_iba_scales_previous_velocity_and_skips_disabled_mutation(
    iba_config, expression_data, monkeypatch
):
    propose_global = ba.propose_global
    velocities = []

    def proposal(mask, velocity, best, rng, *, frequency, velocity_limit):
        velocities.append(velocity.copy())
        if len(velocities) == 3:
            x = np.ones_like(mask)
            _, updated = propose_global(
                x, velocity, ~x, rng, frequency=0.5, velocity_limit=velocity_limit
            )
            np.testing.assert_allclose(updated, 1.3)
        return mask.copy(), np.full(mask.size, 2.0)

    def forbidden(*args, **kwargs):
        pytest.fail("Disabled mutation should never be called")

    monkeypatch.setattr(ba, "propose_global", proposal)
    monkeypatch.setattr(iba, "bit_flip_mutation", forbidden, raising=False)
    result = iba.IBA(
        {
            **iba_config,
            "population_size": 2,
            "max_evaluations": 5,
            "mutation_probability": 0,
        }
    ).optimize(expression_data, seed=0)
    assert [p.evaluations for p in result.history] == [2, 4, 5]
    np.testing.assert_array_equal(velocities[:2], np.zeros((2, 6)))
    np.testing.assert_allclose(velocities[2], 0.8)


def test_iba_mutates_selected_global_or_local_proposal_before_repair(
    iba_config, expression_data, monkeypatch
):
    local = np.array([0, 0, 0, 0, 1, 1], dtype=bool)
    global_mask = np.array([0, 0, 1, 1, 0, 0], dtype=bool)
    raw_masks, scores = [], []
    repair, score = base.repair, base.score_bicluster

    def capture_repair(mask, **kwargs):
        raw_masks.append(mask.copy())
        return repair(mask, **kwargs)

    def capture_score(data, candidate, **kwargs):
        scores.append(candidate)
        return score(data, candidate, **kwargs)

    monkeypatch.setattr(base, "repair", capture_repair)
    monkeypatch.setattr(base, "score_bicluster", capture_score)
    monkeypatch.setattr(ba, "propose_global", lambda mask, v, *a, **kw: (global_mask.copy(), v))
    monkeypatch.setattr(ba, "propose_local", lambda *a, **kw: local.copy())
    monkeypatch.setattr(ba, "accept_candidate", lambda *a, **kw: True)
    monkeypatch.setattr(ba, "update_acoustics", lambda *a, **kw: (0.9, 1.0))
    result = iba.IBA(
        {
            **iba_config,
            "population_size": 2,
            "max_evaluations": 6,
            "mutation_probability": 1,
        }
    ).optimize(expression_data, seed=0)
    np.testing.assert_array_equal(raw_masks[2:], [~local, ~local, ~global_mask, ~global_mask])
    assert len(scores) == len(raw_masks) == result.metadata["evaluations"] == 6
    assert [candidate.columns for candidate in scores[2:]] == [(0, 1), (0, 1), (2, 3), (2, 3)]


def test_iba_rejected_mutation_can_update_archive(iba_config, expression_data, monkeypatch):
    observed, mean_loudness, accepted_costs = [], [], []

    def proposal(mask, velocity, best, rng, *, frequency, velocity_limit):
        observed.append((mask.copy(), velocity.copy(), best.copy()))
        return mask.copy(), velocity + 1

    def local(best, rng, *, mean_loudness: float):
        return np.zeros_like(best)

    def reject(current, candidate, *, loudness, draw):
        accepted_costs.append(current.cost)
        mean_loudness.append(loudness)
        return False

    def forbidden(*args, **kwargs):
        pytest.fail("Rejection should preserve acoustics")

    monkeypatch.setattr(ba, "propose_global", proposal)
    monkeypatch.setattr(ba, "propose_local", local)
    monkeypatch.setattr(ba, "accept_candidate", reject)
    monkeypatch.setattr(ba, "update_acoustics", forbidden)
    result = iba.IBA(
        {
            **iba_config,
            "population_size": 2,
            "max_evaluations": 6,
            "inertia_schedule": "fixed",
            "mutation_probability": 1,
        }
    ).optimize(expression_data, seed=0)
    assert result.history[0].scores["best_cost"] > 3
    assert result.metadata["best_score"]["cost"] == pytest.approx(3)
    assert result.biclusters[0].columns == (0, 1, 2, 3)
    assert mean_loudness == [0.9] * 4
    assert accepted_costs[:2] == accepted_costs[2:]
    np.testing.assert_array_equal(observed[0][0], observed[2][0])
    np.testing.assert_array_equal(observed[2][1], np.ones(6))
    assert observed[1][2].all()


def test_iba_mutation_can_recover_from_invalid_initialization(iba_config, monkeypatch):
    data = ExpressionData(
        np.array([[1.0, 1.0, 2.0, 1.0], [2.0, 2.0, 4.0, 2.0]]), ("a", "b"), ("w", "x", "y", "z")
    )
    monkeypatch.setattr(ba, "propose_local", lambda best, rng, **kwargs: np.zeros_like(best))
    result = iba.IBA(
        {
            **iba_config,
            "population_size": 2,
            "max_evaluations": 3,
            "mutation_probability": 1,
        }
    ).optimize(data, seed=0)
    assert result.history[0].scores == {"valid_count": 0.0}
    assert result.history[-1].scores["best_cost"] == pytest.approx(3.0)
    assert result.metadata["evaluations"] == 3


def test_iba_all_invalid_has_explicit_failure(iba_config, expression_data):
    data = ExpressionData(
        np.ones_like(expression_data.values),
        expression_data.gene_ids,
        expression_data.condition_ids,
    )
    with pytest.raises(ValueError, match="no valid bicluster found within the evaluation budget"):
        iba.IBA(iba_config).optimize(data, seed=0)
