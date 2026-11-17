import numpy as np
import pytest

from iga_iba.algorithms import base, ga, iga
from iga_iba.config import validate_iga_settings
from iga_iba.data import make_synthetic
from iga_iba.types import ExpressionData


@pytest.mark.parametrize(
    "costs,expected",
    [
        ([2, 4, 6, None], ((1, 0.5, 0, None), 0.5)),
        ([1e308, 1.7e308], ((1, 0), 0.5)),
        ([4, None, 4], ((1, None, 1), 1)),
        ([None, None], ((None, None), None)),
    ],
)
def test_population_utilities(costs, expected):
    with np.errstate(all="raise"):
        assert iga.population_utilities(costs) == expected


@pytest.mark.parametrize(
    "floor,knee,base,expected",
    [
        (0.4, 0.7, 0.8, [0.4, 0.55, 0.7, 0.8, 0.8]),
        (0.25 / 52, 0.75 / 52, 1 / 52, [0.25 / 52, 0.5 / 52, 0.75 / 52, 1 / 52, 1 / 52]),
    ],
)
def test_adaptive_rate_interpolates_and_handles_ties(floor, knee, base, expected):
    endpoints = {"floor": floor, "at_mean": knee, "below_mean": base}
    assert [
        iga.adaptive_rate(u, mean_utility=0.5, **endpoints) for u in (1, 0.75, 0.5, 0, None)
    ] == pytest.approx(expected)
    assert iga.adaptive_rate(1, mean_utility=1, **endpoints) == base
    assert iga.adaptive_rate(None, mean_utility=None, **endpoints) == base


def numerical_result(result):
    return (
        result.biclusters,
        result.metadata["best_score"],
        [(point.evaluations, point.scores) for point in result.history],
        result.metadata["stop_reason"],
    )


@pytest.mark.parametrize("seed", range(3))
def test_fixed_iga_matches_ga_at_partial_generation(iga_config, ga_config, seed):
    data, _ = make_synthetic(seed=42)
    result = iga.IGA(
        {
            **iga_config,
            "adaptive_crossover": False,
            "adaptive_mutation": False,
            "max_evaluations": 13,
        }
    ).optimize(data, seed=seed)
    reference = ga.GA({**ga_config, "max_evaluations": 13}).optimize(data, seed=seed)
    assert [p.evaluations for p in result.history] == [6, 11, 13]
    assert numerical_result(result) == numerical_result(reference)
    assert result.metadata["algorithm"] == "iga"
    assert result.metadata["variant"] == "adaptive_ga_v1"


def test_adaptive_initialization_matches_ga(iga_config, ga_config):
    data, _ = make_synthetic(seed=42)
    result = iga.IGA({**iga_config, "max_evaluations": 6}).optimize(data, seed=2)
    reference = ga.GA({**ga_config, "max_evaluations": 6}).optimize(data, seed=2)
    assert len(result.history) == 1
    assert numerical_result(result) == numerical_result(reference)


@pytest.mark.parametrize(
    "overrides,counts,reason",
    [
        ({"max_evaluations": 13}, [6, 11, 13], "max_evaluations"),
        ({"max_generations": 2}, [6, 11, 16], "max_generations"),
    ],
)
def test_iga_reproducibility_and_budget(iga_config, overrides, counts, reason):
    data, _ = make_synthetic(seed=42)
    before = data.values.copy()
    optimizer = iga.IGA({**iga_config, **overrides})
    first = optimizer.optimize(data, seed=0)
    second = optimizer.optimize(data, seed=0)
    assert numerical_result(first) == numerical_result(second)
    np.testing.assert_array_equal(data.values, before)
    assert [p.evaluations for p in first.history] == counts
    assert first.metadata["stop_reason"] == reason
    costs = [p.scores["best_cost"] for p in first.history]
    assert np.isfinite(costs).all()
    assert costs == sorted(costs, reverse=True)


def test_iga_all_invalid_population_fails_explicitly(iga_config, expression_data):
    data = ExpressionData(
        np.ones_like(expression_data.values),
        expression_data.gene_ids,
        expression_data.condition_ids,
    )
    with pytest.raises(ValueError, match="no valid bicluster found within the evaluation budget"):
        iga.IGA(iga_config).optimize(data, seed=1)


@pytest.mark.parametrize(
    "adapt_cross,adapt_mutation,cross_rate,mutation_rates",
    [
        (True, True, 0.4, (0.25 / 52, 0.75 / 52)),
        (True, False, 0.4, (1 / 52, 1 / 52)),
        (False, True, 0.8, (0.25 / 52, 0.75 / 52)),
    ],
)
def test_mating_uses_better_parent_for_cross_and_corresponding_parent_for_mutation(
    iga_config, monkeypatch, adapt_cross, adapt_mutation, cross_rate, mutation_rates
):
    parents = iter((0, 1))
    monkeypatch.setattr(iga, "tournament_select", lambda *args, **kwargs: next(parents))
    population = [np.full(52, index == 1) for index in range(4)]

    def cross(a, b, rng, *, probability):
        assert a is population[0] and b is population[1]
        assert probability == pytest.approx(cross_rate)
        return b.copy(), a.copy()

    monkeypatch.setattr(iga, "one_point_crossover", cross)
    settings = {
        **iga_config,
        "mutation_probability": 1 / 52,
        "adaptive_crossover": adapt_cross,
        "adaptive_mutation": adapt_mutation,
    }
    mate = iga._prepare_mating(
        validate_iga_settings(settings), population, [2, 4, 6, None], np.random.default_rng(0)
    )
    children, rates = mate()
    assert children[0].all() and not children[1].any()
    assert rates == pytest.approx(mutation_rates)


def test_iga_custom_rates_control_mating(iga_config, monkeypatch):
    parent_indices = iter((0, 1))
    monkeypatch.setattr(iga, "tournament_select", lambda *args, **kwargs: next(parent_indices))
    seen = []

    def cross(first, second, rng, *, probability):
        seen.append(probability)
        return first.copy(), second.copy()

    monkeypatch.setattr(iga, "one_point_crossover", cross)
    settings = validate_iga_settings(
        {
            **iga_config,
            "crossover_floor_ratio": 0.7,
            "mutation_floor_ratio": 0.5,
            "mutation_at_mean_ratio": 0.9,
        }
    )
    population = [np.full(6, index == 1) for index in range(3)]
    _, rates = iga._prepare_mating(
        settings, population, [2.0, 4.0, 6.0], np.random.default_rng(0)
    )()
    assert seen == pytest.approx([0.56])
    assert rates == pytest.approx((0.05, 0.09))


def test_archive_mating_uses_distinct_valid_donor_and_can_exchange_an_endpoint(
    iga_config, monkeypatch
):
    archive = np.array([True, True, False, True, True, False])
    donor = archive.copy()
    donor[-1] = True
    invalid = ~archive
    recorded = []

    def no_difference_in_cut(first, second, rng, *, probability):
        assert first is archive and second is donor
        assert probability == 1.0
        return first.copy(), second.copy()

    monkeypatch.setattr(iga, "two_point_crossover", no_difference_in_cut)
    settings = validate_iga_settings(
        {**iga_config, "crossover": "two_point", "fitness_mapping": "inverse_cost"}
    )
    mate = iga._prepare_mating(
        settings,
        [archive.copy(), donor, invalid],
        [1.0, 2.0, None],
        np.random.default_rng(1),
        archive=(archive, 1.0),
        observe_mating=recorded.append,
    )
    children, _ = mate()
    np.testing.assert_array_equal(children[0], donor)
    np.testing.assert_array_equal(children[1], archive)
    assert recorded == ["recombined"]


def test_archive_mating_falls_back_to_base_mutation_without_a_weighted_donor(iga_config):
    archive = np.array([True, True, False, True, True, False])
    recorded = []
    settings = validate_iga_settings(iga_config)
    mate = iga._prepare_mating(
        settings,
        [archive.copy(), ~archive],
        [1.0, None],
        np.random.default_rng(1),
        archive=(archive, 1.0),
        observe_mating=recorded.append,
    )
    children, rates = mate()
    assert recorded == ["mutation_only"]
    assert rates == (settings["mutation_probability"],) * 2
    assert all(np.array_equal(child, archive) and child is not archive for child in children)
    assert not np.shares_memory(*children)


def test_support_edit_uses_other_segment_when_selected_segment_has_no_eligible_bits():
    class FirstChoice:
        def integers(self, high):
            assert high == 2
            return 0

        def choice(self, eligible):
            np.testing.assert_array_equal(eligible, [2])
            return 2

    mask = np.array([True, True, True, True, False])
    edited = iga.support_edit(
        mask, FirstChoice(), n_genes=2, n_conditions=3, min_rows=2, min_columns=2
    )
    assert edited.all()
    assert np.count_nonzero(mask != edited) == 1


def test_support_edit_changes_one_selected_dimension_without_crossing_minimum():
    mask = np.array([True, True, True, False, True, True, False])
    dims = {"n_genes": 4, "n_conditions": 3, "min_rows": 2, "min_columns": 2}
    rng = np.random.default_rng(11)
    edits = [iga.support_edit(mask, rng, **dims) for _ in range(300)]
    assert all(np.count_nonzero(mask != edited) == 1 for edited in edits)
    assert all(edited[:4].sum() >= 2 and edited[4:].sum() >= 2 for edited in edits)
    gene_edits = sum(np.any(mask[:4] != edited[:4]) for edited in edits)
    assert 100 < gene_edits < 200
    assert any(edited[:4].sum() == 2 for edited in edits)
    assert any(edited[4:].sum() == 3 for edited in edits)


def test_support_branch_edits_a_zero_rate_child_in_the_generation(iga_config, monkeypatch):
    data, _ = make_synthetic(seed=42)
    cfg = validate_iga_settings({**iga_config, "mutation_probability": 0, "elite_count": 0})
    cfg["support_edit_probability"] = 1.0
    context = base.SearchContext(data, cfg, np.random.default_rng(11))
    population = context.initialize()
    mask = np.zeros(sum(data.values.shape), dtype=bool)

    def mating(*args, **kwargs):
        return lambda: ((mask.copy(), mask.copy()), (0.0, 0.0))

    def forbidden(*args, **kwargs):
        pytest.fail("Selected support branch must skip bit-flip mutation")

    monkeypatch.setattr(iga, "_prepare_mating", mating)
    monkeypatch.setattr(iga, "bit_flip_mutation", forbidden)
    generation = iga.genetic_step(population, context, cfg=cfg)
    assert all(
        child[:40].sum() >= 2 and child[40:].sum() >= 2 for child in generation.population.masks
    )
    assert all(child.sum() == 5 for child in generation.population.masks)
    assert not mask.any()


@pytest.mark.parametrize("elites,expected", [(0, [6, 12, 13]), (3, [6, 9, 12, 13])])
def test_iga_elite_count_changes_offspring_budget(iga_config, elites, expected):
    data, _ = make_synthetic(seed=42)
    result = iga.IGA({**iga_config, "elite_count": elites, "max_evaluations": 13}).optimize(
        data, seed=0
    )
    assert [point.evaluations for point in result.history] == expected
    assert result.metadata["evaluations"] == 13


def test_iga_scores_only_initial_masks_and_admitted_children(iga_config, monkeypatch):
    data, _ = make_synthetic(seed=42)
    calls = {"score": 0, "mutate": 0}
    score, mutate = base.score_bicluster, iga.bit_flip_mutation

    def count_score(*args, **kwargs):
        calls["score"] += 1
        return score(*args, **kwargs)

    def count_mutation(*args, **kwargs):
        calls["mutate"] += 1
        return mutate(*args, **kwargs)

    monkeypatch.setattr(base, "score_bicluster", count_score)
    monkeypatch.setattr(iga, "bit_flip_mutation", count_mutation)
    result = iga.IGA({**iga_config, "max_evaluations": 12}).optimize(data, seed=0)
    assert [p.evaluations for p in result.history] == [6, 11, 12]
    assert calls == {"score": 12, "mutate": 6}


@pytest.mark.parametrize(
    "utilities,expected",
    [
        ([1, 0.5, 0, None], [4 / 9, 1 / 3, 2 / 9, 0]),
        ([1, None, 1], [0.5, 0, 0.5]),
        ([None, None, None], [1 / 3] * 3),
    ],
)
def test_roulette_selection_weights(utilities, expected):
    class RecordingRng:
        def choice(self, size, *, p=None):
            assert size == len(utilities)
            probabilities = [1 / size] * size if p is None else p
            assert probabilities == pytest.approx(expected)
            return 0

    assert iga.roulette_select(utilities, RecordingRng()) == 0


def test_roulette_requires_nonempty_population():
    with pytest.raises(ValueError, match="nonempty"):
        iga.roulette_select([], np.random.default_rng(0))


def test_two_point_crossover_swaps_same_offsets_across_segment_boundary():
    class KnownCuts:
        def random(self):
            return 0.0

        def choice(self, positions, *, size, replace):
            assert list(positions) == list(range(1, 8))
            assert size == 2 and replace is False
            return [5, 2]

    a = np.zeros(8, dtype=bool)
    b = np.ones(8, dtype=bool)
    left, right = iga.two_point_crossover(a, b, KnownCuts(), probability=1)
    np.testing.assert_array_equal(left, [0, 0, 1, 1, 1, 0, 0, 0])
    np.testing.assert_array_equal(right, ~left)
    assert not any(np.shares_memory(child, parent) for child in (left, right) for parent in (a, b))
    assert not a.any() and b.all()
    left, right = iga.two_point_crossover(a, b, np.random.default_rng(0), probability=0)
    assert np.array_equal(left, a) and np.array_equal(right, b)
    assert not np.shares_memory(left, a) and not np.shares_memory(right, b)


@pytest.mark.parametrize(
    "invalid", [np.zeros(2, dtype=bool), np.zeros((2, 2), dtype=bool), np.zeros(4)]
)
def test_two_point_crossover_rejects_invalid_masks(invalid):
    with pytest.raises(ValueError, match="Boolean vectors"):
        iga.two_point_crossover(
            invalid, np.zeros(4, dtype=bool), np.random.default_rng(0), probability=1
        )


@pytest.mark.parametrize(
    "selection,crossover",
    [("roulette", "one_point"), ("tournament", "two_point"), ("roulette", "two_point")],
)
def test_optional_iga_operators_are_reproducible(iga_config, selection, crossover):
    data, _ = make_synthetic(seed=42)
    optimizer = iga.IGA(
        {
            **iga_config,
            "selection": selection,
            "crossover": crossover,
            "max_evaluations": 13,
        }
    )
    first, second = (optimizer.optimize(data, seed=1) for _ in range(2))
    assert numerical_result(first) == numerical_result(second)
    assert first.metadata["evaluations"] == 13
    assert first.metadata["settings"]["selection"] == selection
    assert first.metadata["settings"]["crossover"] == crossover
