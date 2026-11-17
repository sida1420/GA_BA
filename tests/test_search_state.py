import numpy as np
import pytest

from iga_iba.algorithms import base
from iga_iba.encoding import decode
from iga_iba.objectives import score_bicluster


def test_context_counts_repairs_copies_and_enforces_budget(expression_data, ga_config, monkeypatch):
    calls = []
    original = base.score_bicluster

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(base, "score_bicluster", counted)
    cfg = {**ga_config, "max_evaluations": 6}
    ctx = base.SearchContext(expression_data, cfg, np.random.default_rng(4))
    mask = np.zeros(6, dtype=bool)
    candidate, score = ctx.evaluate(mask)
    assert not mask.any()
    assert score == score_bicluster(
        expression_data, decode(candidate, n_genes=2, n_conditions=4), m1=1, m2=10
    )
    saved = ctx.best_mask.copy()
    candidate[:] = False
    np.testing.assert_array_equal(ctx.best_mask, saved)
    for _ in range(5):
        ctx.evaluate(saved)
    assert ctx.evaluations == 6 and ctx.remaining == 0
    with pytest.raises(ValueError, match="budget"):
        ctx.evaluate(saved)
    assert ctx.evaluations == 6 and len(calls) == 6


def test_context_counts_invalid_and_duplicate_masks(expression_data, ga_config):
    from iga_iba.types import ExpressionData

    data = ExpressionData(np.ones((2, 4)), expression_data.gene_ids, expression_data.condition_ids)
    ctx = base.SearchContext(data, ga_config, np.random.default_rng(2))
    first, a = ctx.evaluate(np.ones(6, dtype=bool))
    second, b = ctx.evaluate(first)
    assert not a.valid and not b.valid and ctx.evaluations == 2
    assert ctx.best_mask is None and ctx.best_score is None
    pop = base.Population([first, second], [a, b])
    ctx.checkpoint(pop, phase=0, cycle=0)
    assert ctx.history[0].scores == {"valid_count": 0.0, "phase": 0.0, "cycle": 0.0}


def test_temporary_evaluation_cap_restores_outer_limit_after_error(expression_data, ga_config):
    ctx = base.SearchContext(
        expression_data, {**ga_config, "max_evaluations": 3}, np.random.default_rng(2)
    )
    mask = np.ones(6, dtype=bool)
    with pytest.raises(ValueError, match="Evaluation budget exhausted"), ctx.limit_evaluations(1):
        ctx.evaluate(mask)
        ctx.evaluate(mask)
    assert ctx.evaluations == 1 and ctx.remaining == 2
    ctx.evaluate(mask)
    assert ctx.evaluations == 2 and ctx.remaining == 1


def test_genetic_step_provenance_for_partial_generation(expression_data, ga_config, monkeypatch):
    from iga_iba.algorithms import iga

    ctx = base.SearchContext(
        expression_data, {**ga_config, "max_evaluations": 8}, np.random.default_rng(0)
    )
    pop = ctx.initialize()
    order = sorted(range(6), key=lambda i: (pop.scores[i].cost, i))

    def prepare(masks, costs, rng):
        return lambda: ((masks[0].copy(), masks[0].copy()), (0.0, 0.0))

    monkeypatch.setattr(iga, "_prepare_mating", lambda cfg, *args, **kwargs: prepare(*args))
    result = iga.genetic_step(pop, ctx, cfg={**ga_config, "elite_count": 2})
    assert result.source_indices == (*order[:2], None, None, *order[:2])
    assert len(result.population.masks) == 6 and ctx.evaluations == 8
    for mask in result.population.masks:
        assert not any(np.shares_memory(mask, old) for old in pop.masks)
