from dataclasses import asdict

import numpy as np
import pytest

from iga_iba import objectives
from iga_iba.types import Bicluster, ExpressionData


def test_perfect_correlation_cost(expression_data):
    score = objectives.score_bicluster(expression_data, Bicluster((0, 1), (0, 1)), m1=1, m2=10)
    assert score.valid
    assert score.cost == pytest.approx(5.5)
    assert score.mean_correlation == pytest.approx(1)
    assert score.correlation_std == pytest.approx(0)
    assert (score.gene_count, score.condition_count) == (2, 2)
    assert (score.gene_penalty, score.condition_penalty) == (0.5, 5)
    wider = objectives.score_bicluster(
        expression_data, Bicluster((0, 1), (0, 1, 2, 3)), m1=1, m2=10
    )
    assert wider.cost == pytest.approx(3)


def test_signed_correlations_and_population_dispersion():
    data = ExpressionData(
        np.array([[1.0, 2.0, 3.0, 4.0], [2.0, 4.0, 6.0, 8.0], [4.0, 3.0, 2.0, 1.0]]),
        ("a", "b", "c"),
        ("w", "x", "y", "z"),
    )
    score = objectives.score_bicluster(data, Bicluster((0, 1, 2), (0, 1, 2, 3)), m1=1, m2=10)
    assert score.mean_correlation == pytest.approx(-1 / 3)
    assert score.correlation_std == pytest.approx(2 * np.sqrt(2) / 3)
    assert score.cost == pytest.approx(4 / 3 + 2 * np.sqrt(2) / 3 + 1 / 3 + 2.5)


@pytest.mark.parametrize(
    "values,bic",
    [
        (np.ones((2, 3)), Bicluster((0, 1), (0, 1))),
        (np.array([[1.0, 2.0, 3.0], [2.0, 4.0, 6.0]]), Bicluster((0,), (0, 1))),
        (np.array([[1e308, -1e308, 1e308], [1.0, 2.0, 3.0]]), Bicluster((0, 1), (0, 1, 2))),
    ],
)
def test_invalid_scores_are_explicit_and_finite(values, bic):
    data = ExpressionData(values, ("a", "b"), ("x", "y", "z"))
    score = objectives.score_bicluster(data, bic, m1=1, m2=10)
    assert not score.valid and score.cost is None and score.reason
    assert all(
        not isinstance(value, float) or np.isfinite(value) for value in asdict(score).values()
    )


@pytest.mark.parametrize(
    "bic",
    [Bicluster((0, 0), (0, 1)), Bicluster((0, 1), (0, 4)), Bicluster((0, 1), (0, True))],
)
def test_invalid_indices_return_an_invalid_score(expression_data, bic):
    score = objectives.score_bicluster(expression_data, bic, m1=1, m2=10)
    assert not score.valid and score.cost is None and score.reason == "invalid_indices"


@pytest.mark.parametrize("m1,m2", [(0, 1), (-1, 2), (np.nan, 1), (1, np.inf)])
def test_invalid_weights_rejected(expression_data, m1, m2):
    with pytest.raises(ValueError):
        objectives.score_bicluster(expression_data, Bicluster((0, 1), (0, 1)), m1=m1, m2=m2)
