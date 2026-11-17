"""Signed Pearson coherence, population dispersion, and reciprocal-size penalties.

The ddof=0 dispersion interpretation is a declared project choice (pearson_size_v1),
not a resolved definition from the source paper.
"""

from collections.abc import Mapping

import numpy as np

from .encoding import validate_bicluster_indices
from .types import Bicluster, ExpressionData, ObjectiveScore


def score_bicluster(
    data: ExpressionData,
    bicluster: Bicluster,
    *,
    m1: float,
    m2: float,
    variance_epsilon: float = 1e-12,
) -> ObjectiveScore:
    """Score one selected submatrix, with lower cost indicating a better result.

    Compute signed Pearson correlations between gene profiles over the
    selected conditions. The cost is ``1 - mean + std + m1 / g + m2 / c``,
    where ``g`` and ``c`` count selected genes and conditions. It rewards
    high average correlation, consistent correlations, and larger subsets.
    Return a score with a reason if the bicluster is invalid. Constant or
    near-constant gene profiles are invalid because Pearson is undefined
    or unstable for them.
    """
    for value, positive in ((m1, True), (m2, True), (variance_epsilon, False)):
        if (
            isinstance(value, bool)
            or not isinstance(value, (int, float, np.number))
            or not np.isfinite(value)
            or value < 0
            or (positive and value == 0)
        ):
            raise ValueError(
                "Weights must be positive finite numbers; variance tolerance nonnegative"
            )
    g, c = len(bicluster.rows), len(bicluster.columns)

    def invalid(reason: str) -> ObjectiveScore:
        return ObjectiveScore(None, None, None, None, None, g, c, False, reason)

    if g < 2 or c < 2:
        return invalid("too_small")
    try:
        validate_bicluster_indices(
            bicluster, n_genes=data.values.shape[0], n_conditions=data.values.shape[1]
        )
    except ValueError:
        return invalid("invalid_indices")
    block = np.asarray(data.values[np.ix_(bicluster.rows, bicluster.columns)], dtype=np.float64)
    if not np.isfinite(block).all():
        return invalid("non_finite")
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        variances = block.var(axis=1)
        if not np.isfinite(variances).all():
            return invalid("numerical_error")
        if np.any(variances <= variance_epsilon):
            return invalid("constant_profile")
        # Use each gene pair once and exclude self-correlations on the diagonal.
        pairwise = np.corrcoef(block)[np.triu_indices(g, k=1)]
        if not np.isfinite(pairwise).all():
            return invalid("numerical_error")
        pairwise = np.clip(pairwise, -1.0, 1.0)
        mean, std = float(pairwise.mean()), float(pairwise.std(ddof=0))
        gp, cp = float(m1 / g), float(m2 / c)
        cost = 1.0 - mean + std + gp + cp
    if not np.isfinite(cost):
        return invalid("numerical_error")
    return ObjectiveScore(cost, mean, std, gp, cp, g, c, True, None)


def objective_settings(settings: Mapping[str, object]) -> dict[str, object]:
    """Record the formula and weights needed to compare or reproduce scores."""
    return {
        "name": "pearson_size_v1",
        "direction": "minimize",
        "dispersion": "pairwise_std_ddof0",
        "m1": settings["m1"],
        "m2": settings["m2"],
        "variance_epsilon": settings["variance_epsilon"],
    }
