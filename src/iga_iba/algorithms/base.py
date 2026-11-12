"""Common optimizer contract for baseline and proposed methods."""

from abc import ABC, abstractmethod
from collections.abc import Mapping, Sequence

import numpy as np

from iga_iba.types import ExpressionData, ObjectiveScore, OptimizationResult


def summarize_scores(
    scores: Sequence[ObjectiveScore], best: ObjectiveScore | None
) -> dict[str, float]:
    """Describe the current population and the independent best-evaluated archive."""
    valid_costs = [score.cost for score in scores if score.valid]
    summary = {"valid_count": float(len(valid_costs))}
    if valid_costs:
        # Scale before averaging so a sum of finite nonnegative costs cannot overflow.
        scale = max(valid_costs)
        summary["mean_cost"] = (
            float(np.mean(np.asarray(valid_costs) / scale) * scale) if scale else 0.0
        )
    if best is not None:
        summary.update(
            best_cost=best.cost,
            best_correlation=best.mean_correlation,
            best_genes=float(best.gene_count),
            best_conditions=float(best.condition_count),
        )
    return summary


class Optimizer(ABC):
    """Share configuration and a seeded entry point across benchmark methods.

    Each concrete optimizer validates its settings and owns its search budget.
    """

    def __init__(self, config: Mapping[str, object]) -> None:
        self.config = dict(config)

    @abstractmethod
    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        """Return biclusters and convergence history for one reproducible run."""
        raise NotImplementedError
