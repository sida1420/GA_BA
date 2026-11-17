"""Baseline GA using the shared genetic search."""

from iga_iba.config import validate_ga_settings
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, OptimizationResult

from .base import Optimizer
from .iga import _run_genetic_search, bit_flip_mutation, one_point_crossover, tournament_select

__all__ = ["GA", "bit_flip_mutation", "one_point_crossover", "tournament_select"]


class GA(Optimizer):
    """Fixed-operator baseline returning one best bicluster and counted history."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        """Run baseline GA with tournament selection, one cut, and bit flips.

        Resolve settings for the matrix shape, then use the shared genetic
        loop. The configured crossover and mutation rates stay fixed during
        the run. Elites keep their masks and existing scores.
        """
        validate_expression(data)
        cfg = validate_ga_settings(self.config, data.values.shape)
        return _run_genetic_search(data, seed=seed, cfg=cfg, algorithm="ga")
