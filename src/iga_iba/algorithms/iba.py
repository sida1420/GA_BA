"""Standalone IBA using the shared binary bat sweep."""

from iga_iba.config import validate_iba_settings
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, OptimizationResult

from .ba import _run_bat_search, best_guided_mutation, inertia_weight, paper_inertia_weight
from .base import Optimizer

__all__ = ["IBA", "best_guided_mutation", "inertia_weight", "paper_inertia_weight"]


class IBA(Optimizer):
    """Binary BA with independently configurable inertia and mutation."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        """Run the shared bat search with IBA's inertia and mutation settings.

        Inertia controls how much previous velocity carries into a sweep.
        Mutation edits the selected proposal before repair and scoring. The
        shared loop handles acceptance, checkpoints, and stopping.
        """
        validate_expression(data)
        cfg = validate_iba_settings(self.config, data.values.shape)
        return _run_bat_search(
            data,
            seed=seed,
            cfg=cfg,
            algorithm="iba",
            variant="binary_v_atan_iba_v1",
        )
