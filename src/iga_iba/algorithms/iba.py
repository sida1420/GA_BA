"""Binary bat search with bounded decreasing inertia and extra mutation."""

import math
from functools import partial

from iga_iba.config import validate_iba_settings, validate_inertia_bounds
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, OptimizationResult

from .ba import _run_bat_search
from .base import Optimizer
from .ga import bit_flip_mutation


def inertia_weight(
    sweep: int, total_sweeps: int, *, inertia_max: float, inertia_min: float
) -> float:
    """Return the bounded arctangent weight for a one-based sweep."""
    if type(sweep) is not int or type(total_sweeps) is not int or not 1 <= sweep <= total_sweeps:
        raise ValueError("IBA sweep must be between one and the total number of sweeps")
    lower, upper = validate_inertia_bounds(inertia_min, inertia_max)
    if sweep == 1:
        return upper
    if sweep == total_sweeps:
        return lower
    progress = (sweep - 1) / (total_sweeps - 1)
    return upper - (upper - lower) * (math.atan(4 * progress) / math.atan(4))


class IBA(Optimizer):
    """Binary BA with independently configurable inertia and mutation."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        validate_expression(data)
        cfg = validate_iba_settings(self.config, data.values.shape)
        schedule = None
        if cfg["inertia_schedule"] == "arctan_decay":
            schedule = partial(
                inertia_weight, inertia_min=cfg["inertia_min"], inertia_max=cfg["inertia_max"]
            )
        probability = cfg["mutation_probability"]
        mutation = partial(bit_flip_mutation, probability=probability) if probability > 0 else None
        return _run_bat_search(
            data,
            seed=seed,
            cfg=cfg,
            algorithm="iba",
            variant="binary_v_atan_iba_v1",
            inertia_for_sweep=schedule,
            mutate_proposal=mutation,
        )
