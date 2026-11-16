"""Binary bat search with bounded decreasing inertia and extra mutation."""

import math
from functools import partial

import numpy as np

from iga_iba.config import validate_iba_settings, validate_inertia_bounds, validate_probability
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, OptimizationResult

from .ba import _run_bat_search
from .base import Mask, Optimizer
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


def paper_inertia_weight(
    sweep: int, total_sweeps: int, *, inertia_max: float, inertia_min: float
) -> float:
    """Printed Eq. (2), without normalizing arctan; bounds name parameters only."""
    if type(sweep) is not int or type(total_sweeps) is not int or not 1 <= sweep <= total_sweeps:
        raise ValueError("IBA sweep must be between one and the total number of sweeps")
    lower, upper = validate_inertia_bounds(inertia_min, inertia_max)
    return upper - (upper - lower) * math.atan(4 * (sweep / total_sweeps))


def best_guided_mutation(
    mask: Mask, best: Mask, rng: np.random.Generator, *, probability: float
) -> Mask:
    """Eq. (4): flip proposal bits with probability pm, otherwise copy best bits."""
    probability = validate_probability(probability)
    return np.where(rng.random(mask.shape) < probability, ~mask, best)


def _operator_callbacks(cfg, *, mutation_kind=None, guided=best_guided_mutation):
    schedule = None
    if cfg["inertia_schedule"] != "fixed":
        formula = (
            paper_inertia_weight if cfg["inertia_schedule"] == "paper_arctan" else inertia_weight
        )
        schedule = partial(formula, inertia_min=cfg["inertia_min"], inertia_max=cfg["inertia_max"])
        if cfg["inertia_schedule"] == "paper_arctan" or "inertia_horizon" in cfg:
            # An explicit bat clock is independent of work assigned to the genetic phase.
            bound = schedule
            schedule = lambda sweep, total: bound(
                sweep, cfg.get("inertia_horizon", cfg["max_generations"])
            )
    probability = cfg["mutation_probability"]
    kind = mutation_kind if mutation_kind is not None else cfg.get("bat_mutation", "bit_flip")
    if kind == "best_guided_flip":
        return schedule, None, partial(guided, probability=probability)
    mutation = partial(bit_flip_mutation, probability=probability) if probability > 0 else None
    return schedule, mutation, None


class IBA(Optimizer):
    """Binary BA with independently configurable inertia and mutation."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        validate_expression(data)
        cfg = validate_iba_settings(self.config, data.values.shape)
        schedule, mutation, guided = _operator_callbacks(cfg)
        return _run_bat_search(
            data,
            seed=seed,
            cfg=cfg,
            algorithm="iba",
            variant="binary_v_atan_iba_v1",
            inertia_for_sweep=schedule,
            mutate_proposal=mutation,
            mutate_guided=guided,
        )
