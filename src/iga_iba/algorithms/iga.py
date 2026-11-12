"""Genetic search with fitness-dependent operator rates."""

from collections.abc import Mapping, Sequence
from functools import partial
from statistics import fmean

import numpy as np

from iga_iba.config import validate_iga_settings, validate_probability
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, OptimizationResult

from .base import Optimizer
from .ga import Mask, Mating, _run_genetic_search, one_point_crossover, tournament_select


def population_utilities(
    costs: Sequence[float | None],
    *,
    mapping: str = "linear",
) -> tuple[tuple[float | None, ...], float | None]:
    """Normalize valid costs to higher-is-better utilities, leaving invalid costs absent."""
    valid = [cost for cost in costs if cost is not None]
    if not valid:
        return (None,) * len(costs), None
    best, worst = min(valid), max(valid)
    if mapping == "inverse_cost":
        # Eq. (6), C=0, divided by f_max. Scale cancels in Eqs. (10)–(11).
        utilities = tuple((1 + best) / (1 + cost) if cost is not None else None for cost in costs)
        return utilities, fmean(u for u in utilities if u is not None)
    if mapping != "linear":
        raise ValueError("Unsupported fitness mapping")
    if worst == best:
        return tuple(1.0 if cost is not None else None for cost in costs), 1.0
    spread = worst - best
    utilities = tuple((worst - cost) / spread if cost is not None else None for cost in costs)
    return utilities, fmean(utility for utility in utilities if utility is not None)


def adaptive_rate(
    utility: float | None,
    *,
    mean_utility: float | None,
    floor: float,
    at_mean: float,
    below_mean: float,
) -> float:
    """Use the base rate below the mean, and taper toward the floor for stronger candidates."""
    if utility is None or mean_utility is None or mean_utility == 1 or utility < mean_utility:
        return below_mean
    fraction = min(1.0, max(0.0, (1 - utility) / (1 - mean_utility)))
    return floor + (at_mean - floor) * fraction


def roulette_select(
    utilities: Sequence[float | None], rng: np.random.Generator, *, offset: float = 1.0
) -> int:
    """Sample by utility, using a uniform fallback when there are no valid costs."""
    if not len(utilities):
        raise ValueError("Roulette selection requires a nonempty population")
    weights = np.array([0.0 if utility is None else offset + utility for utility in utilities])
    total = weights.sum()
    return int(rng.choice(len(utilities), p=weights / total if total else None))


def two_point_crossover(
    a: Mask, b: Mask, rng: np.random.Generator, *, probability: float
) -> tuple[Mask, Mask]:
    probability = validate_probability(probability)
    if (
        not isinstance(a, np.ndarray)
        or not isinstance(b, np.ndarray)
        or a.ndim != 1
        or a.shape != b.shape
        or a.size < 3
        or a.dtype != bool
        or b.dtype != bool
    ):
        raise ValueError(
            "Two-point crossover requires equally sized Boolean vectors of length at least three"
        )
    left, right = a.copy(), b.copy()
    if rng.random() < probability:
        start, end = sorted(rng.choice(np.arange(1, a.size), size=2, replace=False))
        left[start:end], right[start:end] = b[start:end], a[start:end]
    return left, right


def _prepare_mating(
    cfg: Mapping[str, object],
    population: Sequence[Mask],
    costs: Sequence[float | None],
    rng: np.random.Generator,
    *,
    fitness_mapping: str = "linear",
) -> Mating:
    adaptive_crossover = cfg["adaptive_crossover"]
    adaptive_mutation = cfg["adaptive_mutation"]
    roulette = cfg["selection"] == "roulette"
    crossover = two_point_crossover if cfg["crossover"] == "two_point" else one_point_crossover
    cross_base, mutation_base = cfg["crossover_probability"], cfg["mutation_probability"]
    utilities, mean = (
        population_utilities(costs, mapping=fitness_mapping)
        if adaptive_crossover or adaptive_mutation or roulette
        else ((), None)
    )
    cross_floor = cfg["crossover_floor_ratio"] * cross_base
    cross_at_mean = cfg["crossover_at_mean_ratio"] * cross_base
    # A parent's mutation rate depends only on this generation's saved scores.
    if adaptive_mutation:
        mutation_floor = cfg["mutation_floor_ratio"] * mutation_base
        mutation_at_mean = cfg["mutation_at_mean_ratio"] * mutation_base
        mutation_rates = tuple(
            adaptive_rate(
                utility,
                mean_utility=mean,
                floor=mutation_floor,
                at_mean=mutation_at_mean,
                below_mean=mutation_base,
            )
            for utility in utilities
        )
    else:
        mutation_rates = (mutation_base,) * len(population)

    def select_parent() -> int:
        if roulette:
            return (
                roulette_select(utilities, rng)
                if fitness_mapping == "linear"
                else roulette_select(utilities, rng, offset=0.0)
            )
        return tournament_select(costs, rng, size=cfg["tournament_size"])

    def mate() -> tuple[tuple[Mask, Mask], tuple[float, float]]:
        first, second = select_parent(), select_parent()
        cross_rate = cross_base
        if adaptive_crossover:
            better = max(
                (u for u in (utilities[first], utilities[second]) if u is not None), default=None
            )
            cross_rate = adaptive_rate(
                better,
                mean_utility=mean,
                floor=cross_floor,
                at_mean=cross_at_mean,
                below_mean=cross_base,
            )
        children = crossover(population[first], population[second], rng, probability=cross_rate)

        return children, (mutation_rates[first], mutation_rates[second])

    return mate


class IGA(Optimizer):
    """Project variant with fitness-dependent crossover and bit-flip rates."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        validate_expression(data)
        cfg = validate_iga_settings(self.config, data.values.shape)
        return _run_genetic_search(
            data,
            seed=seed,
            cfg=cfg,
            algorithm="iga",
            variant="adaptive_ga_v1",
            prepare_mating=partial(_prepare_mating, cfg),
        )
