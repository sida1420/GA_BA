"""Shared genetic search and IGA's fitness-dependent operators."""

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from statistics import fmean

import numpy as np

from iga_iba.config import validate_iga_settings, validate_probability
from iga_iba.data import validate_expression
from iga_iba.encoding import repair
from iga_iba.types import ExpressionData, OptimizationResult

from .base import (
    Mask,
    Optimizer,
    Population,
    SearchContext,
    StagnationTracker,
    logistic_masks,
    seeded_rng,
)

Mating = Callable[[], tuple[tuple[Mask, Mask], tuple[float, float]]]


def tournament_select(costs: Sequence[float | None], rng: np.random.Generator, *, size: int) -> int:
    if isinstance(size, bool) or not isinstance(size, int) or not 2 <= size <= len(costs):
        raise ValueError("Tournament size must be between two and population size")
    competitors = rng.choice(len(costs), size=size, replace=False)
    return int(min(competitors, key=lambda i: (np.inf if costs[i] is None else costs[i], i)))


def one_point_crossover(
    a: Mask, b: Mask, rng: np.random.Generator, *, probability: float
) -> tuple[Mask, Mask]:
    probability = validate_probability(probability)
    if a.ndim != 1 or a.shape != b.shape or len(a) < 2 or a.dtype != bool or b.dtype != bool:
        raise ValueError("Crossover requires equally sized Boolean vectors")
    left, right = a.copy(), b.copy()
    if rng.random() < probability:
        cut = rng.integers(1, len(a))
        left[cut:], right[cut:] = b[cut:], a[cut:]
    return left, right


def bit_flip_mutation(mask: Mask, rng: np.random.Generator, *, probability: float) -> Mask:
    probability = validate_probability(probability)
    return mask ^ (rng.random(mask.shape) < probability)


def population_utilities(
    costs: Sequence[float | None],
    *,
    mapping: str = "linear",
) -> tuple[tuple[float | None, ...], float | None]:
    """Normalize valid costs to higher-is-better utilities, leaving invalid costs absent."""
    valid = [cost for cost in costs if cost is not None]
    if not valid:
        return (None,) * len(costs), None
    best = min(valid)
    if mapping == "inverse_cost":
        # Eq. (6), C=0, divided by f_max. Scale cancels in Eqs. (10)–(11).
        utilities = tuple((1 + best) / (1 + cost) if cost is not None else None for cost in costs)
    elif mapping == "linear":
        worst = max(valid)
        if worst == best:
            return tuple(1.0 if cost is not None else None for cost in costs), 1.0
        spread = worst - best
        utilities = tuple((worst - cost) / spread if cost is not None else None for cost in costs)
    else:
        raise ValueError("Unsupported fitness mapping")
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
    archive: tuple[Mask, float] | None = None,
    observe_mating: Callable[[str], None] | None = None,
) -> Mating:
    adaptive_crossover = cfg.get("adaptive_crossover", False)
    adaptive_mutation = cfg.get("adaptive_mutation", False)
    roulette = cfg.get("selection", "tournament") == "roulette"
    fitness_mapping = cfg.get("fitness_mapping", "linear")
    roulette_offset = 1.0 if fitness_mapping == "linear" else 0.0
    crossover = two_point_crossover if cfg.get("crossover") == "two_point" else one_point_crossover
    cross_base, mutation_base = cfg["crossover_probability"], cfg["mutation_probability"]
    fitness_costs = costs if archive is None else [*costs, archive[1]]
    utilities, mean = (
        population_utilities(fitness_costs, mapping=fitness_mapping)
        if adaptive_crossover or adaptive_mutation or roulette or archive is not None
        else ((), None)
    )
    if adaptive_crossover:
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
        mutation_rates = (mutation_base,) * len(fitness_costs)

    if archive is not None:
        return _prepare_archive_mating(
            archive[0],
            population,
            utilities,
            rng,
            offset=roulette_offset,
            mutation_rates=mutation_rates,
            mutation_base=mutation_base,
            crossover=crossover,
            observe=observe_mating,
        )

    def select_parent() -> int:
        if roulette:
            return roulette_select(utilities, rng, offset=roulette_offset)
        return tournament_select(costs, rng, size=cfg["tournament_size"])

    def mate() -> tuple[tuple[Mask, Mask], tuple[float, float]]:
        if observe_mating is not None:
            observe_mating("population_fallback")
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


def _prepare_archive_mating(
    anchor,
    population,
    utilities,
    rng,
    *,
    offset,
    mutation_rates,
    mutation_base,
    crossover,
    observe,
) -> Mating:
    donors = [
        index
        for index, mask in enumerate(population)
        if utilities[index] is not None
        and offset + utilities[index] > 0
        and not np.array_equal(mask, anchor)
    ]
    donor_utilities = [utilities[index] for index in donors]

    def mate():
        if not donors:
            if observe is not None:
                observe("mutation_only")
            return (anchor.copy(), anchor.copy()), (mutation_base, mutation_base)
        index = donors[roulette_select(donor_utilities, rng, offset=offset)]
        donor = population[index]
        first, second = crossover(anchor, donor, rng, probability=1.0)
        # Interior cuts can miss all distinguishing coordinates, including endpoints.
        if np.array_equal(first, anchor):
            position = rng.choice(np.flatnonzero(anchor != donor))
            first[position], second[position] = donor[position], anchor[position]
        if observe is not None:
            observe("recombined")
        return (first, second), (mutation_rates[-1], mutation_rates[index])

    return mate


def support_edit(
    mask: Mask,
    rng: np.random.Generator,
    *,
    n_genes: int,
    n_conditions: int,
    min_rows: int,
    min_columns: int,
) -> Mask:
    """Repair first, then flip one eligible bit in an equally sampled segment."""
    child = repair(
        mask,
        n_genes=n_genes,
        n_conditions=n_conditions,
        min_rows=min_rows,
        min_columns=min_columns,
        rng=rng,
    )
    segments = ((child[:n_genes], min_rows), (child[n_genes:], min_columns))
    first = rng.integers(2)
    for index in (first, 1 - first):
        segment, minimum = segments[index]
        eligible = np.arange(len(segment)) if segment.sum() > minimum else np.flatnonzero(~segment)
        if eligible.size:
            position = rng.choice(eligible)
            segment[position] = not segment[position]
            break
    return child


def permutation_mutation(
    mask: Mask, rng: np.random.Generator, probability: float, *, kind: str = "swap_insertion"
) -> Mask:
    """Fig. 3: gate once per offspring, then swap or move one bit to a new index."""
    probability = validate_probability(probability)
    if kind not in ("swap", "insertion", "swap_insertion"):
        raise ValueError("Unsupported permutation mutation")
    if mask.ndim != 1 or mask.dtype != bool or mask.size < 2:
        raise ValueError("Permutation mutation requires a Boolean vector of length at least two")
    child = mask.copy()
    if rng.random() < probability:
        if kind == "swap_insertion":
            kind = "swap" if rng.random() < 0.5 else "insertion"
        first, second = rng.choice(mask.size, size=2, replace=False)
        if kind == "swap":
            child[first], child[second] = mask[second], mask[first]
        else:
            child = np.insert(np.delete(child, first), second, mask[first])
    return child


@dataclass
class GeneticStepResult:
    population: Population
    source_indices: tuple[int | None, ...]


def genetic_step(
    population: Population,
    context: SearchContext,
    *,
    cfg: Mapping[str, object],
    archive: tuple[Mask, float] | None = None,
    observe_mating: Callable[[str], None] | None = None,
) -> GeneticStepResult:
    """Score only admitted children and retain the old slots of copied survivors."""
    masks, scores, rng = population.masks, population.scores, context.rng
    size = len(masks)
    costs = [score.cost for score in scores]
    order = sorted(range(size), key=lambda i: (np.inf if costs[i] is None else costs[i], i))
    elites = order[: cfg["elite_count"]]
    offspring = [masks[i].copy() for i in elites]
    new_scores = [scores[i] for i in elites]
    sources: list[int | None] = list(elites)
    mate = _prepare_mating(cfg, masks, costs, rng, archive=archive, observe_mating=observe_mating)
    admitted = min(size - len(elites), context.remaining)
    mutation = cfg.get("mutation", "bit_flip")
    edit_probability = cfg.get("support_edit_probability", 0.0)
    for pair_start in range(0, admitted, 2):
        children, rates = mate()
        slots_left = admitted - pair_start
        for child, rate in zip(children[:slots_left], rates[:slots_left], strict=True):
            if edit_probability > 0 and rng.random() < edit_probability:
                child = support_edit(
                    child,
                    rng,
                    **context.dimensions,
                    min_rows=cfg["min_rows"],
                    min_columns=cfg["min_columns"],
                )
            elif mutation == "bit_flip":
                child = bit_flip_mutation(child, rng, probability=rate)
            else:
                child = permutation_mutation(child, rng, rate, kind=mutation)
            child, score = context.evaluate(child)
            offspring.append(child)
            new_scores.append(score)
            sources.append(None)
    for index in order[: size - len(offspring)]:
        offspring.append(masks[index].copy())
        new_scores.append(scores[index])
        sources.append(index)
    return GeneticStepResult(Population(offspring, new_scores), tuple(sources))


def _run_genetic_search(
    data: ExpressionData,
    *,
    seed: int,
    cfg: Mapping[str, object],
    algorithm: str,
    variant: str | None = None,
) -> OptimizationResult:
    """Run the counted genetic search through its configured stopping rules."""
    context = SearchContext(data, cfg, seeded_rng(seed))
    masks = (
        logistic_masks(cfg["population_size"], sum(data.values.shape), context.rng)
        if cfg.get("initialization") == "logistic"
        else None
    )
    population = context.initialize(masks)
    context.checkpoint(population)
    tracker = (
        StagnationTracker(cfg["stagnation_patience"]) if "stagnation_patience" in cfg else None
    )
    if tracker is not None:
        tracker.update(None if context.best_score is None else context.best_score.cost)
    generation_size = len(population.masks) - cfg["elite_count"]
    for _ in range(cfg["max_generations"]):
        if not context.remaining:
            break
        before = context.evaluations
        population = genetic_step(population, context, cfg=cfg).population
        context.checkpoint(population)
        if (
            tracker is not None
            and context.evaluations - before == generation_size
            and context.remaining
            and tracker.update(None if context.best_score is None else context.best_score.cost)
        ):
            return context.result(
                seed=seed, algorithm=algorithm, variant=variant, stop_reason="stagnation"
            )
    return context.result(seed=seed, algorithm=algorithm, variant=variant)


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
        )
