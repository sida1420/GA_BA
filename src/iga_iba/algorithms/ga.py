"""Simple GA: tournaments, one-point crossover, bit flips and one elite."""

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from iga_iba.config import validate_ga_settings, validate_probability
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, OptimizationResult

from .base import Mask, Optimizer, Population, SearchContext, logistic_masks, seeded_rng

Mating = Callable[[], tuple[tuple[Mask, Mask], tuple[float, float]]]
PrepareMating = Callable[[Sequence[Mask], Sequence[float | None], np.random.Generator], Mating]
ChildMutation = Callable[[Mask, np.random.Generator, float], Mask]


def tournament_select(costs: Sequence[float | None], rng: np.random.Generator, *, size: int) -> int:
    if isinstance(size, bool) or not isinstance(size, int) or not 2 <= size <= len(costs):
        raise ValueError("Tournament size must be between two and population size")
    competitors = rng.choice(len(costs), size=size, replace=False)
    return int(min(competitors, key=lambda i: (np.inf if costs[i] is None else costs[i], i)))


def one_point_crossover(
    a: NDArray[np.bool_], b: NDArray[np.bool_], rng: np.random.Generator, *, probability: float
) -> tuple[NDArray[np.bool_], NDArray[np.bool_]]:
    probability = validate_probability(probability)
    if a.ndim != 1 or a.shape != b.shape or len(a) < 2 or a.dtype != bool or b.dtype != bool:
        raise ValueError("Crossover requires equally sized Boolean vectors")
    left, right = a.copy(), b.copy()
    if rng.random() < probability:
        cut = rng.integers(1, len(a))
        left[cut:], right[cut:] = b[cut:], a[cut:]
    return left, right


def bit_flip_mutation(
    mask: NDArray[np.bool_], rng: np.random.Generator, *, probability: float
) -> NDArray[np.bool_]:
    probability = validate_probability(probability)
    return mask ^ (rng.random(mask.shape) < probability)


class GA(Optimizer):
    """Fixed-operator baseline returning one best bicluster and counted history."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        validate_expression(data)
        cfg = validate_ga_settings(self.config, data.values.shape)

        def prepare_mating(
            population: Sequence[Mask], costs: Sequence[float | None], rng: np.random.Generator
        ) -> Mating:
            def mate() -> tuple[tuple[Mask, Mask], tuple[float, float]]:
                parents = [
                    population[tournament_select(costs, rng, size=cfg["tournament_size"])]
                    for _ in range(2)
                ]
                children = one_point_crossover(
                    *parents, rng, probability=cfg["crossover_probability"]
                )
                rate = cfg["mutation_probability"]
                return children, (rate, rate)

            return mate

        return _run_genetic_search(
            data, seed=seed, cfg=cfg, algorithm="ga", prepare_mating=prepare_mating
        )


def _run_genetic_search(
    data: ExpressionData,
    *,
    seed: int,
    cfg: Mapping[str, object],
    algorithm: str,
    prepare_mating: PrepareMating,
    mutate_child: ChildMutation | None = None,
    variant: str | None = None,
) -> OptimizationResult:
    """Run the counted genetic search with the caller's mating policy."""
    context = SearchContext(data, cfg, seeded_rng(seed))
    masks = (
        logistic_masks(cfg["population_size"], sum(data.values.shape), context.rng)
        if cfg.get("initialization") == "logistic"
        else None
    )
    population = context.initialize(masks)
    context.checkpoint(population)
    for _ in range(cfg["max_generations"]):
        if not context.remaining:
            break
        population = genetic_step(
            population,
            context,
            elite_count=cfg["elite_count"],
            prepare_mating=prepare_mating,
            mutate_child=mutate_child,
        ).population
        context.checkpoint(population)
    return context.result(seed=seed, algorithm=algorithm, variant=variant)


@dataclass
class GeneticStepResult:
    population: Population
    source_indices: tuple[int | None, ...]


def genetic_step(
    population: Population,
    context: SearchContext,
    *,
    elite_count: int,
    prepare_mating: PrepareMating,
    mutate_child: ChildMutation | None = None,
) -> GeneticStepResult:
    """One generation, with saved-score survivors and provenance for state handoff."""
    masks, scores, rng = population.masks, population.scores, context.rng
    size = len(masks)
    costs = [s.cost for s in scores]
    order = sorted(range(size), key=lambda i: (np.inf if costs[i] is None else costs[i], i))
    elites = order[:elite_count]
    offspring = [masks[i].copy() for i in elites]
    new_scores = [scores[i] for i in elites]
    sources: list[int | None] = list(elites)
    mate = prepare_mating(masks, costs, rng)
    while len(offspring) < size and context.remaining:
        children, rates = mate()
        for child, rate in zip(children, rates, strict=True):
            if len(offspring) == size or not context.remaining:
                break
            child = (
                bit_flip_mutation(child, rng, probability=rate)
                if mutate_child is None
                else mutate_child(child, rng, rate)
            )
            child, score = context.evaluate(child)
            offspring.append(child)
            new_scores.append(score)
            sources.append(None)
    for index in order[: size - len(offspring)]:
        offspring.append(masks[index].copy())
        new_scores.append(scores[index])
        sources.append(index)
    return GeneticStepResult(Population(offspring, new_scores), tuple(sources))
