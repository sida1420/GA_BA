"""Simple GA: tournaments, one-point crossover, bit flips and one elite."""

from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict
from time import perf_counter

import numpy as np
from numpy.typing import NDArray

from iga_iba.config import validate_ga_settings, validate_probability
from iga_iba.data import validate_expression
from iga_iba.encoding import decode, repair
from iga_iba.objectives import objective_settings, score_bicluster
from iga_iba.types import ExpressionData, ObjectiveScore, OptimizationResult, ProgressRecord

from .base import Optimizer, summarize_scores

Mask = NDArray[np.bool_]
Mating = Callable[[], tuple[tuple[Mask, Mask], tuple[float, float]]]
PrepareMating = Callable[[Sequence[Mask], Sequence[float | None], np.random.Generator], Mating]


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
    variant: str | None = None,
) -> OptimizationResult:
    """Run the counted genetic search with the caller's mating policy."""
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("Seed must be a nonnegative integer")
    rng = np.random.default_rng(seed)
    started = perf_counter()
    n_genes, n_conditions = data.values.shape
    population_size, evaluation_budget = cfg["population_size"], cfg["max_evaluations"]
    elite_count = cfg["elite_count"]
    chromosome_length = n_genes + n_conditions
    dimensions = {"n_genes": n_genes, "n_conditions": n_conditions}
    minima = {"min_rows": cfg["min_rows"], "min_columns": cfg["min_columns"]}
    weights = {key: cfg[key] for key in ("m1", "m2", "variance_epsilon")}
    evaluations = 0
    champion: NDArray[np.bool_] | None = None
    champion_score: ObjectiveScore | None = None
    history: list[ProgressRecord] = []

    def evaluate(mask: NDArray[np.bool_]) -> tuple[NDArray[np.bool_], ObjectiveScore]:
        nonlocal evaluations, champion, champion_score
        candidate = repair(mask, **dimensions, **minima, rng=rng)
        score = score_bicluster(data, decode(candidate, **dimensions), **weights)
        evaluations += 1
        if score.valid and (champion_score is None or score.cost < champion_score.cost):
            champion, champion_score = candidate.copy(), score
        return candidate, score

    def checkpoint(scores: list[ObjectiveScore]) -> None:
        history.append(
            ProgressRecord(
                evaluations, perf_counter() - started, summarize_scores(scores, champion_score)
            )
        )

    population: list[NDArray[np.bool_]] = []
    scores: list[ObjectiveScore] = []
    for _ in range(population_size):
        candidate, score = evaluate(rng.random(chromosome_length) < 0.5)
        population.append(candidate)
        scores.append(score)
    checkpoint(scores)
    for _ in range(cfg["max_generations"]):
        if evaluations >= evaluation_budget:
            break
        costs = [s.cost for s in scores]
        order = sorted(
            range(population_size), key=lambda i: (np.inf if costs[i] is None else costs[i], i)
        )
        elites = order[:elite_count]
        offspring = [population[index].copy() for index in elites]
        new_scores = [scores[index] for index in elites]
        mate = prepare_mating(population, costs, rng)
        while len(offspring) < population_size and evaluations < evaluation_budget:
            children, rates = mate()
            for child, rate in zip(children, rates, strict=True):
                if len(offspring) == population_size or evaluations == evaluation_budget:
                    break
                child = bit_flip_mutation(child, rng, probability=rate)
                child, score = evaluate(child)
                offspring.append(child)
                new_scores.append(score)
        for index in order[: population_size - len(offspring)]:
            offspring.append(population[index].copy())
            new_scores.append(scores[index])
        population, scores = offspring, new_scores
        checkpoint(scores)
    if champion is None:
        raise ValueError("no valid bicluster found within the evaluation budget")
    return OptimizationResult(
        [decode(champion, **dimensions)],
        history,
        {
            "algorithm": algorithm,
            **({"variant": variant} if variant is not None else {}),
            "seed": seed,
            "objective": objective_settings(cfg),
            "settings": cfg,
            "best_score": asdict(champion_score),
            "evaluations": evaluations,
            "elapsed_seconds": perf_counter() - started,
            "stop_reason": "max_evaluations"
            if evaluations >= evaluation_budget
            else "max_generations",
        },
    )
