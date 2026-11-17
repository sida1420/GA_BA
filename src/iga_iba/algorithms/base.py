"""Common optimizer contract for baseline and proposed methods."""

from abc import ABC, abstractmethod
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from time import perf_counter

import numpy as np
from numpy.typing import NDArray

from iga_iba.encoding import decode, repair
from iga_iba.objectives import objective_settings, score_bicluster
from iga_iba.types import ExpressionData, ObjectiveScore, OptimizationResult, ProgressRecord

Mask = NDArray[np.bool_]


def logistic_masks(size: int, length: int, rng: np.random.Generator) -> Iterator[Mask]:
    """Eq. (12), threshold .5, zero burn-in, bounded reseeding of degenerate orbits."""
    coordinates = np.empty(length)
    observed: list[set[float]] = [set() for _ in range(length)]
    for row in range(size):
        for index in range(length):
            value = (
                float(rng.random())
                if row == 0
                else float(4 * coordinates[index] * (1 - coordinates[index]))
            )
            if not 0 < value < 1 or value == 0.5 or value in observed[index]:
                observed[index].clear()
                for _ in range(31 if row == 0 else 32):
                    value = float(rng.random())
                    if 0 < value < 1 and value != 0.5:
                        break
                else:
                    raise ValueError(
                        "Logistic initialization exhausted coordinate reseeding attempts"
                    )
            observed[index].add(value)
            coordinates[index] = value
        yield coordinates >= 0.5


@dataclass
class Population:
    masks: list[Mask]
    scores: list[ObjectiveScore]


class StagnationTracker:
    """Count complete steps since the last significant accumulated improvement."""

    def __init__(self, patience: int):
        if type(patience) is not int or patience < 1:
            raise ValueError("Stagnation patience must be a positive integer")
        self.patience = patience
        self.anchor: float | None = None
        self.stagnant_steps = 0

    def update(self, best_cost: float | None) -> bool:
        if best_cost is None:
            return False
        if self.anchor is None or self.anchor - best_cost > 1e-6 * max(1, abs(self.anchor)):
            self.anchor = best_cost
            self.stagnant_steps = 0
        else:
            self.stagnant_steps += 1
        return self.stagnant_steps >= self.patience


class SearchContext:
    """One counted evaluator, local random stream, and copied best archive per run."""

    def __init__(self, data: ExpressionData, cfg: Mapping[str, object], rng: np.random.Generator):
        self.data = data
        self.cfg = dict(cfg)
        self.rng = rng
        self.started = perf_counter()
        n_genes, n_conditions = data.values.shape
        self.dimensions = {"n_genes": n_genes, "n_conditions": n_conditions}
        self.evaluations = 0
        self._evaluation_limit = cfg["max_evaluations"]
        self.best_mask: Mask | None = None
        self.best_score: ObjectiveScore | None = None
        self.history: list[ProgressRecord] = []

    @property
    def remaining(self) -> int:
        return self._evaluation_limit - self.evaluations

    @contextmanager
    def limit_evaluations(self, end: int):
        """Share the evaluator across phases with a temporary absolute cap."""
        previous = self._evaluation_limit
        if not self.evaluations < end <= previous:
            raise ValueError("Phase must fit inside the remaining evaluation budget")
        self._evaluation_limit = end
        try:
            yield
        finally:
            self._evaluation_limit = previous

    def evaluate(self, mask: Mask) -> tuple[Mask, ObjectiveScore]:
        if self.remaining <= 0:
            raise ValueError("Evaluation budget exhausted")
        candidate = repair(
            mask,
            **self.dimensions,
            min_rows=self.cfg["min_rows"],
            min_columns=self.cfg["min_columns"],
            rng=self.rng,
        )
        bicluster = decode(candidate, **self.dimensions)
        score = score_bicluster(
            self.data,
            bicluster,
            m1=self.cfg["m1"],
            m2=self.cfg["m2"],
            variance_epsilon=self.cfg["variance_epsilon"],
        )
        self.evaluations += 1
        self.offer_best(candidate, score)
        return candidate, score

    def offer_best(self, mask: Mask, score: ObjectiveScore) -> bool:
        """Copy a strict improvement from an already scored candidate."""
        if score.valid and (self.best_score is None or score.cost < self.best_score.cost):
            self.best_mask, self.best_score = mask.copy(), score
            return True
        return False

    def initialize(self, masks: Iterable[Mask] | None = None) -> Population:
        # Draw, repair, and score each row before drawing the next (seeded parity).
        if masks is None:
            masks = (
                self.rng.random(sum(self.data.values.shape)) < 0.5
                for _ in range(self.cfg["population_size"])
            )
        population = Population([], [])
        for mask in masks:
            candidate, score = self.evaluate(mask)
            population.masks.append(candidate)
            population.scores.append(score)
        if len(population.masks) != self.cfg["population_size"]:
            raise ValueError("Initialization must produce population_size masks")
        return population

    def checkpoint(
        self, population: Population, *, phase: int | None = None, cycle: int | None = None
    ) -> None:
        summary = summarize_scores(population.scores, self.best_score)
        if phase is not None:
            summary["phase"] = float(phase)
        if cycle is not None:
            summary["cycle"] = float(cycle)
        self.history.append(
            ProgressRecord(self.evaluations, perf_counter() - self.started, summary)
        )

    def result(
        self, *, seed: int, algorithm: str, variant: str | None = None, **metadata: object
    ) -> OptimizationResult:
        if self.best_mask is None:
            raise ValueError("no valid bicluster found within the evaluation budget")
        return OptimizationResult(
            [decode(self.best_mask, **self.dimensions)],
            self.history,
            {
                "algorithm": algorithm,
                **({"variant": variant} if variant is not None else {}),
                "seed": seed,
                "objective": objective_settings(self.cfg),
                "settings": self.cfg,
                "best_score": asdict(self.best_score),
                "evaluations": self.evaluations,
                "elapsed_seconds": perf_counter() - self.started,
                "stop_reason": "max_evaluations" if not self.remaining else "max_generations",
                **metadata,
            },
        )


def seeded_rng(seed: int) -> np.random.Generator:
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("Seed must be a nonnegative integer")
    return np.random.default_rng(seed)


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
