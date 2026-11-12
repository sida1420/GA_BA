"""Binary BA baseline with documented velocity, local-search, and archive rules."""

import math
from collections.abc import Callable, Mapping
from dataclasses import asdict
from time import perf_counter

import numpy as np
from numpy.typing import NDArray

from iga_iba.config import validate_ba_settings, validate_nonnegative_number, validate_probability
from iga_iba.data import validate_expression
from iga_iba.encoding import decode, repair
from iga_iba.objectives import objective_settings, score_bicluster
from iga_iba.types import ExpressionData, ObjectiveScore, OptimizationResult, ProgressRecord

from .base import Optimizer, summarize_scores


def _validate_mask(mask: NDArray[np.bool_]) -> None:
    if not isinstance(mask, np.ndarray) or mask.ndim != 1 or mask.dtype != bool or not mask.size:
        raise ValueError("BA position must be a nonempty Boolean vector")


def transfer_probability(velocity: NDArray[np.float64]) -> NDArray[np.float64]:
    """V-shaped arctangent transfer, evaluated without multiplying huge velocities."""
    if (
        not isinstance(velocity, np.ndarray)
        or velocity.dtype.kind != "f"
        or not np.isfinite(velocity).all()
    ):
        raise ValueError("BA velocity must contain finite floating-point values")
    return (2 / np.pi) * np.abs(np.arctan2(velocity, 2 / np.pi))


def propose_global(
    mask: NDArray[np.bool_],
    velocity: NDArray[np.float64],
    best: NDArray[np.bool_],
    rng: np.random.Generator,
    *,
    frequency: float,
    velocity_limit: float,
) -> tuple[NDArray[np.bool_], NDArray[np.float64]]:
    _validate_mask(mask)
    _validate_mask(best)
    transfer_probability(velocity)
    if mask.shape != best.shape or velocity.shape != mask.shape:
        raise ValueError("BA mask, velocity and best shapes must match")
    frequency = validate_nonnegative_number(frequency, name="BA frequency")
    velocity_limit = validate_nonnegative_number(
        velocity_limit, name="BA velocity_limit", positive=True
    )
    try:
        with np.errstate(over="raise", invalid="raise"):
            updated = velocity + (mask.astype(float) - best.astype(float)) * frequency
    except FloatingPointError as error:
        raise ValueError("Non-finite BA velocity update") from error
    updated = np.clip(updated, -velocity_limit, velocity_limit)
    candidate = mask ^ (rng.random(mask.size) < transfer_probability(updated))
    return candidate, updated


def propose_local(
    best: NDArray[np.bool_], rng: np.random.Generator, *, mean_loudness: float
) -> NDArray[np.bool_]:
    """Sparse binary neighborhood replacing the continuous BA local random walk."""
    _validate_mask(best)
    mean_loudness = validate_probability(mean_loudness)
    return best ^ (rng.random(best.size) < mean_loudness / best.size)


def accept_candidate(
    current: ObjectiveScore, candidate: ObjectiveScore, *, loudness: float, draw: float
) -> bool:
    loudness, draw = validate_probability(loudness), validate_probability(draw)
    for evaluated in (current, candidate):
        if evaluated.valid:
            validate_nonnegative_number(evaluated.cost, name="BA valid objective cost")
    return bool(
        candidate.valid and (not current.valid or candidate.cost < current.cost) and draw < loudness
    )


def update_acoustics(
    loudness: float, *, alpha: float, pulse_rate_max: float, gamma: float, generation: int
) -> tuple[float, float]:
    loudness = validate_probability(loudness)
    alpha, pulse_rate_max = validate_probability(alpha), validate_probability(pulse_rate_max)
    gamma = validate_nonnegative_number(gamma, name="BA gamma", positive=True)
    if alpha == 0 or pulse_rate_max == 0:
        raise ValueError("BA alpha and pulse_rate_max must be positive")
    if isinstance(generation, bool) or not isinstance(generation, int) or generation < 1:
        raise ValueError("BA generation must be a positive integer")
    # Clamp the exact product before conversion, even when generation exceeds float range.
    numerator, denominator = gamma.as_integer_ratio()
    exponent = min(numerator * generation, 745 * denominator) / denominator
    return loudness * alpha, pulse_rate_max * -math.expm1(-exponent)


class BA(Optimizer):
    """Project baseline binary_v_atan_v1, with an independent best-evaluated archive.

    Current positions change only after strict improvement and the loudness gate.
    Velocities persist after rejection; acoustic state changes only on acceptance.
    """

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        validate_expression(data)
        cfg = validate_ba_settings(self.config, data.values.shape)
        return _run_bat_search(data, seed=seed, cfg=cfg, algorithm="ba", variant="binary_v_atan_v1")


def _run_bat_search(
    data: ExpressionData,
    *,
    seed: int,
    cfg: Mapping[str, object],
    algorithm: str,
    variant: str,
    inertia_for_sweep: Callable[[int, int], float] | None = None,
    mutate_proposal: Callable[[NDArray[np.bool_], np.random.Generator], NDArray[np.bool_]]
    | None = None,
) -> OptimizationResult:
    """Run the counted bat search with optional IBA operators."""

    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("Seed must be a nonnegative integer")
    rng = np.random.default_rng(seed)
    started = perf_counter()
    n_genes, n_conditions = data.values.shape
    population_size, evaluation_budget = cfg["population_size"], cfg["max_evaluations"]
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

    positions: list[NDArray[np.bool_]] = []
    scores: list[ObjectiveScore] = []
    for _ in range(population_size):
        mask, score = evaluate(rng.random(chromosome_length) < 0.5)
        positions.append(mask)
        scores.append(score)
    velocities = np.zeros((population_size, chromosome_length), dtype=np.float64)
    loudness = np.full(population_size, cfg["loudness_initial"], dtype=np.float64)
    pulse_rates = np.zeros(population_size, dtype=np.float64)
    checkpoint(scores)
    remaining = evaluation_budget - population_size
    total_sweeps = min(cfg["max_generations"], (remaining + population_size - 1) // population_size)
    for generation in range(1, total_sweeps + 1):
        weight = 1.0 if inertia_for_sweep is None else inertia_for_sweep(generation, total_sweeps)
        mean_loudness = float(loudness.mean())
        for index in range(population_size):
            if evaluations >= evaluation_budget:
                break
            guidance = (champion if champion is not None else positions[0]).copy()
            frequency = (
                cfg["frequency_min"] + (cfg["frequency_max"] - cfg["frequency_min"]) * rng.random()
            )
            candidate, velocities[index] = propose_global(
                positions[index],
                velocities[index] if weight == 1.0 else weight * velocities[index],
                guidance,
                rng,
                frequency=frequency,
                velocity_limit=cfg["velocity_limit"],
            )
            if rng.random() > pulse_rates[index]:
                candidate = propose_local(guidance, rng, mean_loudness=mean_loudness)
            if mutate_proposal is not None:
                candidate = mutate_proposal(candidate, rng)
            candidate, score = evaluate(candidate)
            draw = rng.random()
            if accept_candidate(scores[index], score, loudness=float(loudness[index]), draw=draw):
                positions[index], scores[index] = candidate.copy(), score
                loudness[index], pulse_rates[index] = update_acoustics(
                    float(loudness[index]),
                    alpha=cfg["alpha"],
                    pulse_rate_max=cfg["pulse_rate_max"],
                    gamma=cfg["gamma"],
                    generation=generation,
                )
        checkpoint(scores)
    if champion is None:
        raise ValueError("no valid bicluster found within the evaluation budget")
    return OptimizationResult(
        [decode(champion, **dimensions)],
        history,
        {
            "algorithm": algorithm,
            "variant": variant,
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
