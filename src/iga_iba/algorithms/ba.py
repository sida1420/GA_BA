"""Binary BA baseline with documented velocity, local-search, and archive rules."""

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from iga_iba.config import validate_ba_settings, validate_nonnegative_number, validate_probability
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, ObjectiveScore, OptimizationResult

from .base import Mask, Optimizer, Population, SearchContext, logistic_masks, seeded_rng

ProposalMutation = Callable[[Mask, np.random.Generator], Mask]
GuidedMutation = Callable[[Mask, Mask, np.random.Generator], Mask]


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
    mutate_proposal: ProposalMutation | None = None,
    mutate_guided: GuidedMutation | None = None,
) -> OptimizationResult:
    """Run the counted bat search with optional IBA operators."""

    context = SearchContext(data, cfg, seeded_rng(seed))
    size = cfg["population_size"]
    length = sum(data.values.shape)
    masks = (
        logistic_masks(size, length, context.rng)
        if cfg.get("initialization") == "logistic"
        else None
    )
    population = context.initialize(masks)
    state = make_bat_state(size, length, loudness_initial=cfg["loudness_initial"])
    context.checkpoint(population)
    total_sweeps = min(cfg["max_generations"], (context.remaining + size - 1) // size)
    if total_sweeps > cfg.get("inertia_horizon", total_sweeps):
        raise ValueError("IBA inertia_horizon is shorter than the reachable sweep count")
    for generation in range(1, total_sweeps + 1):
        bat_step(
            population,
            state,
            context,
            cfg=cfg,
            sweep=generation,
            total_sweeps=total_sweeps,
            inertia_for_sweep=inertia_for_sweep,
            mutate_proposal=mutate_proposal,
            mutate_guided=mutate_guided,
        )
        context.checkpoint(population)
    return context.result(seed=seed, algorithm=algorithm, variant=variant)


@dataclass
class BatState:
    velocities: NDArray[np.float64]
    loudness: NDArray[np.float64]
    pulse_rates: NDArray[np.float64]


@dataclass(frozen=True)
class BatDecision:
    accepted: bool
    valid: bool
    current_gate: bool
    guide_gate: bool
    accepted_improvement: bool
    cost_gain: float
    archive_improved: bool
    guide_changed: bool


def make_bat_state(size: int, length: int, *, loudness_initial: float) -> BatState:
    return BatState(
        np.zeros((size, length), dtype=np.float64),
        np.full(size, loudness_initial, dtype=np.float64),
        np.zeros(size, dtype=np.float64),
    )


def bat_step(
    population: Population,
    state: BatState,
    context: SearchContext,
    *,
    cfg: Mapping[str, object],
    sweep: int,
    total_sweeps: int,
    inertia_for_sweep: Callable[[int, int], float] | None = None,
    mutate_proposal: ProposalMutation | None = None,
    mutate_guided: GuidedMutation | None = None,
    observe: Callable[[BatDecision], None] | None = None,
) -> None:
    """One sequential bat sweep, retaining velocities even when proposals are rejected."""
    positions, scores, rng = population.masks, population.scores, context.rng
    weight = 1.0 if inertia_for_sweep is None else inertia_for_sweep(sweep, total_sweeps)
    mean_loudness = float(state.loudness.mean())
    frozen = cfg.get("guide_update", "immediate") == "end_of_sweep"
    acceptance = cfg.get("acceptance", "current_bat")
    start_mask, start_score = context.best_mask, context.best_score
    if frozen and start_mask is None:
        start_mask = positions[0].copy()
    previous_guide = start_score
    for index in range(len(positions)):
        if not context.remaining:
            break
        archive_before = context.best_score
        guide_score = start_score if frozen else archive_before
        guide_mask = start_mask if frozen else context.best_mask
        guidance = (positions[0] if guide_mask is None else guide_mask).copy()
        frequency = (
            cfg["frequency_min"] + (cfg["frequency_max"] - cfg["frequency_min"]) * rng.random()
        )
        candidate, state.velocities[index] = propose_global(
            positions[index],
            state.velocities[index] if weight == 1.0 else weight * state.velocities[index],
            guidance,
            rng,
            frequency=frequency,
            velocity_limit=cfg["velocity_limit"],
        )
        if cfg["local_search"] == "best_sparse_flip" and rng.random() > state.pulse_rates[index]:
            candidate = propose_local(guidance, rng, mean_loudness=mean_loudness)
        if mutate_guided is not None:
            candidate = mutate_guided(candidate, guidance, rng)
        elif mutate_proposal is not None:
            candidate = mutate_proposal(candidate, rng)
        candidate, score = context.evaluate(candidate)
        current = scores[index]
        threshold = guide_score if guide_score is not None else current
        loudness = float(state.loudness[index])
        gated = acceptance != "valid_replace"
        draw = rng.random() if gated else 1.0
        accepted = (
            accept_candidate(
                threshold if acceptance == "global_best" else current,
                score,
                loudness=loudness,
                draw=draw,
            )
            if gated
            else score.valid
        )
        if accepted:
            positions[index], scores[index] = candidate.copy(), score
        if accepted and gated:
            state.loudness[index], state.pulse_rates[index] = update_acoustics(
                loudness,
                alpha=cfg["alpha"],
                pulse_rate_max=cfg["pulse_rate_max"],
                gamma=cfg["gamma"],
                generation=sweep,
            )
        if observe is not None:
            improves = score.valid and (not current.valid or score.cost < current.cost)
            observe(
                BatDecision(
                    accepted=accepted,
                    valid=score.valid,
                    current_gate=improves and draw < loudness,
                    guide_gate=score.valid
                    and (not threshold.valid or score.cost < threshold.cost)
                    and draw < loudness,
                    accepted_improvement=accepted and improves,
                    cost_gain=current.cost - score.cost if accepted and current.valid else 0.0,
                    archive_improved=archive_before is not context.best_score,
                    guide_changed=previous_guide is not guide_score,
                )
            )
            previous_guide = guide_score
