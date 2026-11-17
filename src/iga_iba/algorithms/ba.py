"""Binary BA and the shared sweep used by IBA and the hybrids."""

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from iga_iba.config import (
    validate_ba_settings,
    validate_inertia_bounds,
    validate_nonnegative_number,
    validate_probability,
)
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, ObjectiveScore, OptimizationResult

from .base import (
    Mask,
    Optimizer,
    Population,
    SearchContext,
    StagnationTracker,
    logistic_masks,
    seeded_rng,
)
from .iga import bit_flip_mutation


def _validate_mask(mask: NDArray[np.bool_]) -> None:
    if not isinstance(mask, np.ndarray) or mask.ndim != 1 or mask.dtype != bool or not mask.size:
        raise ValueError("BA position must be a nonempty Boolean vector")


def _validate_velocity(velocity: NDArray[np.float64]) -> None:
    if (
        not isinstance(velocity, np.ndarray)
        or velocity.dtype.kind != "f"
        or not np.isfinite(velocity).all()
    ):
        raise ValueError("BA velocity must contain finite floating-point values")


def transfer_probability(velocity: NDArray[np.float64]) -> NDArray[np.float64]:
    """Convert each velocity to a bit flip probability using its magnitude.

    Zero velocity gives zero chance of flipping. Larger magnitudes push the
    probability toward one. ``arctan2`` avoids multiplying large velocities
    by a constant before computing the same arctangent.
    """
    _validate_velocity(velocity)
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
    """Build a global proposal and return it with the updated velocity.

    The caller applies inertia to the previous velocity. Add the signed
    difference between current and guide bits, scaled by frequency, then
    clip the velocity. Use it to sample which current bits to flip.
    """
    _validate_mask(mask)
    _validate_mask(best)
    _validate_velocity(velocity)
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
    """Sample a nearby mask by flipping guide bits independently.

    Each bit flips with probability ``mean_loudness / mask_length``, so the
    expected number of edits is the mean loudness. Zero flips is possible.
    """
    _validate_mask(best)
    mean_loudness = validate_probability(mean_loudness)
    return best ^ (rng.random(best.size) < mean_loudness / best.size)


def accept_candidate(
    current: ObjectiveScore, candidate: ObjectiveScore, *, loudness: float, draw: float
) -> bool:
    """Accept a valid improvement when the random draw is below loudness.

    The caller supplies the current bat or the saved guide as the reference.
    Any valid score improves an invalid reference. Equal costs do not pass.
    """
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
    """Return the new loudness and pulse rate after gated acceptance.

    Loudness is multiplied by ``alpha``. Pulse rate follows the one-based
    sweep number and approaches ``pulse_rate_max`` at a rate set by ``gamma``.
    """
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


def _validate_sweep(sweep: int, total_sweeps: int) -> None:
    if type(sweep) is not int or type(total_sweeps) is not int or not 1 <= sweep <= total_sweeps:
        raise ValueError("IBA sweep must be between one and the total number of sweeps")


def inertia_weight(
    sweep: int, total_sweeps: int, *, inertia_max: float, inertia_min: float
) -> float:
    """Decay the velocity multiplier from ``inertia_max`` to ``inertia_min``.

    Normalize the arctangent so the first and last reachable sweeps hit the
    requested bounds. A one-sweep search uses the initial weight.
    """
    _validate_sweep(sweep, total_sweeps)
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
    """Evaluate the paper's Eq. (2) using a one-based sweep number.

    The unnormalized arctangent uses both named parameters to set the scale.
    It can produce a weight below ``inertia_min`` near the end.
    """
    _validate_sweep(sweep, total_sweeps)
    lower, upper = validate_inertia_bounds(inertia_min, inertia_max)
    return upper - (upper - lower) * math.atan(4 * (sweep / total_sweeps))


def _sweep_inertia(cfg: Mapping[str, object], sweep: int, total_sweeps: int) -> float:
    """Pick the velocity multiplier and the time scale for this sweep."""
    schedule = cfg.get("inertia_schedule", "fixed")
    if schedule == "fixed":
        return 1.0
    if schedule == "paper_arctan":
        formula = paper_inertia_weight
        default_horizon = cfg["max_generations"]
    else:
        formula = inertia_weight
        default_horizon = total_sweeps
    # An explicit horizon stays fixed when the hybrid changes bat work.
    horizon = cfg.get("inertia_horizon", default_horizon)
    return formula(sweep, horizon, inertia_min=cfg["inertia_min"], inertia_max=cfg["inertia_max"])


def best_guided_mutation(
    mask: Mask, best: Mask, rng: np.random.Generator, *, probability: float
) -> Mask:
    """Build a mask using the guide as the default at each coordinate.

    For each bit selected by the mutation draw, use the opposite of the
    proposal bit. This is Eq. (4)'s guide-based rule, so a probability of
    zero copies the guide rather than leaving the proposal intact.
    """
    probability = validate_probability(probability)
    return np.where(rng.random(mask.shape) < probability, ~mask, best)


class BA(Optimizer):
    """Project baseline binary_v_atan_v1, with an independent best-evaluated archive.

    Current positions change only after strict improvement and the loudness gate.
    Velocities persist after rejection; acoustic state changes only on acceptance.
    """

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        """Validate input and run the baseline binary bat search.

        The shared loop uses a fixed velocity multiplier for BA. Each sweep
        proposes and scores candidates, then tests which bats can move.
        The result is the lowest valid cost evaluated during the run.
        """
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
) -> OptimizationResult:
    """Initialize the bats and run successive sweeps under the configured limits.

    Count the sweeps reachable after initialization, including a partial
    last sweep. The bounded inertia schedule uses that count by default.
    Record each sweep at its actual evaluation count. Only a full sweep
    can advance the stagnation tracker.
    """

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
    tracker = (
        StagnationTracker(cfg["stagnation_patience"]) if "stagnation_patience" in cfg else None
    )
    if tracker is not None:
        tracker.update(None if context.best_score is None else context.best_score.cost)
    total_sweeps = min(cfg["max_generations"], (context.remaining + size - 1) // size)
    if total_sweeps > cfg.get("inertia_horizon", total_sweeps):
        raise ValueError("IBA inertia_horizon is shorter than the reachable sweep count")
    for sweep in range(1, total_sweeps + 1):
        before = context.evaluations
        bat_step(
            population,
            state,
            context,
            cfg=cfg,
            sweep=sweep,
            total_sweeps=total_sweeps,
        )
        context.checkpoint(population)
        if (
            tracker is not None
            and context.evaluations - before == size
            and context.remaining
            and tracker.update(None if context.best_score is None else context.best_score.cost)
        ):
            return context.result(
                seed=seed, algorithm=algorithm, variant=variant, stop_reason="stagnation"
            )
    return context.result(seed=seed, algorithm=algorithm, variant=variant)


@dataclass
class BatState:
    """Store one velocity vector, loudness, and pulse rate per bat slot."""

    velocities: NDArray[np.float64]
    loudness: NDArray[np.float64]
    pulse_rates: NDArray[np.float64]


@dataclass(frozen=True)
class BatDecision:
    """Optional diagnostic record for a proposal's acceptance and archive effects."""

    accepted: bool
    valid: bool
    current_gate: bool
    guide_gate: bool
    accepted_improvement: bool
    cost_gain: float
    archive_improved: bool
    guide_changed: bool


def make_bat_state(size: int, length: int, *, loudness_initial: float) -> BatState:
    """Give each initial bat zero velocity and pulse rate and the same loudness."""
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
    observe: Callable[[BatDecision], None] | None = None,
) -> None:
    """Advance the bats in order, scoring at most one proposal per slot.

    For each bat, form a global move, optionally choose a local move, apply
    mutation, and send the resulting mask to the shared evaluator. Update
    velocity even if the proposal is rejected. A valid proposal can improve
    the archive before the separate acceptance test updates the bat's slot.
    Stop early if the evaluator has no room for the next proposal.
    """
    positions, scores, rng = population.masks, population.scores, context.rng
    weight = _sweep_inertia(cfg, sweep, total_sweeps)
    mutation_rate = cfg.get("mutation_probability", 0.0)
    guided_mutation = cfg.get("bat_mutation") == "best_guided_flip"
    mean_loudness = float(state.loudness.mean())
    frozen = cfg.get("guide_update", "immediate") == "end_of_sweep"
    acceptance = cfg.get("acceptance", "current_bat")
    gated = acceptance != "valid_replace"
    start_mask, start_score = context.best_mask, context.best_score
    if frozen and start_mask is None:
        start_mask = positions[0].copy()
    previous_guide = start_score
    for index in range(len(positions)):
        if not context.remaining:
            break
        # Save the guide before scoring because this proposal may replace it.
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
        # A local move replaces the proposed position while retaining the new velocity.
        if cfg["local_search"] == "best_sparse_flip" and rng.random() > state.pulse_rates[index]:
            candidate = propose_local(guidance, rng, mean_loudness=mean_loudness)
        if guided_mutation:
            candidate = best_guided_mutation(candidate, guidance, rng, probability=mutation_rate)
        elif mutation_rate > 0:
            candidate = bit_flip_mutation(candidate, rng, probability=mutation_rate)
        candidate, score = context.evaluate(candidate)
        # Acceptance uses the old slot score or pre-evaluation guide, depending on policy.
        current = scores[index]
        threshold = guide_score if guide_score is not None else current
        loudness = float(state.loudness[index])
        accepted = score.valid
        draw = 1.0
        if gated:
            draw = rng.random()
            accepted = accept_candidate(
                threshold if acceptance == "global_best" else current,
                score,
                loudness=loudness,
                draw=draw,
            )
        if accepted:
            positions[index], scores[index] = candidate.copy(), score
            if gated:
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
