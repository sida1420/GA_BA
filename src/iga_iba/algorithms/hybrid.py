"""Shared-population IBA→IGA flow following Wu et al. (2025), Fig. 8.

Bat state inheritance, tied-fitness fallback, and evaluation accounting are
explicit project choices because the paper does not supply executable details.
"""

from collections.abc import Iterator
from functools import partial

import numpy as np

from iga_iba.config import validate_hybrid_settings, validate_probability
from iga_iba.data import validate_expression
from iga_iba.types import ExpressionData, OptimizationResult

from .ba import BatState, bat_step, make_bat_state
from .base import Mask, Optimizer, SearchContext, seeded_rng
from .ga import genetic_step
from .iba import _operator_callbacks
from .iga import _prepare_mating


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


def best_guided_mutation(
    mask: Mask, best: Mask, rng: np.random.Generator, *, probability: float
) -> Mask:
    """Eq. (4): flip proposal bits with probability pm, otherwise copy best bits."""
    probability = validate_probability(probability)
    return np.where(rng.random(mask.shape) < probability, ~mask, best)


def reconcile_bat_state(
    previous: BatState, source_indices: tuple[int | None, ...], *, loudness_initial: float
) -> BatState:
    """Retain each saved survivor's own state; evaluated offspring start fresh."""
    state = make_bat_state(
        len(source_indices), previous.velocities.shape[1], loudness_initial=loudness_initial
    )
    for index, source in enumerate(source_indices):
        if source is not None:
            state.velocities[index] = previous.velocities[source]
            state.loudness[index] = previous.loudness[source]
            state.pulse_rates[index] = previous.pulse_rates[source]
    return state


class HybridIGAIBA(Optimizer):
    """One RNG, archive, evaluator and population, alternating bat and genetic phases."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        validate_expression(data)
        cfg = validate_hybrid_settings(self.config, data.values.shape)
        context = SearchContext(data, cfg, seeded_rng(seed))
        size, length = cfg["population_size"], sum(data.values.shape)
        masks = (
            logistic_masks(size, length, context.rng)
            if cfg["initialization"] == "logistic"
            else None
        )
        population = context.initialize(masks)
        unique_initial = len({mask.tobytes() for mask in population.masks})
        context.checkpoint(population, phase=0, cycle=0)
        allocation = {"initialization": size, "iba": 0, "iga": 0}
        cycle_cost = (size if cfg["iba_enabled"] else 0) + (
            size - cfg["iga"]["elite_count"] if cfg["iga_enabled"] else 0
        )
        cycles = min(cfg["max_generations"], (context.remaining + cycle_cost - 1) // cycle_cost)
        state = make_bat_state(size, length, loudness_initial=cfg["iba"]["loudness_initial"])
        inertia, bat_mutation = _operator_callbacks(cfg["iba"])
        if cfg["bat_mutation"] == "best_guided_flip":

            def mutate(mask, rng):
                guidance = (
                    context.best_mask if context.best_mask is not None else population.masks[0]
                )
                return best_guided_mutation(
                    mask, guidance, rng, probability=cfg["iba"]["mutation_probability"]
                )

            bat_mutation = mutate
        child_mutation = (
            None
            if cfg["genetic_mutation"] == "bit_flip"
            else partial(permutation_mutation, kind=cfg["genetic_mutation"])
        )
        prepare = partial(_prepare_mating, cfg["iga"], fitness_mapping=cfg["fitness_mapping"])
        for cycle in range(1, cycles + 1):
            if cfg["iba_enabled"] and context.remaining:
                before = context.evaluations
                bat_step(
                    population,
                    state,
                    context,
                    cfg=cfg["iba"],
                    sweep=cycle,
                    total_sweeps=cycles,
                    inertia_for_sweep=inertia,
                    mutate_proposal=bat_mutation,
                )
                allocation["iba"] += context.evaluations - before
                context.checkpoint(population, phase=1, cycle=cycle)
            if cfg["iga_enabled"] and context.remaining:
                before = context.evaluations
                generation = genetic_step(
                    population,
                    context,
                    elite_count=cfg["iga"]["elite_count"],
                    prepare_mating=prepare,
                    mutate_child=child_mutation,
                )
                population = generation.population
                if cfg["iba_enabled"] and cfg["state_policy"] == "retain_survivors_reset_new":
                    state = reconcile_bat_state(
                        state,
                        generation.source_indices,
                        loudness_initial=cfg["iba"]["loudness_initial"],
                    )
                allocation["iga"] += context.evaluations - before
                context.checkpoint(population, phase=2, cycle=cycle)
        return context.result(
            seed=seed,
            algorithm="hybrid",
            variant="alternating_iba_iga_v1",
            phase_codes={"0": "initialization", "1": "iba", "2": "iga"},
            phase_evaluations=allocation,
            reachable_cycles=cycles,
            inertia_horizon=(
                cfg["max_generations"]
                if cfg["iba"]["inertia_schedule"] == "paper_arctan"
                else cycles
            )
            if cfg["iba_enabled"]
            else 0,
            initial_unique_masks=unique_initial,
        )
