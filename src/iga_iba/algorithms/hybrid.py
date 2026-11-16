"""Shared-population IBA→IGA flow following Wu et al. (2025), Fig. 8.

Bat state inheritance, tied-fitness fallback, and evaluation accounting are
explicit project choices because the paper does not supply executable details.
"""

from collections import Counter
from functools import partial

from iga_iba.config import validate_hybrid_settings
from iga_iba.data import validate_expression
from iga_iba.hybrid_schedule import ALTERNATING_HYBRID, plan_hybrid_schedule
from iga_iba.types import ExpressionData, OptimizationResult

from .ba import BatState, bat_step, make_bat_state
from .base import Optimizer, Population, SearchContext, logistic_masks, seeded_rng
from .ga import GeneticStepResult, genetic_step
from .iba import _operator_callbacks, best_guided_mutation
from .iga import genetic_operators, mixed_mutation, permutation_mutation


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


def apply_genetic_handoff(
    population: Population,
    state: BatState,
    generation: GeneticStepResult,
    *,
    policy: str,
    loudness_initial: float,
) -> tuple[Population, BatState]:
    if policy == "retain_bat_population":
        return population, state
    if policy == "retain_survivors_reset_new":
        state = reconcile_bat_state(
            state, generation.source_indices, loudness_initial=loudness_initial
        )
    return generation.population, state


class HybridIGAIBA(Optimizer):
    """One RNG, archive, evaluator and population, alternating bat and genetic phases."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        validate_expression(data)
        cfg = validate_hybrid_settings(self.config, data.values.shape)
        schedule = plan_hybrid_schedule(cfg)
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
        state = make_bat_state(size, length, loudness_initial=cfg["iba"]["loudness_initial"])
        inertia, bat_mutation, guided_mutation = _operator_callbacks(
            cfg["iba"], mutation_kind=cfg["bat_mutation"], guided=best_guided_mutation
        )
        prepare, child_mutation = genetic_operators(
            cfg["iga"],
            fitness_mapping=cfg["fitness_mapping"],
            mutation_kind=cfg["genetic_mutation"],
            permute=permutation_mutation,
        )
        archive_matings = (
            Counter() if cfg.get("genetic_parent_policy") == "archive_roulette" else None
        )
        edit_probability = cfg.get("support_edit_probability", 0.0)
        if edit_probability > 0:
            child_mutation = partial(
                mixed_mutation,
                mutate=child_mutation,
                edit_probability=edit_probability,
                dimensions={
                    **context.dimensions,
                    "min_rows": cfg["min_rows"],
                    "min_columns": cfg["min_columns"],
                },
            )
        events = schedule.events(
            lambda: context.best_score.cost if context.best_score is not None else None
        )
        initial_event = next(events)
        trace = [initial_event] if schedule.variant != ALTERNATING_HYBRID else None
        sweep = cycle = 0
        for event in events:
            phase, cycle = event["phase"], event["cycle"]
            before = context.evaluations
            with context.limit_evaluations(event["end"]):
                if phase == 1:
                    sweep += 1
                    bat_step(
                        population,
                        state,
                        context,
                        cfg=cfg["iba"],
                        sweep=sweep,
                        total_sweeps=schedule.bat_sweeps,
                        inertia_for_sweep=inertia,
                        mutate_proposal=bat_mutation,
                        mutate_guided=guided_mutation,
                    )
                    allocation["iba"] += context.evaluations - before
                    checkpoint_population = population
                else:
                    phase_mating = prepare
                    if archive_matings is not None:
                        archive = (
                            None
                            if context.best_score is None
                            else (context.best_mask, context.best_score.cost)
                        )
                        phase_mating = partial(
                            prepare,
                            archive=archive,
                            observe_mating=lambda reason: archive_matings.update((reason,)),
                        )
                    generation = genetic_step(
                        population,
                        context,
                        elite_count=cfg["iga"]["elite_count"],
                        prepare_mating=phase_mating,
                        mutate_child=child_mutation,
                    )
                    checkpoint_population = generation.population
                    if cfg["iba_enabled"]:
                        population, state = apply_genetic_handoff(
                            population,
                            state,
                            generation,
                            policy=cfg["state_policy"],
                            loudness_initial=cfg["iba"]["loudness_initial"],
                        )
                    else:
                        population = generation.population
                    allocation["iga"] += context.evaluations - before
            context.checkpoint(checkpoint_population, phase=phase, cycle=cycle)
            if before != event["start"] or context.evaluations != event["end"]:
                raise RuntimeError("Hybrid phase evaluation count disagrees with its schedule")
            if trace is not None:
                trace.append(event)
        return context.result(
            seed=seed,
            algorithm="hybrid",
            variant=schedule.variant,
            phase_codes={"0": "initialization", "1": "iba", "2": "iga"},
            phase_evaluations=allocation,
            reachable_cycles=cycle,
            inertia_horizon=schedule.inertia_horizon,
            initial_unique_masks=unique_initial,
            **({"phase_events": trace, "reachable_bat_sweeps": sweep} if trace is not None else {}),
            **({"archive_matings": dict(archive_matings)} if archive_matings is not None else {}),
        )
