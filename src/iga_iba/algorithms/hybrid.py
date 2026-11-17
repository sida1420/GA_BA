"""Shared-population IBA→IGA flow following Wu et al. (2025), Fig. 8.

Bat state inheritance, tied-fitness fallback, and evaluation accounting are
explicit project choices because the paper does not supply executable details.
"""

from collections import Counter

from iga_iba.config import validate_hybrid_settings
from iga_iba.data import validate_expression
from iga_iba.hybrid_schedule import ALTERNATING_HYBRID, plan_hybrid_schedule
from iga_iba.types import ExpressionData, OptimizationResult

from .ba import BatState, bat_step, make_bat_state
from .base import Optimizer, Population, SearchContext, logistic_masks, seeded_rng
from .iga import GeneticStepResult, genetic_step


def apply_genetic_handoff(
    population: Population,
    state: BatState,
    generation: GeneticStepResult,
    *,
    policy: str,
    loudness_initial: float,
) -> tuple[Population, BatState]:
    """Apply the legacy hybrid's policy for moving from IGA back to IBA.

    ``retain_bat_population`` keeps the pre-IGA bats and their state.
    ``retain_slots`` uses the genetic population and keeps state by slot.
    ``retain_survivors_reset_new`` moves state with each copied survivor
    and gives evaluated children fresh state.
    """
    if policy == "retain_bat_population":
        return population, state
    if policy == "retain_survivors_reset_new":
        previous = state
        state = make_bat_state(
            len(generation.source_indices),
            previous.velocities.shape[1],
            loudness_initial=loudness_initial,
        )
        for index, source in enumerate(generation.source_indices):
            if source is not None:
                state.velocities[index] = previous.velocities[source]
                state.loudness[index] = previous.loudness[source]
                state.pulse_rates[index] = previous.pulse_rates[source]
    return generation.population, state


class HybridIGAIBA(Optimizer):
    """Entry point for the cooperative and legacy alternating hybrids."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        """Run the configured hybrid schedule and return its best valid bicluster.

        Dispatch the cooperative schedule to the two-population optimizer.
        Legacy schedules share one evaluator, random stream, and best archive.
        Each planned phase limits evaluations, runs a bat sweep or genetic
        generation, and records the actual work before the next phase.
        """
        if self.config.get("schedule") == "cooperative":
            from .cooperative import CooperativeIGAIBA

            return CooperativeIGAIBA(self.config).optimize(data, seed=seed)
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
        bat_settings = {**cfg["iba"], "bat_mutation": cfg["bat_mutation"]}
        genetic_settings = {
            **cfg["iga"],
            "fitness_mapping": cfg["fitness_mapping"],
            "mutation": cfg["genetic_mutation"],
            "support_edit_probability": cfg.get("support_edit_probability", 0.0),
        }
        archive_matings = (
            Counter() if cfg.get("genetic_parent_policy") == "archive_roulette" else None
        )
        observe_mating = (
            None if archive_matings is None else lambda reason: archive_matings.update((reason,))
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
            # The event gives the absolute count at which this phase must stop.
            with context.limit_evaluations(event["end"]):
                if phase == 1:
                    sweep += 1
                    bat_step(
                        population,
                        state,
                        context,
                        cfg=bat_settings,
                        sweep=sweep,
                        total_sweeps=schedule.bat_sweeps,
                    )
                    allocation["iba"] += context.evaluations - before
                    checkpoint_population = population
                else:
                    archive = None
                    if archive_matings is not None and context.best_score is not None:
                        archive = context.best_mask, context.best_score.cost
                    generation = genetic_step(
                        population,
                        context,
                        cfg=genetic_settings,
                        archive=archive,
                        observe_mating=observe_mating,
                    )
                    # Record what IGA produced even when the policy keeps the old bats.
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
