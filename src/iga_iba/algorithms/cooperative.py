"""Persistent bat and genetic populations cooperating through scored solutions."""

import hashlib
from dataclasses import asdict
from time import perf_counter

import numpy as np

from iga_iba.data import validate_expression
from iga_iba.encoding import decode
from iga_iba.objectives import objective_settings
from iga_iba.types import ExpressionData, ObjectiveScore, OptimizationResult, ProgressRecord

from .ba import bat_step, make_bat_state
from .base import (
    Mask,
    Optimizer,
    Population,
    SearchContext,
    StagnationTracker,
    logistic_masks,
    summarize_scores,
)
from .iga import genetic_step

VARIANT = "cooperative_iga_iba_v1"


def fingerprint(mask: Mask | None) -> str | None:
    """Identify the exchanged or guiding mask in traces without storing its bits."""
    return None if mask is None else hashlib.sha256(mask.tobytes()).hexdigest()


def offer_to_genetic(
    population: Population, context: SearchContext, mask: Mask, score: ObjectiveScore
) -> tuple[bool, bool]:
    """Offer an already scored bat solution to the IGA archive and population.

    Return ``(inserted, archived)``. Archive acceptance checks the best cost.
    Population insertion separately requires a distinct mask that improves
    the worst slot, with invalid scores ranked last. Insertion copies the mask.
    """
    if not score.valid:
        return False, False
    archived = context.offer_best(mask, score)
    if any(np.array_equal(mask, existing) for existing in population.masks):
        return False, archived
    worst = max(
        range(len(population.scores)),
        # max keeps the first index when costs tie.
        key=lambda i: np.inf if not population.scores[i].valid else population.scores[i].cost,
    )
    if population.scores[worst].valid and score.cost >= population.scores[worst].cost:
        return False, archived
    population.masks[worst], population.scores[worst] = mask.copy(), score
    return True, archived


class CooperativeIGAIBA(Optimizer):
    """Run persistent IBA and IGA populations with optional solution exchange."""

    def optimize(self, data: ExpressionData, *, seed: int) -> OptimizationResult:
        """Search in rounds of bat sweeps followed by genetic generations.

        Each component has its own random stream, population, and archive.
        Both must finish warm-up before exchange can start. After a bat
        block, offer its best solution to IGA. After a genetic block, offer
        its best solution as a bat guide. Transfers reuse the existing score.
        After warm-up, only complete rounds advance the stagnation check.
        Return the best solution seen across the two searches.
        """
        from iga_iba.config import validate_cooperative_settings

        validate_expression(data)
        cfg = validate_cooperative_settings(self.config, data.values.shape)
        started = perf_counter()
        contexts, populations = {}, {}
        # Separate streams keep the components' random draws independent.
        for stream, name in enumerate(("iba", "iga")):
            context = SearchContext(
                data, cfg[name], np.random.default_rng(np.random.SeedSequence([seed, stream]))
            )
            masks = (
                logistic_masks(cfg[name]["population_size"], sum(data.values.shape), context.rng)
                if cfg[name].get("initialization") == "logistic"
                else None
            )
            contexts[name] = context
            populations[name] = context.initialize(masks)
        bats, genes = contexts["iba"], contexts["iga"]
        bat_size = cfg["population_size"]
        genetic_size = cfg["iga_population_size"]
        generation_size = genetic_size - cfg["iga"]["elite_count"]
        state = make_bat_state(
            bat_size,
            sum(data.values.shape),
            loudness_initial=cfg["iba"]["loudness_initial"],
        )
        history, exchanges, blocks = [], [], []
        best_mask = best_score = winner = None
        sweeps = generations = rounds = 0

        def checkpoint(phase, cycle):
            """Update the combined best and record the sum of both evaluation counts."""
            nonlocal best_mask, best_score, winner
            for name, context in contexts.items():
                if context.best_score is not None and (
                    best_score is None or context.best_score.cost < best_score.cost
                ):
                    best_mask, best_score, winner = (
                        context.best_mask.copy(),
                        context.best_score,
                        name,
                    )
            evaluation = bats.evaluations + genes.evaluations
            summary = summarize_scores(
                [s for p in populations.values() for s in p.scores], best_score
            )
            summary.update(
                phase=float(phase),
                cycle=float(cycle),
                iba_sweeps=float(sweeps),
                iga_generations=float(generations),
            )
            history.append(ProgressRecord(evaluation, perf_counter() - started, summary))

        def remaining():
            """Return how much work fits under the shared evaluation limit."""
            return cfg["max_evaluations"] - bats.evaluations - genes.evaluations

        def exchange(sender, receiver, cycle):
            """Reuse the sender's best score and record what the receiver accepted."""
            source, target = contexts[sender], contexts[receiver]
            if source.best_score is None:
                return
            before = None if target.best_score is None else target.best_score.cost
            inserted = False
            if receiver == "iga":
                inserted, archived = offer_to_genetic(
                    populations[receiver], target, source.best_mask, source.best_score
                )
            else:
                # The genetic solution can change the guide without moving any bat.
                archived = target.offer_best(source.best_mask, source.best_score)
            exchanges.append(
                {
                    "round": cycle,
                    "direction": f"{sender}_to_{receiver}",
                    "fingerprint": fingerprint(source.best_mask),
                    "candidate_cost": source.best_score.cost,
                    "receiver_before": before,
                    "receiver_after": None if target.best_score is None else target.best_score.cost,
                    "population_accepted": inserted,
                    "archive_accepted": archived,
                }
            )

        checkpoint(0, 0)
        tracker = StagnationTracker(cfg["patience_rounds"])
        tracker.update(None if best_score is None else best_score.cost)
        warmup = cfg.get("warmup_patience", 0)
        # A tracker remains here until its component has completed warm-up.
        warmup_trackers = {}
        if warmup:
            for name, context in contexts.items():
                warmup_trackers[name] = StagnationTracker(warmup)
                warmup_trackers[name].update(
                    None if context.best_score is None else context.best_score.cost
                )
        stop = "max_generations"
        for cycle in range(1, cfg["max_generations"] + 1):
            if not remaining():
                stop = "max_evaluations"
                break
            # Readiness takes effect at the next round's exchange points.
            cooperating = not warmup_trackers
            # Save which guide the bat block starts with so later gains can be traced.
            block = {
                "round": cycle,
                "start_guide": fingerprint(bats.best_mask),
                "best_before": None if bats.best_score is None else bats.best_score.cost,
                "start_evaluations": bats.evaluations + genes.evaluations,
            }
            complete = True
            for _ in range(cfg["iba_sweeps_per_round"]):
                if not remaining():
                    complete = False
                    break
                before = bats.evaluations
                # The bat context can spend only the work left after IGA's evaluations.
                with bats.limit_evaluations(cfg["max_evaluations"] - genes.evaluations):
                    bat_step(
                        populations["iba"],
                        state,
                        bats,
                        cfg=cfg["iba"],
                        sweep=sweeps + 1,
                        total_sweeps=cfg["iba"]["max_generations"],
                    )
                full_sweep = bats.evaluations - before == bat_size
                sweeps += full_sweep
                if (
                    full_sweep
                    and "iba" in warmup_trackers
                    and warmup_trackers["iba"].update(
                        None if bats.best_score is None else bats.best_score.cost
                    )
                ):
                    del warmup_trackers["iba"]
                complete = complete and full_sweep
                checkpoint(1, cycle)
            block["best_after"] = None if bats.best_score is None else bats.best_score.cost
            block["end_evaluations"] = bats.evaluations + genes.evaluations
            block["complete"] = complete
            blocks.append(block)
            if cfg["exchange_enabled"] and cooperating and remaining():
                exchange("iba", "iga", cycle)
            for _ in range(cfg["iga_generations_per_round"]):
                if not remaining():
                    complete = False
                    break
                before = genes.evaluations
                with genes.limit_evaluations(cfg["max_evaluations"] - bats.evaluations):
                    generation = genetic_step(
                        populations["iga"],
                        genes,
                        cfg=cfg["iga"],
                    )
                populations["iga"] = generation.population
                spent = genes.evaluations - before
                # Retained elites already have scores, so only new children count.
                full_generation = spent == generation_size
                generations += full_generation
                if (
                    full_generation
                    and "iga" in warmup_trackers
                    and warmup_trackers["iga"].update(
                        None if genes.best_score is None else genes.best_score.cost
                    )
                ):
                    del warmup_trackers["iga"]
                complete = complete and full_generation
                checkpoint(2, cycle)
            if cfg["exchange_enabled"] and cooperating:
                exchange("iga", "iba", cycle)
            rounds += complete
            if not remaining():
                stop = "max_evaluations"
                break
            if (
                complete
                and cooperating
                and tracker.update(None if best_score is None else best_score.cost)
            ):
                stop = "stagnation"
                break
            if not cooperating and not warmup_trackers:
                # Start counting stagnant rounds from the best reached during warm-up.
                tracker = StagnationTracker(cfg["patience_rounds"])
                tracker.update(None if best_score is None else best_score.cost)
        if best_mask is None:
            raise ValueError("no valid bicluster found within the search limits")
        return OptimizationResult(
            [decode(best_mask, n_genes=data.values.shape[0], n_conditions=data.values.shape[1])],
            history,
            {
                "algorithm": "hybrid",
                "variant": VARIANT,
                "seed": seed,
                "objective": objective_settings(cfg),
                "settings": cfg,
                "best_score": asdict(best_score),
                "evaluations": bats.evaluations + genes.evaluations,
                "elapsed_seconds": perf_counter() - started,
                "stop_reason": stop,
                "population_capacity": bat_size + genetic_size,
                "phase_evaluations": {
                    "initialization": bat_size + genetic_size,
                    "iba": bats.evaluations - bat_size,
                    "iga": genes.evaluations - genetic_size,
                },
                "component_evaluations": {name: c.evaluations for name, c in contexts.items()},
                "completed_rounds": rounds,
                "iba_sweeps": sweeps,
                "iga_generations": generations,
                "winner": winner,
                "exchanges": exchanges,
                "bat_blocks": blocks,
                "rng_streams": {"iba": [seed, 0], "iga": [seed, 1]},
            },
        )
