"""Counted hybrid phase schedules shared by search and result validation."""

from collections.abc import Callable, Mapping
from dataclasses import dataclass

ALTERNATING_HYBRID = "alternating_iba_iga_v1"
FIXED_BUDGET_HYBRID = "fixed_budget_iba_iga_v2"
STAGNATION_HYBRID = "stagnation_iba_iga_v3"
BestCost = Callable[[], float | None]


def _event(phase: int, cycle: int, start: int, end: int, reason: str) -> dict:
    return {"phase": phase, "cycle": cycle, "start": start, "end": end, "reason": reason}


@dataclass(frozen=True)
class FixedHybridSchedule:
    phases: tuple[tuple[int, int], ...]
    population_size: int
    terminal: int
    cycles: int
    bat_sweeps: int
    inertia_horizon: int
    variant: str

    def events(self, best_cost: BestCost | None = None):
        start = self.population_size
        yield _event(0, 0, 0, start, "initialization")
        for cycle in range(1, self.cycles + 1):
            for phase, cost in self.phases:
                if start == self.terminal:
                    return
                end = min(self.terminal, start + cost)
                yield _event(phase, cycle, start, end, "fixed_allocation")
                start = end


def fixed_hybrid_schedule(cfg: Mapping[str, object]) -> FixedHybridSchedule:
    """Plan phase boundaries and the bat clock without relying on elapsed cycles."""
    size, cap = cfg["population_size"], cfg["max_evaluations"]
    ratio = cfg.get("bat_sweeps_per_iga", 1)
    bat_count = ratio if cfg["iba_enabled"] else 0
    genetic = ((2, size - cfg["iga"]["elite_count"]),) if cfg["iga_enabled"] else ()
    phases = ((1, size),) * bat_count + genetic
    cycle_cost = sum(cost for _, cost in phases)
    work = min(cap - size, cycle_cost * cfg["max_generations"])
    full, partial = divmod(work, cycle_cost)
    sweeps = full * bat_count + min(bat_count, (partial + size - 1) // size)
    horizon = sweeps
    if cfg["iba_enabled"] and (
        cfg["iba"]["inertia_schedule"] == "paper_arctan" or "inertia_horizon" in cfg["iba"]
    ):
        # An expanded cycle requires a separate, fixed bat-clock denominator.
        if (
            ratio != 1
            and cfg["iba"]["inertia_schedule"] == "paper_arctan"
            and "inertia_horizon" not in cfg["iba"]
        ):
            raise ValueError("A bat-heavy paper schedule requires an explicit inertia_horizon")
        horizon = cfg["iba"].get("inertia_horizon", cfg["max_generations"])
        if sweeps > horizon:
            raise ValueError("IBA inertia_horizon is shorter than the reachable sweep count")
    variant = (
        FIXED_BUDGET_HYBRID
        if ratio != 1 or cfg["state_policy"] == "retain_bat_population"
        else ALTERNATING_HYBRID
    )
    return FixedHybridSchedule(
        phases, size, size + work, full + int(partial > 0), sweeps, horizon, variant
    )


@dataclass(frozen=True)
class StagnationHybridSchedule:
    population_size: int
    terminal: int
    bat_sweeps: int
    inertia_horizon: int
    genetic_cost: int
    minimum_iga: int
    maximum_iga: int
    stall_threshold: int
    cooldown: int
    variant = STAGNATION_HYBRID

    def events(self, best_cost: BestCost):
        start = self.population_size
        yield _event(0, 0, 0, start, "initialization")
        previous = best_cost()
        sweep = stagnant = genetic_used = 0
        since_burst = self.cooldown
        while start < self.terminal:
            remaining = self.terminal - start
            reserved = max(0, self.minimum_iga - genetic_used)
            if remaining == reserved:
                phase, cost, reason = 2, min(self.genetic_cost, reserved), "budget_reservation"
            elif (
                stagnant >= self.stall_threshold
                and since_burst >= self.cooldown
                and self.genetic_cost <= min(remaining, self.maximum_iga - genetic_used)
            ):
                phase, cost, reason = 2, self.genetic_cost, "stagnation"
            else:
                phase, cost, reason = (
                    1,
                    min(self.population_size, remaining - reserved),
                    "bat_sweep",
                )
                sweep += 1
            end = start + cost
            yield _event(phase, sweep, start, end, reason)
            latest = best_cost()
            if latest is not None and (previous is None or latest < previous):
                stagnant = 0
            elif phase == 1:
                stagnant += 1
            if phase == 1:
                since_burst += 1
            else:
                since_burst = 0
                genetic_used += cost
            start, previous = end, latest


def plan_hybrid_schedule(
    cfg: Mapping[str, object],
) -> FixedHybridSchedule | StagnationHybridSchedule:
    if cfg["schedule"] == "iba_then_iga":
        return fixed_hybrid_schedule(cfg)
    size, terminal = cfg["population_size"], cfg["max_evaluations"]
    work = terminal - size
    minimum_iga, maximum_iga = (5 * work + 99) // 100, 30 * work // 100
    if not 1 <= minimum_iga <= maximum_iga < work:
        raise ValueError(
            "Stagnation schedule budget must support both phases and the 5-30% IGA share"
        )
    bat_sweeps = (work - minimum_iga + size - 1) // size
    if cfg["max_generations"] < bat_sweeps:
        raise ValueError(
            "Stagnation schedule requires max_generations to cover the bat sweep bound"
        )
    horizon = bat_sweeps
    if cfg["iba"]["inertia_schedule"] == "paper_arctan" or "inertia_horizon" in cfg["iba"]:
        horizon = cfg["iba"].get("inertia_horizon", 0)
        if horizon < bat_sweeps:
            raise ValueError(
                "Stagnation schedule requires an inertia_horizon covering the bat sweep bound"
            )
    return StagnationHybridSchedule(
        size,
        terminal,
        bat_sweeps,
        horizon,
        size - cfg["iga"]["elite_count"],
        minimum_iga,
        maximum_iga,
        cfg["stagnation_sweeps"],
        cfg["cooldown_sweeps"],
    )
