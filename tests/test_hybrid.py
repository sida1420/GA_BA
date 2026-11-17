from copy import deepcopy

import numpy as np
import pytest

from iga_iba.algorithms import ba, hybrid, iba, iga
from iga_iba.algorithms.ba import BatState
from iga_iba.config import validate_hybrid_settings
from iga_iba.data import make_synthetic


@pytest.fixture
def hybrid_config(iga_config, iba_config):
    common = {
        k: iba_config[k]
        for k in (
            "population_size",
            "max_generations",
            "max_evaluations",
            "min_rows",
            "min_columns",
            "m1",
            "m2",
            "variance_epsilon",
        )
    }
    return {
        **common,
        "iga": {**iga_config, "elite_count": 2},
        "iba": iba_config,
        "schedule": "iba_then_iga",
        "initialization": "uniform",
        "state_policy": "retain_survivors_reset_new",
        "iba_enabled": True,
        "iga_enabled": True,
        "genetic_mutation": "bit_flip",
        "fitness_mapping": "linear",
        "bat_mutation": "bit_flip",
    }


@pytest.mark.parametrize("phase", ["iga", "iba"])
def test_wu_reference_matches_isolated_hybrid_phase(phase):
    from pathlib import Path

    from iga_iba.config import load_config, resolved_settings

    config_dir = Path(__file__).resolve().parents[1] / "configs"
    hybrid_cfg = load_config(config_dir / "hybrid_wu_ref.toml")
    standalone = load_config(config_dir / f"{phase}_wu_ref.toml")
    for config in (hybrid_cfg, standalone):
        config["search"].update(max_evaluations=39, max_generations=10)
    for name in ("iga", "iba"):
        hybrid_cfg["hybrid"][f"{name}_enabled"] = name == phase
    if phase == "iba":
        hybrid_cfg["iba"].update(standalone["iba"])
    else:
        hybrid_cfg["hybrid"]["state_policy"] = "retain_bat_population"
    data, _ = make_synthetic(seed=73)
    shape = data.values.shape
    isolated = hybrid.HybridIGAIBA(
        resolved_settings(hybrid_cfg, shape, algorithm="hybrid")
    ).optimize(data, seed=11)
    optimizer = iga.IGA if phase == "iga" else iba.IBA
    reference = optimizer(resolved_settings(standalone, shape, algorithm=phase)).optimize(
        data, seed=11
    )
    assert reference.biclusters == isolated.biclusters
    assert reference.metadata["best_score"] == isolated.metadata["best_score"]
    assert reference.metadata["evaluations"] == isolated.metadata["evaluations"] == 39
    assert [(p.evaluations, p.scores) for p in reference.history] == [
        (p.evaluations, {k: v for k, v in p.scores.items() if k not in ("phase", "cycle")})
        for p in isolated.history
    ]


def test_hybrid_phase_operator_inheritance_and_override(hybrid_config):
    for key in ("genetic_mutation", "fitness_mapping", "bat_mutation"):
        hybrid_config.pop(key, None)
    hybrid_config["iga"].update(mutation="insertion", fitness_mapping="linear")
    hybrid_config["iba"]["bat_mutation"] = "bit_flip"
    effective = validate_hybrid_settings(hybrid_config)
    assert effective["genetic_mutation"] == "insertion"
    assert effective["fitness_mapping"] == "linear"
    assert effective["bat_mutation"] == "bit_flip"
    hybrid_config["genetic_mutation"] = "swap"
    assert validate_hybrid_settings(hybrid_config)["genetic_mutation"] == "swap"


def test_refinement_options_work_through_saved_experiment(hybrid_file, tmp_path):
    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_results

    text = hybrid_file.read_text(encoding="utf-8").replace(
        "[hybrid]",
        '[hybrid]\ngenetic_parent_policy = "archive_roulette"\nsupport_edit_probability = 1.0',
    )
    hybrid_file.write_text(text, encoding="utf-8")
    directory = run_experiment(hybrid_file, output_dir=tmp_path / "refinement")
    result = next(r for r in load_results(directory) if r.metadata["algorithm"] == "hybrid")
    assert result.metadata["evaluations"] == 20
    assert result.metadata["phase_evaluations"]["iga"] == 6
    assert sum(result.metadata["archive_matings"].values()) == 3
    assert result.metadata["settings"]["support_edit_probability"] == 1.0


@pytest.mark.parametrize(
    "change",
    [
        {"genetic_parent_policy": "unknown"},
        {"support_edit_probability": -0.25},
        {"support_edit_probability": 1.25},
        {"genetic_parent_policy": "archive_roulette", "iga_enabled": False},
    ],
)
def test_refinement_settings_reject_unsupported_values(hybrid_config, change):
    with pytest.raises(ValueError):
        validate_hybrid_settings({**hybrid_config, **change})


@pytest.mark.parametrize(
    "cap,expected,bat_calls,iga_calls",
    [
        (17, [(1, 1, 4, 8), (1, 1, 8, 12), (1, 1, 12, 16), (1, 2, 16, 17)], 12, 1),
        (19, [(1, 1, 4, 8), (1, 1, 8, 12), (1, 1, 12, 16), (1, 2, 16, 18), (2, 1, 18, 19)], 13, 2),
    ],
)
def test_bat_heavy_schedule_accounts_for_partial_phases(
    hybrid_config, cap, expected, bat_calls, iga_calls
):
    config = deepcopy(hybrid_config)
    for settings in (config, config["iga"], config["iba"]):
        settings.update(population_size=4, max_evaluations=cap, max_generations=10)
    config["iba"].update(inertia_schedule="paper_arctan", inertia_horizon=27)
    config["bat_sweeps_per_iga"] = 3
    data, _ = make_synthetic(seed=42)
    result = hybrid.HybridIGAIBA(config).optimize(data, seed=11)
    assert result.metadata["variant"] == "fixed_budget_iba_iga_v2"
    assert result.metadata["phase_evaluations"] == {
        "initialization": 4,
        "iba": bat_calls,
        "iga": iga_calls,
    }
    assert result.metadata["inertia_horizon"] == 27
    assert [
        (event["cycle"], event["phase"], event["start"], event["end"])
        for event in result.metadata["phase_events"][1:]
    ] == expected


def test_saved_fixed_schedule_rejects_modified_event(hybrid_file, tmp_path):
    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_results, validate_result

    text = hybrid_file.read_text(encoding="utf-8").replace(
        "[hybrid]", "[hybrid]\nbat_sweeps_per_iga = 3"
    )
    hybrid_file.write_text(text, encoding="utf-8")
    directory = run_experiment(hybrid_file, output_dir=tmp_path / "fixed")
    result = next(r for r in load_results(directory) if r.metadata["algorithm"] == "hybrid")
    assert result.metadata["variant"] == "fixed_budget_iba_iga_v2"
    assert result.metadata["phase_events"][-1]["end"] == 20
    result.metadata["phase_events"][1]["start"] += 1
    with pytest.raises(ValueError, match="phase event"):
        validate_result(result)


def test_bat_population_survives_genetic_handoff(hybrid_config, monkeypatch):
    config = {**hybrid_config, "state_policy": "retain_bat_population"}
    previous = []
    original = hybrid.genetic_step

    def observe_generation(population, context, **kwargs):
        previous[:] = [mask.copy() for mask in population.masks]
        return original(population, context, **kwargs)

    def verify_bats(population, state, context, *, sweep, **kwargs):
        if sweep > 1:
            np.testing.assert_array_equal(population.masks, previous)
        return iba_sweep(population, state, context, sweep=sweep, **kwargs)

    iba_sweep = hybrid.bat_step
    monkeypatch.setattr(hybrid, "genetic_step", observe_generation)
    monkeypatch.setattr(hybrid, "bat_step", verify_bats)
    data, _ = make_synthetic(seed=42)
    result = hybrid.HybridIGAIBA(config).optimize(data, seed=11)
    assert result.metadata["phase_evaluations"]["iga"] > 0
    assert result.metadata["reachable_bat_sweeps"] > 1


def test_stagnation_schedule_triggers_after_eight_sweeps_and_honors_cooldown(hybrid_config):
    from iga_iba.hybrid_schedule import plan_hybrid_schedule

    cfg = _stagnation_config(hybrid_config, budget=5000)
    schedule = plan_hybrid_schedule(validate_hybrid_settings(cfg))
    events = list(schedule.events(lambda: 2.0))
    bursts = [event for event in events if event["reason"] == "stagnation"]
    assert [event["cycle"] for event in bursts[:3]] == [8, 12, 16]
    assert events[-1]["end"] == 5000
    work = sum(event["end"] - event["start"] for event in events if event["phase"] == 2)
    assert 250 <= work <= 1495


@pytest.mark.parametrize("cooldown,expected", [(4, [8, 16, 20]), (10, [8, 18, 28])])
def test_stagnation_archive_gain_restarts_clock_after_a_burst(hybrid_config, cooldown, expected):
    from iga_iba.hybrid_schedule import plan_hybrid_schedule

    cfg = _stagnation_config(hybrid_config, budget=1000)
    cfg["cooldown_sweeps"] = cooldown
    schedule = plan_hybrid_schedule(validate_hybrid_settings(cfg))
    best = 2.0

    def current_cost():
        return best

    cycles = []
    for event in schedule.events(current_cost):
        if event["reason"] == "stagnation":
            cycles.append(event["cycle"])
            if len(cycles) == 1:
                best = 1.5
    assert cycles[:3] == expected


def test_stagnation_can_use_at_most_thirty_percent_for_iga(hybrid_config):
    from iga_iba.hybrid_schedule import plan_hybrid_schedule

    cfg = _stagnation_config(hybrid_config, budget=1000)
    cfg.update(stagnation_sweeps=1, cooldown_sweeps=1)
    schedule = plan_hybrid_schedule(validate_hybrid_settings(cfg))
    work = sum(
        event["end"] - event["start"]
        for event in schedule.events(lambda: None)
        if event["phase"] == 2
    )
    assert work <= schedule.maximum_iga < work + schedule.genetic_cost


@pytest.mark.parametrize("budget,limit,horizon", [(19, 500, 624), (100, 1, 624), (100, 500, 1)])
def test_stagnation_rejects_a_budget_or_clock_that_cannot_finish(
    hybrid_config, budget, limit, horizon
):
    cfg = _stagnation_config(hybrid_config, budget=budget)
    for section in (cfg, cfg["iba"], cfg["iga"]):
        section["max_generations"] = limit
    cfg["iba"]["inertia_horizon"] = horizon
    data, _ = make_synthetic(seed=42)
    with pytest.raises(ValueError, match="Stagnation schedule"):
        hybrid.HybridIGAIBA(cfg).optimize(data, seed=0)


def test_budget_reservation_leaves_a_partial_sweep_and_final_generation(hybrid_config):
    from itertools import count

    from iga_iba.hybrid_schedule import plan_hybrid_schedule

    cfg = _stagnation_config(hybrid_config, budget=5000)
    schedule = plan_hybrid_schedule(validate_hybrid_settings(cfg))
    descending_cost = count(5000, -1)
    events = list(schedule.events(lambda: next(descending_cost)))
    bursts = [event for event in events if event["phase"] == 2]
    assert all(event["reason"] == "budget_reservation" for event in bursts)
    assert sum(event["end"] - event["start"] for event in bursts) == 250
    assert bursts[0]["start"] == 4750
    last_bat = [event for event in events if event["phase"] == 1][-1]
    assert last_bat["end"] - last_bat["start"] == 14
    assert bursts[-1]["end"] == 5000
    assert bursts[-1]["end"] - bursts[-1]["start"] < 16


def _stagnation_config(config, *, budget):
    settings = deepcopy(config)
    settings["schedule"] = "stagnation_iba_iga"
    for section in (settings, settings["iba"], settings["iga"]):
        section.update(population_size=16, max_generations=500, max_evaluations=budget)
    settings["iga"]["elite_count"] = 0
    settings["iba"].update(inertia_schedule="paper_arctan", inertia_horizon=624)
    return settings


def test_stagnation_search_round_trip_and_rejects_tampered_reason(hybrid_file, tmp_path):
    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_results, read_json, validate_result

    text = (
        hybrid_file.read_text(encoding="utf-8")
        .replace('"iba_then_iga"', '"stagnation_iba_iga"')
        .replace("max_generations = 2", "max_generations = 20")
    )
    hybrid_file.write_text(text, encoding="utf-8")
    directory = run_experiment(hybrid_file, output_dir=tmp_path / "stagnation")
    result = next(r for r in load_results(directory) if r.metadata["algorithm"] == "hybrid")
    effective = read_json(directory / "effective_config.json")
    assert effective["hybrid"]["stagnation_sweeps"] == 8
    assert effective["hybrid"]["cooldown_sweeps"] == 4
    assert result.metadata["evaluations"] == 20
    assert result.metadata["phase_evaluations"]["iga"] == 1
    assert result.metadata["phase_events"][-1]["reason"] == "budget_reservation"
    result.metadata["phase_events"][-1]["reason"] = "stagnation"
    with pytest.raises(ValueError, match="phase event"):
        validate_result(result)


@pytest.mark.parametrize(
    "budget,counts",
    [
        (6, [6]),
        (7, [6, 7]),
        (12, [6, 12]),
        (13, [6, 12, 13]),
        (16, [6, 12, 16]),
        (17, [6, 12, 16, 17]),
    ],
)
def test_hybrid_budget_phases_and_reproducibility(hybrid_config, budget, counts):
    cfg = deepcopy(hybrid_config)
    cfg["max_evaluations"] = budget
    for phase in ("iga", "iba"):
        cfg[phase]["max_evaluations"] = budget
    data, _ = make_synthetic(seed=42)
    first = hybrid.HybridIGAIBA(cfg).optimize(data, seed=0)
    second = hybrid.HybridIGAIBA(cfg).optimize(data, seed=0)
    assert first.biclusters == second.biclusters
    assert [(p.evaluations, p.scores) for p in first.history] == [
        (p.evaluations, p.scores) for p in second.history
    ]
    assert [p.evaluations for p in first.history] == counts
    assert [p.scores["phase"] for p in first.history] == [0, 1, 2, 1][: len(counts)]
    assert sum(first.metadata["phase_evaluations"].values()) == budget


def test_genetic_handoff_copies_survivor_state_and_resets_children():
    from iga_iba.algorithms.base import Population
    from iga_iba.algorithms.iga import GeneticStepResult

    old = BatState(
        np.arange(24, dtype=float).reshape(4, 6),
        np.array([0.1, 0.2, 0.3, 0.4]),
        np.array([0.5, 0.6, 0.7, 0.8]),
    )
    parents = Population([], [])
    generation = GeneticStepResult(Population([], []), (2, None, 0, None))
    population, new = hybrid.apply_genetic_handoff(
        parents, old, generation, policy="retain_survivors_reset_new", loudness_initial=0.9
    )
    assert population is generation.population
    np.testing.assert_array_equal(
        new.velocities, [old.velocities[2], np.zeros(6), old.velocities[0], np.zeros(6)]
    )
    np.testing.assert_array_equal(new.loudness, [0.3, 0.9, 0.1, 0.9])
    np.testing.assert_array_equal(new.pulse_rates, [0.7, 0, 0.5, 0])
    for key in ("velocities", "loudness", "pulse_rates"):
        assert not np.shares_memory(getattr(new, key), getattr(old, key))


@pytest.mark.parametrize("phase", ["iga", "iba"])
@pytest.mark.parametrize("seed", range(3))
def test_single_phase_reproduces_standalone(hybrid_config, phase, seed):
    cfg = deepcopy(hybrid_config)
    cfg["iga_enabled"], cfg["iba_enabled"] = phase == "iga", phase == "iba"
    data, _ = make_synthetic(seed=42)
    actual = hybrid.HybridIGAIBA(cfg).optimize(data, seed=seed)
    expected = {"iga": iga.IGA, "iba": iba.IBA}[phase](cfg[phase]).optimize(data, seed=seed)
    assert actual.biclusters == expected.biclusters
    assert actual.metadata["best_score"] == expected.metadata["best_score"]
    assert [
        (p.evaluations, {k: v for k, v in p.scores.items() if k not in ("phase", "cycle")})
        for p in actual.history
    ] == [(p.evaluations, p.scores) for p in expected.history]


def test_hybrid_rejects_invalid_controls_and_mismatched_common(hybrid_config):
    for key, value in [
        ("iga_enabled", 1),
        ("iba_enabled", "false"),
        ("initialization", "random"),
        ("schedule", "iga_then_iba"),
        ("genetic_mutation", "unknown"),
        ("fitness_mapping", "unknown"),
    ]:
        with pytest.raises(ValueError):
            validate_hybrid_settings({**hybrid_config, key: value})
    with pytest.raises(ValueError):
        validate_hybrid_settings({**hybrid_config, "iga_enabled": False, "iba_enabled": False})
    cfg = deepcopy(hybrid_config)
    cfg["iba"]["m1"] = 2
    with pytest.raises(ValueError, match="common"):
        validate_hybrid_settings(cfg)


def test_logistic_known_sequence_resampling_and_duplicate_binary_masks():
    class Seeds:
        def __init__(self, values):
            self.values = iter(values)

        def random(self):
            return next(self.values)

    masks = list(hybrid.logistic_masks(3, 1, Seeds([0.2])))
    assert [mask.item() for mask in masks] == [False, True, True]
    masks = list(hybrid.logistic_masks(2, 1, Seeds([0, 0.5, 1, 0.75, 0.2])))
    assert [mask.item() for mask in masks] == [True, False]  # .75 repeats: resample .2
    with pytest.raises(ValueError, match="Logistic"):
        list(hybrid.logistic_masks(1, 1, Seeds([0.5] * 32)))


@pytest.mark.parametrize("kind", ["swap", "insertion", "swap_insertion"])
def test_paper_mutation_is_reproducible_permutation_and_does_not_alias(kind):
    mask = np.array([1, 0, 1, 1, 0, 0], dtype=bool)
    first = iga.permutation_mutation(mask, np.random.default_rng(2), 1, kind=kind)
    second = iga.permutation_mutation(mask, np.random.default_rng(2), 1, kind=kind)
    np.testing.assert_array_equal(first, second)
    assert first.sum() == mask.sum() and not np.shares_memory(first, mask)
    np.testing.assert_array_equal(
        iga.permutation_mutation(mask, np.random.default_rng(3), 0, kind=kind), mask
    )


def test_paper_inertia_matches_printed_equation():
    for t in (1, 5, 10):
        assert iba.paper_inertia_weight(t, 10, inertia_max=0.9, inertia_min=0.4) == pytest.approx(
            0.9 - 0.5 * np.arctan(4 * t / 10)
        )
    assert iba.paper_inertia_weight(10, 10, inertia_max=0.9, inertia_min=0.4) < 0.4


def test_inverse_cost_fitness_and_zero_floor_adaptation():
    utilities, mean = iga.population_utilities([1, 3, 7, None], mapping="inverse_cost")
    assert utilities == (1, 0.5, 0.25, None)
    assert mean == pytest.approx(7 / 12)
    assert iga.adaptive_rate(1, mean_utility=mean, floor=0, at_mean=0.7, below_mean=0.8) == 0
    assert iga.adaptive_rate(
        mean, mean_utility=mean, floor=0, at_mean=0.7, below_mean=0.8
    ) == pytest.approx(0.7)


def test_hybrid_runner_round_trip_order_and_saved_only_report(hybrid_file, tmp_path, monkeypatch):
    import json

    from iga_iba import experiments
    from iga_iba.report import render_report
    from iga_iba.results import load_experiment

    first_dir = experiments.run_experiment(hybrid_file, output_dir=tmp_path / "first")
    _, results, manifest = load_experiment(first_dir)
    assert len(results) == 6
    assert len({r.metadata["run_id"] for r in results}) == 6
    assert len({r.metadata["dataset_fingerprint"] for r in results}) == 1
    assert all(entry["status"] == "success" for entry in manifest["runs"])
    effective = json.loads((first_dir / "effective_config.json").read_text())
    assert effective["iga"]["mutation_probability"] == 1 / 52
    assert effective["iba"]["mutation_probability"] == 1 / 52
    assert effective["hybrid"]["bat_mutation"] == "best_guided_flip"
    for result in results:
        if result.metadata["algorithm"] == "hybrid":
            assert (
                sum(result.metadata["phase_evaluations"].values()) == result.metadata["evaluations"]
            )
            assert all("phase" in p.scores and "cycle" in p.scores for p in result.history)
            assert result.metadata["settings"]["iga"]["mutation_probability"] == 1 / 52
    hybrid_file.write_text(
        hybrid_file.read_text().replace('["iga", "iba", "hybrid"]', '["hybrid", "iba", "iga"]')
    )
    second_dir = experiments.run_experiment(hybrid_file, output_dir=tmp_path / "reverse")
    _, reverse, _ = load_experiment(second_dir)
    by_id = {r.metadata["run_id"]: r for r in reverse}
    for r in results:
        other = by_id[r.metadata["run_id"]]
        assert r.biclusters == other.biclusters
        assert [(p.evaluations, p.scores) for p in r.history] == [
            (p.evaluations, p.scores) for p in other.history
        ]

    def forbidden(*args, **kwargs):
        raise AssertionError("Saved-only report must never optimize")

    for cls in (experiments.IGA, experiments.IBA, experiments.HybridIGAIBA):
        monkeypatch.setattr(cls, "optimize", forbidden)
    report = render_report(first_dir)
    assert report.exists()
    assert len(list((first_dir / "figures").glob("*_heatmap.png"))) == 6


def test_hybrid_only_config_and_required_inactive_phase(hybrid_file):
    from iga_iba.config import load_config, resolved_settings

    text = hybrid_file.read_text().replace('["iga", "iba", "hybrid"]', '["hybrid"]')
    hybrid_file.write_text(text)
    cfg = load_config(hybrid_file)
    resolved = resolved_settings(cfg, (40, 12), algorithm="hybrid")
    assert resolved["initialization"] == "logistic"
    assert resolved["genetic_mutation"] == "swap_insertion"
    assert resolved["iga"]["mutation_probability"] == 1 / 52
    cfg.pop("iba")
    with pytest.raises(ValueError, match="requires both"):
        resolved_settings(cfg, (40, 12), algorithm="hybrid")
    hybrid_file.write_text(
        text.replace("iga_enabled = true", "iga_enabled = false").replace(
            "crossover_probability = 0.8", "crossover_probability = 2.0"
        )
    )
    with pytest.raises(ValueError):
        load_config(hybrid_file)


def test_hybrid_result_rejects_tampered_phase_totals(hybrid_file, tmp_path):
    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_results, validate_result

    output = run_experiment(hybrid_file, output_dir=tmp_path / "result")
    result = next(r for r in load_results(output) if r.metadata["algorithm"] == "hybrid")
    result.metadata["phase_evaluations"]["iba"] += 1
    with pytest.raises(ValueError, match="phase"):
        validate_result(result)


def test_actual_handoff_and_reachable_inertia_horizon(hybrid_config, monkeypatch):
    from iga_iba.algorithms import hybrid as module

    cfg = deepcopy(hybrid_config)
    cfg["max_evaluations"] = 17
    for name in ("iga", "iba"):
        cfg[name]["max_evaluations"] = 17
    data, _ = make_synthetic(seed=42)
    bat, genetic, inertia = module.bat_step, module.genetic_step, ba.inertia_weight
    previous = {}
    schedule_calls = []

    def observe_bat(pop, state, context, **kwargs):
        if kwargs["sweep"] == 2:
            assert pop is previous["generation"].population
            _, expected = module.apply_genetic_handoff(
                previous["population"],
                previous["bat"],
                previous["generation"],
                policy=cfg["state_policy"],
                loudness_initial=cfg["iba"]["loudness_initial"],
            )
            for key in ("velocities", "loudness", "pulse_rates"):
                np.testing.assert_array_equal(getattr(state, key), getattr(expected, key))
        bat(pop, state, context, **kwargs)
        previous["population"], previous["bat"] = pop, deepcopy(state)
        previous["masks"] = [mask.copy() for mask in pop.masks]
        previous["scores"] = list(pop.scores)

    def observe_genetic(pop, context, **kwargs):
        assert pop is previous["population"]
        for mask, expected in zip(pop.masks, previous["masks"], strict=True):
            np.testing.assert_array_equal(mask, expected)
        assert pop.scores == previous["scores"]
        result = genetic(pop, context, **kwargs)
        previous["generation"] = result
        return result

    def observe_inertia(sweep, total, **kwargs):
        schedule_calls.append((sweep, total))
        return inertia(sweep, total, **kwargs)

    monkeypatch.setattr(module, "bat_step", observe_bat)
    monkeypatch.setattr(module, "genetic_step", observe_genetic)
    monkeypatch.setattr(ba, "inertia_weight", observe_inertia)
    module.HybridIGAIBA(cfg).optimize(data, seed=0)
    assert schedule_calls == [(1, 2), (2, 2)]


def test_hybrid_input_unchanged_invalidity_and_generation_stop(hybrid_config, expression_data):
    from iga_iba.types import ExpressionData

    cfg = deepcopy(hybrid_config)
    cfg["max_generations"] = 1
    cfg["iga"]["max_generations"] = cfg["iba"]["max_generations"] = 1
    before = expression_data.values.copy()
    result = hybrid.HybridIGAIBA(cfg).optimize(expression_data, seed=4)
    assert result.metadata["stop_reason"] == "max_generations"
    assert result.metadata["evaluations"] == 16
    np.testing.assert_array_equal(expression_data.values, before)
    data = ExpressionData(
        np.ones_like(before), expression_data.gene_ids, expression_data.condition_ids
    )
    with pytest.raises(ValueError, match="no valid bicluster"):
        hybrid.HybridIGAIBA(cfg).optimize(data, seed=4)


def test_equation_four_uses_proposal_flip_and_best_fallback():
    mask = np.array([True, False, False, True])
    best = np.array([False, False, True, True])
    np.testing.assert_array_equal(
        iba.best_guided_mutation(mask, best, np.random.default_rng(0), probability=0), best
    )
    np.testing.assert_array_equal(
        iba.best_guided_mutation(mask, best, np.random.default_rng(0), probability=1), ~mask
    )

    class Draws:
        def random(self, shape):
            return np.array([0.1, 0.8, 0.2, 0.9])

    result = iba.best_guided_mutation(mask, best, Draws(), probability=0.5)
    np.testing.assert_array_equal(result, [False, False, True, True])
    assert not np.shares_memory(result, best)


def test_hybrid_phase_failure_is_isolated(hybrid_file, tmp_path, monkeypatch):
    from iga_iba import experiments
    from iga_iba.results import load_experiment

    def fail(*args, **kwargs):
        raise ValueError("controlled hybrid failure")

    monkeypatch.setattr(experiments.HybridIGAIBA, "optimize", fail)
    output = experiments.run_experiment(hybrid_file, output_dir=tmp_path / "partial")
    _, results, manifest = load_experiment(output)
    assert len(results) == 4
    failed = [entry for entry in manifest["runs"] if entry["status"] == "failed"]
    assert len(failed) == 2 and all(entry["algorithm"] == "hybrid" for entry in failed)


def test_logistic_initialization_is_seeded_and_repairs_duplicates(hybrid_config, expression_data):
    cfg = deepcopy(hybrid_config)
    cfg["initialization"] = "logistic"
    cfg["min_rows"], cfg["min_columns"] = 2, 4
    cfg["max_evaluations"] = 6
    for name in ("iga", "iba"):
        cfg[name].update(min_rows=2, min_columns=4, max_evaluations=6)
    first = hybrid.HybridIGAIBA(cfg).optimize(expression_data, seed=12)
    second = hybrid.HybridIGAIBA(cfg).optimize(expression_data, seed=12)
    assert first.biclusters == second.biclusters
    assert first.metadata["initial_unique_masks"] == 1
    assert first.metadata["evaluations"] == 6


def test_paper_roulette_probabilities_are_unshifted(monkeypatch, iga_config):
    class Draws:
        def choice(self, size, p):
            np.testing.assert_allclose(p, [4 / 7, 2 / 7, 1 / 7, 0])
            return 0

    assert iga.roulette_select([1, 0.5, 0.25, None], Draws(), offset=0) == 0


def test_swap_and_insertion_match_hand_computed_example():
    class Draws:
        def random(self):
            return 0

        def choice(self, *args, **kwargs):
            return np.array([0, 4])

    mask = np.array([1, 0, 1, 0, 0, 1], dtype=bool)
    np.testing.assert_array_equal(
        iga.permutation_mutation(mask, Draws(), 1, kind="swap"), [0, 0, 1, 0, 1, 1]
    )
    np.testing.assert_array_equal(
        iga.permutation_mutation(mask, Draws(), 1, kind="insertion"), [0, 1, 0, 0, 1, 1]
    )


def test_hybrid_can_recover_invalid_initial_population(hybrid_config, monkeypatch):
    from iga_iba.types import ExpressionData

    data = ExpressionData(
        np.array([[0.0, 0.0, 1.0, 2.0], [0.0, 0.0, 2.0, 4.0]]),
        ("g0", "g1"),
        ("c0", "c1", "c2", "c3"),
    )
    cfg = deepcopy(hybrid_config)
    cfg["initialization"], cfg["bat_mutation"] = "logistic", "best_guided_flip"
    bad = np.array([1, 1, 1, 1, 0, 0], dtype=bool)
    monkeypatch.setattr(
        hybrid, "logistic_masks", lambda size, length, rng: (bad.copy() for _ in range(size))
    )
    monkeypatch.setattr(
        ba, "best_guided_mutation", lambda mask, *args, **kwargs: np.ones_like(mask)
    )
    result = hybrid.HybridIGAIBA(cfg).optimize(data, seed=0)
    assert result.history[0].scores["valid_count"] == 0
    assert "best_cost" not in result.history[0].scores
    assert result.metadata["best_score"]["valid"]
    assert result.history[1].scores["best_cost"] > 0


def test_archive_survives_rejected_bat_then_genetic_replacement(
    hybrid_config, expression_data, monkeypatch
):
    from dataclasses import replace

    from iga_iba.algorithms import ba, base

    cfg = deepcopy(hybrid_config)
    cfg["max_evaluations"] = 16
    for name in ("iga", "iba"):
        cfg[name]["max_evaluations"] = 16
    original = base.score_bicluster
    counts = []

    def score(*args, **kwargs):
        counts.append(1)
        result = original(*args, **kwargs)
        return replace(result, cost=0.1 if len(counts) == 7 else 10.0)

    monkeypatch.setattr(base, "score_bicluster", score)
    monkeypatch.setattr(ba, "accept_candidate", lambda *args, **kwargs: False)
    result = hybrid.HybridIGAIBA(cfg).optimize(expression_data, seed=0)
    assert len(counts) == 16
    assert result.metadata["best_score"]["cost"] == 0.1
    assert result.history[-1].scores["mean_cost"] == 10
    assert result.history[-1].scores["best_cost"] == 0.1


def test_persistent_slots_preserve_bat_dynamics_across_full_genetic_replacement(
    hybrid_config, monkeypatch
):
    cfg = deepcopy(hybrid_config)
    cfg["state_policy"] = "retain_slots"
    cfg["iga"]["elite_count"] = 0
    cfg["max_evaluations"] = 19
    for name in ("iga", "iba"):
        cfg[name]["max_evaluations"] = 19
    previous = {}
    original = hybrid.bat_step
    calls = []

    def observe(pop, state, context, **kwargs):
        calls.append(kwargs["sweep"])
        if kwargs["sweep"] == 2:
            assert state is previous["state"]
            np.testing.assert_array_equal(state.velocities, previous["velocities"])
            np.testing.assert_array_equal(state.loudness, previous["loudness"])
            np.testing.assert_array_equal(state.pulse_rates, previous["pulse_rates"])
        original(pop, state, context, **kwargs)
        assert np.any(state.velocities)
        previous.update(
            state=state,
            velocities=state.velocities.copy(),
            loudness=state.loudness.copy(),
            pulse_rates=state.pulse_rates.copy(),
        )

    monkeypatch.setattr(hybrid, "bat_step", observe)
    data, _ = make_synthetic(seed=42)
    result = hybrid.HybridIGAIBA(cfg).optimize(data, seed=0)
    assert calls == [1, 2]
    assert result.metadata["settings"]["state_policy"] == "retain_slots"


@pytest.mark.parametrize(
    "cap,corruption", [(20, "truncate"), (100, "truncate"), (20, "stop_reason")]
)
def test_saved_hybrid_requires_terminal_schedule(hybrid_file, tmp_path, cap, corruption):
    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_results, validate_result

    csv = hybrid_file.parent / "data.csv"
    csv.write_text("gene_id,c0,c1,c2,c3\ng0,1,2,3,4\ng1,2,4,6,8\n", encoding="utf-8")
    text = (
        hybrid_file.read_text(encoding="utf-8")
        .replace('source = "synthetic"', 'source = "csv"')
        .replace('path = ""', 'path = "data.csv"')
        .replace("min_columns = 2", "min_columns = 4")
        .replace("max_evaluations = 20", f"max_evaluations = {cap}")
    )
    hybrid_file.write_text(text, encoding="utf-8")
    directory = run_experiment(hybrid_file, output_dir=tmp_path / "complete")
    result = next(r for r in load_results(directory) if r.metadata["algorithm"] == "hybrid")
    if corruption == "truncate":
        result.history.pop()
        result.metadata["evaluations"] = result.history[-1].evaluations
        totals = {"initialization": 6, "iba": 0, "iga": 0}
        previous = 6
        for point in result.history[1:]:
            totals["iba" if point.scores["phase"] == 1 else "iga"] += point.evaluations - previous
            previous = point.evaluations
        result.metadata["phase_evaluations"] = totals
    else:
        result.metadata["stop_reason"] = "max_generations"
    with pytest.raises(ValueError, match="terminal|stop reason"):
        validate_result(result)
