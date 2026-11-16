import pytest

from iga_iba.algorithms import HybridIGAIBA
from iga_iba.config import load_config, resolved_settings
from iga_iba.results import load_experiment
from scripts.hybrid_ablation import ablation_configs, run_arm


def test_ablation_uses_one_common_horizon_and_changes_only_phase():
    hybrid, iba = ablation_configs(10000)
    assert hybrid["search"]["max_generations"] == iba["search"]["max_generations"] == 624
    assert iba["hybrid"].pop("iga_enabled") is False
    assert hybrid["hybrid"].pop("iga_enabled") is True
    assert iba == hybrid
    assert ablation_configs(8016)[0]["search"]["max_generations"] == 500


def test_ablation_counts_evaluated_duplicates_and_matches_initialization(tmp_path):
    reports = []
    for name, config in zip(("hybrid", "iba_only"), ablation_configs(64), strict=True):
        config["experiment"]["seeds"] = [11]
        directory = run_arm((tmp_path, name, config))
        saved = load_config(tmp_path / f"{name}.toml")
        assert saved["hybrid"]["iga_enabled"] is (name == "hybrid")
        data, runs, _ = load_experiment(directory)
        (result,) = runs
        meta = result.metadata
        phases = meta["phase_diagnostics"]
        assert sum(row["evaluations"] for row in phases.values()) == 64
        assert all(0 <= row["duplicates"] <= row["evaluations"] for row in phases.values())
        assert phases["iga"]["evaluations"] == (16 if name == "hybrid" else 0)
        assert phases["initialization"]["duplicates"] == 16 - meta["initial_unique_masks"]
        expected = HybridIGAIBA(resolved_settings(saved, data.values.shape, algorithm="hybrid"))
        direct = expected.optimize(data, seed=11)
        assert result.biclusters == direct.biclusters
        assert [(p.evaluations, p.scores) for p in result.history] == [
            (p.evaluations, p.scores) for p in direct.history
        ]
        reports.append(result)
    assert reports[0].history[0].scores == reports[1].history[0].scores
    assert reports[0].history[1].scores == reports[1].history[1].scores


def test_mean_convergence_aligns_the_evaluation_grid_for_adaptive_phases():
    from iga_iba.types import ProgressRecord
    from scripts.benchmark_optimizer_variants import mean_convergence

    def record(work, cost, phase):
        return ProgressRecord(work, 0.0, {"best_cost": cost, "phase": phase})

    histories = [
        [record(16, 2.0, 0), record(32, 1.8, 1), record(48, 1.5, 2)],
        [record(16, 2.2, 0), record(40, 1.9, 2), record(48, 1.7, 1)],
    ]
    averages, gains = mean_convergence(histories)
    assert list(averages) == [16, 32, 40, 48]
    assert list(averages.values()) == pytest.approx([2.1, 2.0, 1.85, 1.6])
    assert gains == [40, 48]


def test_handoff_trace_captures_retained_bats_and_the_next_sweep(tmp_path):
    from scripts.benchmark_optimizer_variants import following_bat_sweeps, trace_schedule_arm

    config, _ = ablation_configs(64)
    config["experiment"]["seeds"] = [11]
    config["hybrid"]["state_policy"] = "retain_bat_population"
    output = trace_schedule_arm((tmp_path, "keep_bats", config), trace_handoffs=True)
    _, (result,), _ = load_experiment(output)
    trace = result.metadata["phase_diagnostics_trace"]
    transfer = trace[2]["handoff"]
    assert transfer["changed_slots"] == transfer["reset_state_slots"] == 0
    assert transfer["population_before"] == transfer["population_after"]
    assert transfer["best_before"] == transfer["best_after"]
    assert following_bat_sweeps(trace) == [trace[3]]
    assert trace[3]["phase"] == 1 and trace[3]["end"] - trace[3]["start"] == 16
    assert result.metadata["evaluations"] == 64


def test_handoff_trace_records_state_reset_from_a_common_prefix(tmp_path):
    from types import SimpleNamespace

    from scripts.benchmark_optimizer_variants import (
        assert_first_handoff_prefix,
        handoff_diagnostics,
        trace_schedule_arm,
    )

    traces = []
    results = []
    for policy in ("retain_slots", "retain_survivors_reset_new"):
        config, _ = ablation_configs(64)
        config["experiment"]["seeds"] = [11]
        config["hybrid"]["state_policy"] = policy
        output = trace_schedule_arm((tmp_path, policy, config), trace_handoffs=True)
        _, (result,), _ = load_experiment(output)
        results.append(result)
        traces.append(result.metadata["phase_diagnostics_trace"])
    slots, reset = traces
    assert_first_handoff_prefix(reset, slots)
    assert slots[2]["handoff"]["reset_state_slots"] == 0
    assert reset[2]["handoff"]["reset_state_slots"] == 16
    assert slots[2]["handoff"]["population_after"] == reset[2]["handoff"]["population_after"]
    control = SimpleNamespace(metadata={"seed": 11, "phase_diagnostics_trace": [{"phase": 1}]})
    notes = handoff_diagnostics(
        {
            "synthetic": {
                "fixed": [results[0]],
                "fixed_archive_retain_slots": [results[0]],
                "fixed_archive_reset_new_bats": [results[1]],
                "fixed_archive_retain_slots_matched_iba": [control],
            }
        }
    )
    assert sum(line.startswith("| synthetic |") for line in notes) == 2


def test_handoff_prefix_replay_verifies_scored_children_and_next_bat_acceptance(tmp_path):
    from scripts.benchmark_optimizer_variants import trace_schedule_arm
    from scripts.diagnose_handoff import replay_prefix

    config, _ = ablation_configs(64)
    config["experiment"]["seeds"] = [11]
    config["hybrid"]["state_policy"] = "retain_bat_population"
    output = trace_schedule_arm((tmp_path, "keep_bats", config), trace_handoffs=True)
    observation = replay_prefix((output, 11))
    assert observation["checkpoints_verified"] == 4
    assert (
        observation["transfer"]["population_before"] == observation["transfer"]["population_after"]
    )
    assert len(observation["generation_population"]) == 64
    assert observation["next_bat"]["evaluations"] == 16
    assert len(observation["next_bat"]["candidate_costs"]) == 16
    assert 0 <= observation["next_bat"]["accepted"] <= 16


def test_following_bat_sweeps_only_pairs_the_immediate_previous_handoff():
    from scripts.benchmark_optimizer_variants import following_bat_sweeps

    trace = [
        {"phase": 0},
        {"phase": 1},
        {"phase": 2, "handoff": {}},
        {"phase": 2, "handoff": {}},
        {"phase": 1},
        {"phase": 1},
        {"phase": 2, "handoff": {}},
    ]
    assert following_bat_sweeps(trace) == [trace[4]]
