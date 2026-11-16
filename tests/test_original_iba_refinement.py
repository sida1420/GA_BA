from copy import deepcopy

import pytest

from iga_iba.config import resolved_settings
from iga_iba.hybrid_schedule import plan_hybrid_schedule


def test_refinement_grid_changes_only_declared_genetics_and_horizon(tmp_path):
    from scripts.study_original_iba_refinement import configurations, make_jobs

    arms = configurations(10000)
    assert set(arms) == {"iba_only", "iga_fixed_horizon", "iga_reachable_horizon"}
    fixed = deepcopy(arms["iga_fixed_horizon"])
    reachable = deepcopy(arms["iga_reachable_horizon"])
    assert fixed["iba"].pop("inertia_horizon") == 199
    assert fixed == reachable
    for shape in ((40, 12), (256, 23)):
        control = resolved_settings(arms["iba_only"], shape, algorithm="hybrid")
        enabled = resolved_settings(arms["iga_fixed_horizon"], shape, algorithm="hybrid")
        assert control["iba"] == enabled["iba"]
        assert control["initialization"] == enabled["initialization"] == "uniform"
        assert control["population_size"] == enabled["population_size"] == 50
        assert plan_hybrid_schedule(enabled).inertia_horizon == 199
        assert (
            plan_hybrid_schedule(
                resolved_settings(reachable, shape, algorithm="hybrid")
            ).inertia_horizon
            == 190
        )
    jobs = make_jobs(tmp_path, arms)
    assert len(jobs) == 12
    assert {
        job[2]["data"]["synthetic_seed"] for job in jobs if job[2]["data"]["source"] == "synthetic"
    } == {42, 73, 607}
    assert all(job[2]["experiment"]["seeds"] == [0, 11, 29] for job in jobs)


def test_phase_controls_preserve_full_bounded_clock_when_work_shrinks(tmp_path):
    from scripts.benchmark_optimizer_variants import trace_schedule_arm
    from scripts.study_original_iba_refinement import configurations, control_jobs

    config = configurations(1000)["iga_reachable_horizon"]
    config["experiment"]["seeds"] = [11]
    config["hybrid"].update(stagnation_sweeps=1, cooldown_sweeps=1)
    job = (tmp_path, "iga_reachable_horizon", config)
    directory = trace_schedule_arm(job)
    from iga_iba.results import load_experiment

    _, runs, _ = load_experiment(directory)
    full = runs[0]
    controls = control_jobs([job])
    assert len(controls) == 2
    bat_config = next(cfg for _, label, cfg in controls if label.endswith("_iba"))
    assert bat_config["search"]["max_evaluations"] < config["search"]["max_evaluations"]
    bat_settings = resolved_settings(bat_config, (40, 12), algorithm="hybrid")
    assert plan_hybrid_schedule(bat_settings).inertia_horizon == full.metadata["inertia_horizon"]
    for matched in controls:
        output = trace_schedule_arm(matched)
        _, results, _ = load_experiment(output)
        actual = results[0]
        phase = "iba" if matched[1].endswith("_iba") else "iga"
        assert (
            actual.metadata["phase_evaluations"][phase] == full.metadata["phase_evaluations"][phase]
        )
        assert actual.metadata["initialization_sha256"] == full.metadata["initialization_sha256"]


def test_refinement_rejects_too_small_budget():
    from scripts.study_original_iba_refinement import configurations

    with pytest.raises(ValueError, match="budget"):
        configurations(49)


@pytest.mark.parametrize("change", ["seeds", "budget", "settings", "fingerprint"])
def test_saved_report_rejects_trials_that_do_not_match_frozen_inputs(tmp_path, change):
    from iga_iba.results import load_experiment
    from scripts.benchmark_optimizer_variants import trace_schedule_arm
    from scripts.study_original_iba_refinement import configurations, validate_saved_job

    config = configurations(500)["iba_only"]
    config["experiment"]["seeds"] = [11]
    directory = trace_schedule_arm((tmp_path, "iba_only", config))
    data, _, manifest = load_experiment(directory)
    expected = deepcopy(config)
    spec = {"shape": list(data.values.shape), "fingerprint": manifest["dataset_fingerprint"]}
    validate_saved_job((tmp_path, "iba_only", expected), spec)
    if change == "seeds":
        expected["experiment"]["seeds"] = [0, 11, 29]
    elif change == "budget":
        expected["search"]["max_evaluations"] = 1000
        expected["iba"]["inertia_horizon"] = 19
    elif change == "settings":
        expected["iba"]["inertia_horizon"] = 199
    else:
        spec["fingerprint"] = "different_frozen_matrix"
    with pytest.raises(ValueError, match="frozen"):
        validate_saved_job((tmp_path, "iba_only", expected), spec)
    import json

    from scripts.study_original_iba_refinement import report

    (tmp_path / "study.json").write_text(json.dumps({"datasets": {"synthetic_42": spec}}))
    with pytest.raises(ValueError, match="frozen"):
        report(tmp_path, [(tmp_path, "iba_only", expected)], [])
    assert not (tmp_path / "comparison.csv").exists()
