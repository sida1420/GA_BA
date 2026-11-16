from copy import deepcopy
from types import SimpleNamespace

import pytest


def test_support_edit_profile_changes_only_the_child_edit_probability():
    from scripts.study_original_iba_refinement import configurations

    arms = configurations(10000, comparison="support_edit")
    assert set(arms) == {"iba_only", "iga_fixed_horizon", "iga_support_edit25"}
    candidate = deepcopy(arms["iga_support_edit25"])
    assert candidate["hybrid"].pop("support_edit_probability") == 0.25
    assert candidate == arms["iga_fixed_horizon"]
    assert candidate["iba"] == arms["iba_only"]["iba"]
    assert candidate["iba"]["inertia_horizon"] == 199
    assert configurations(10000) == configurations(10000, comparison="clock")


def test_support_edit_controls_include_both_phases_and_keep_the_edit_rule(tmp_path):
    from scripts.benchmark_optimizer_variants import trace_schedule_arm
    from scripts.study_original_iba_refinement import configurations, control_jobs

    arms = configurations(500, comparison="support_edit")
    jobs = []
    for label in ("iga_fixed_horizon", "iga_support_edit25"):
        config = arms[label]
        config["experiment"]["seeds"] = [11]
        job = (tmp_path, label, config)
        trace_schedule_arm(job)
        jobs.append(job)
    controls = control_jobs(jobs)
    assert len(controls) == 4
    bat = next(c for _, label, c in controls if label == "iga_support_edit25_matched_iba")
    genetic = next(c for _, label, c in controls if label == "iga_support_edit25_matched_iga")
    assert "support_edit_probability" not in bat["hybrid"]
    assert bat["iba"]["inertia_horizon"] == 9
    assert genetic["hybrid"]["support_edit_probability"] == 0.25
    assert genetic["hybrid"]["iga_enabled"] and not genetic["hybrid"]["iba_enabled"]


def test_support_edit_statistics_use_paired_permutation_reference():
    from scripts.study_original_iba_refinement import summarize

    def run(cost, recovery, seed):
        return SimpleNamespace(
            metadata={
                "seed": seed,
                "best_score": {
                    "cost": cost,
                    "gene_count": 3,
                    "condition_count": 4,
                    "mean_correlation": 0.5,
                    "correlation_std": 0.1,
                    "gene_penalty": 1 / 3,
                    "condition_penalty": 2.5,
                },
                "metrics": {"cell_jaccard": {"value": recovery}},
                "inertia_horizon": 199,
                "phase_diagnostics": {
                    p: {"evaluations": 100, "duplicates": 50, "improvements": 1, "cost_gain": 0.1}
                    for p in ("iba", "iga")
                },
                "phase_diagnostics_trace": [
                    {"phase": 1, "novel_valid": 50},
                    {"phase": 2, "novel_valid": 50},
                ],
            }
        )

    arms = {
        name: [
            run(cost, recovery, seed)
            for cost, recovery, seed in zip(costs, recoveries, (0, 11), strict=True)
        ]
        for name, costs, recoveries in (
            ("iba_only", (10, 20), (0.2, 0.3)),
            ("iga_fixed_horizon", (8, 16), (0.6, 0.6)),
            ("iga_support_edit25", (6, 15), (0.7, 0.6)),
            ("iga_fixed_horizon_matched_iba", (9, 17), (0.2, 0.3)),
            ("iga_fixed_horizon_matched_iga", (10, 15), (0.2, 0.3)),
            ("iga_support_edit25_matched_iba", (7, 18), (0.2, 0.3)),
            ("iga_support_edit25_matched_iga", (9, 14), (0.2, 0.3)),
        )
    }
    rows, effects = summarize({"synthetic_case": arms}, candidate="iga_support_edit25")
    candidate = next(r for r in rows if r["arm"] == "iga_support_edit25")
    assert candidate["relative_gain_vs_permutation"] == pytest.approx(0.125)
    assert candidate["paired_mean_cost_gain_vs_permutation"] == 1.5
    assert (
        candidate["wins_vs_permutation"],
        candidate["ties_vs_permutation"],
        candidate["losses_vs_permutation"],
    ) == (2, 0, 0)
    assert candidate["mean_recovery_gain_vs_permutation"] == pytest.approx(0.05)
    assert candidate["mean_matched_phase_cost_gain"] == 0
    assert effects[0]["support_edit_gain_vs_permutation"] == pytest.approx(0.125)
