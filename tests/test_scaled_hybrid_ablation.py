from copy import deepcopy

import pytest

from iga_iba.results import load_experiment
from scripts.study_hybrid_mutation_scaling import configurations, run_job


def test_bat_only_controls_keep_scaled_settings_and_exact_work_at_partial_sweep(tmp_path):
    from scripts.study_scaled_hybrid_ablation import bat_only_config, run_control, verify_pair

    config = configurations()["scaled_hybrid"]
    config["search"]["max_evaluations"] = 500
    config["experiment"]["seeds"] = [11]
    before = deepcopy(config)

    def saved(path):
        return load_experiment(path)[1][0]

    enabled = saved(run_job((tmp_path, "scaled_hybrid", config)))
    work = enabled.metadata["phase_evaluations"]
    budget = work["initialization"] + work["iba"]
    assert 32 < budget < 500 and budget % 32
    full_cfg = bat_only_config(config, "bat_only", 500, [11])
    matched_cfg = bat_only_config(config, "matched_bat", budget, [11])
    full = saved(run_control((tmp_path, "bat_only", full_cfg), [budget]))
    matched = saved(run_control((tmp_path, "matched_bat", matched_cfg), []))

    assert config == before
    assert full.metadata["evaluations"] == 500
    assert matched.metadata["evaluations"] == budget
    assert full.metadata["settings"]["iba"] == enabled.metadata["settings"]["iba"]
    assert matched.metadata["settings"]["iba"] == {
        **enabled.metadata["settings"]["iba"],
        "max_evaluations": budget,
    }
    assert all(r.metadata["inertia_horizon"] == 624 for r in (enabled, full, matched))
    verify_pair(enabled, full, matched)
    full.metadata["matched_archive"][str(budget)]["cost"] += 1
    with pytest.raises(ValueError, match="exact budget"):
        verify_pair(enabled, full, matched)
