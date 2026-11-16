from copy import deepcopy

import pytest

from iga_iba.config import resolved_settings
from scripts import tune_optimizer_variants as tuner


def test_retuning_grid_preserves_common_budget_horizon_and_active_operators():
    protocol = tuner.read_protocol()
    candidates, references = tuner.configurations(protocol)
    assert len(candidates) == 12
    assert set(references) == {
        "current_hybrid",
        "tuned_iga",
        "tuned_iba",
        "wu_iba",
        "wu_iba_bit_flip",
    }
    assert candidates == tuner.configurations(protocol)[0]
    populations = set()
    for config in candidates.values():
        for cap in (2000, 5000, 10000):
            trial = deepcopy(config)
            trial["search"]["max_evaluations"] = cap
            settings = resolved_settings(trial, (256, 23), algorithm="hybrid")
            assert settings["iga"]["max_evaluations"] == settings["iba"]["max_evaluations"] == cap
            assert settings["iba"]["inertia_horizon"] == 624
            assert settings["genetic_parent_policy"] == "archive_roulette"
            populations.add(settings["population_size"])
    assert populations == {16, 32, 50}


def test_selection_uses_the_best_reference_mean_and_gives_matrices_equal_weight():
    rows = []
    for seed, a, b in [(0, 1.0, 3.0), (11, 3.0, 1.0)]:
        rows.extend(
            [
                {"dataset": "x", "arm": "ref_a", "seed": seed, "cost": a},
                {"dataset": "x", "arm": "ref_b", "seed": seed, "cost": b},
                {"dataset": "x", "arm": "candidate", "seed": seed, "cost": 1.5},
            ]
        )
    for seed in (0, 11, 19, 29):
        rows.extend(
            [
                {"dataset": "y", "arm": "ref_a", "seed": seed, "cost": 2.0},
                {"dataset": "y", "arm": "ref_b", "seed": seed, "cost": 3.0},
                {"dataset": "y", "arm": "candidate", "seed": seed, "cost": 2.5},
            ]
        )
    assert tuner.relative_gains(rows, ["candidate"], ["ref_a", "ref_b"]) == {
        "candidate": pytest.approx(0.0)
    }
    rows.pop()
    with pytest.raises(ValueError, match="paired"):
        tuner.relative_gains(rows, ["candidate"], ["ref_a", "ref_b"])


def test_selected_config_round_trips_measured_final_budget(tmp_path):
    protocol = tuner.read_protocol()
    candidates, _ = tuner.configurations(protocol)
    template = candidates["stagnation_reset_p32"]
    path = tmp_path / "experimental.toml"
    tuner.export_candidate(path, "stagnation_reset_p32", template, protocol)
    from iga_iba.config import load_config

    restored = load_config(path)
    expected = deepcopy(template)
    expected["search"]["max_evaluations"] = 10000
    assert resolved_settings(restored, (40, 12), algorithm="hybrid") == resolved_settings(
        expected, (40, 12), algorithm="hybrid"
    )
    assert restored["experiment"]["algorithms"] == ["hybrid"]


def test_resume_rejects_an_artifact_from_a_different_method(tmp_path):
    from scripts.hybrid_ablation import ablation_configs, run_arm

    config, _ = ablation_configs(64)
    config["experiment"]["seeds"] = [11]
    job = (tmp_path, "run", config)
    output = run_arm(job)
    assert tuner.completed_job(job) == output
    requested = deepcopy(config)
    requested["experiment"]["algorithms"] = ["iga"]
    with pytest.raises(ValueError, match="algorithm"):
        tuner.completed_job((tmp_path, "run", requested))


def test_selection_rejects_mixed_versions_of_a_matrix():
    rows = [
        {
            "dataset": "x",
            "arm": "candidate",
            "seed": 0,
            "cost": 1.5,
            "dataset_fingerprint": "before",
        },
        {
            "dataset": "x",
            "arm": "reference",
            "seed": 0,
            "cost": 2.0,
            "dataset_fingerprint": "after",
        },
    ]
    with pytest.raises(ValueError, match="fingerprint"):
        tuner.relative_gains(rows, ["candidate"], ["reference"])


def test_resume_preserves_and_retries_an_interrupted_job(tmp_path):
    import json

    from scripts.hybrid_ablation import ablation_configs, run_arm

    config, _ = ablation_configs(64)
    config["experiment"]["seeds"] = [11, 29]
    job = (tmp_path, "run", config)
    output = run_arm(job)
    manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
    manifest["runs"] = manifest["runs"][:1]
    (output / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    assert tuner.completed_job(job, recover=True) is None
    assert not output.exists()
    (backup,) = list(tmp_path.glob("run.incomplete_*"))
    assert (backup / "manifest.json").is_file()
    rerun = run_arm(job)
    assert tuner.completed_job(job) == rerun


def test_resume_compares_csv_paths_after_platform_normalization(tmp_path):
    from scripts.hybrid_ablation import ablation_configs, run_arm

    data = tmp_path / "expression.csv"
    data.write_text("gene_id,c0,c1,c2,c3\ng0,1,2,3,4\ng1,2,4,6,8\n", encoding="utf-8")
    config, _ = ablation_configs(64)
    config["experiment"]["seeds"] = [11]
    config["data"].update(source="csv", path=data.as_posix())
    job = (tmp_path, "real", config)
    output = run_arm(job)
    assert tuner.completed_job(job) == output
