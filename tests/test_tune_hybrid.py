import json

from iga_iba.config import load_config, resolved_settings
from scripts import tune_hybrid as tuner


def test_candidate_space_covers_all_parameters_and_preserves_mechanisms():
    candidates = tuner.configurations()
    assert candidates == tuner.configurations()
    assert (
        len(
            {
                json.dumps(c, sort_keys=True)
                for n, c in candidates.items()
                if n not in tuner.REFERENCES or n == "current_hybrid"
            }
        )
        == len(candidates) - 2
    )
    resolved = []
    for name, overrides in candidates.items():
        settings = tuner.settings_for(name, overrides, budget=10000)
        if name in tuner.REFERENCES and name != "current_hybrid":
            continue
        assert settings["initialization"] == "logistic"
        assert settings["state_policy"] == "retain_slots"
        assert settings["genetic_mutation"] == "swap_insertion"
        assert settings["fitness_mapping"] == "inverse_cost"
        assert settings["bat_mutation"] == "best_guided_flip"
        for phase in ("iga", "iba"):
            for key in (
                "population_size",
                "max_generations",
                "max_evaluations",
                "m1",
                "m2",
                "min_rows",
                "min_columns",
            ):
                assert settings[phase][key] == settings[key]
        iga = settings["iga"]
        assert iga["adaptive_crossover"] and iga["adaptive_mutation"]
        assert iga["crossover_floor_ratio"] == iga["mutation_floor_ratio"] == 0
        assert 0 < iga["crossover_at_mean_ratio"] < 1
        assert 0 < iga["mutation_at_mean_ratio"] < 1
        cost = 2 * settings["population_size"] - iga["elite_count"]
        assert settings["population_size"] + settings["max_generations"] * cost >= 10000
        resolved.append(settings)
    for phase, keys in tuner.SPACE.items():
        for key in keys:
            values = {s[key] if phase == "search" else s[phase][key] for s in resolved}
            assert len(values) > 1, (phase, key)


def test_trial_counts_exact_budget_and_is_seeded():
    first = tuner.run(("current_hybrid", {}, 42, 0, 100))
    second = tuner.run(("current_hybrid", {}, 42, 0, 100))
    assert first["evaluations"] == 100
    assert first["final_cost"] == second["final_cost"]
    assert first["cell_jaccard"] == second["cell_jaccard"]


def test_exported_config_round_trips_exact_measured_settings(tmp_path):
    candidates = tuner.configurations()
    chosen = next(name for name in candidates if name.startswith("joint_"))
    target = tmp_path / "tuned.toml"
    tuner.export_config(target, chosen, candidates[chosen])
    loaded = resolved_settings(load_config(target), (40, 12), algorithm="hybrid")
    expected = tuner.settings_for(chosen, candidates[chosen], budget=10000)
    assert loaded == expected
    assert load_config(target)["experiment"]["algorithms"] == ["hybrid"]
    assert load_config(target)["experiment"]["output_dir"] == str(
        (tuner.ROOT / "results/hybrid_tuning/tuned_comparison").resolve()
    )
