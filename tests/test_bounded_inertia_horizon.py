"""A declared bat clock must survive workload changes."""

from copy import deepcopy
from pathlib import Path

import pytest

from iga_iba.algorithms import hybrid, iba
from iga_iba.config import load_config, resolved_settings, validate_iba_settings
from iga_iba.data import make_synthetic
from iga_iba.hybrid_schedule import plan_hybrid_schedule

CONFIG = Path(__file__).resolve().parents[1] / "configs/hybrid_original_iba_parity.toml"


@pytest.mark.parametrize("algorithm", ["iba", "hybrid"])
def test_explicit_bounded_horizon_reaches_the_real_bat_callback(monkeypatch, algorithm):
    config = load_config(CONFIG)
    config["search"]["max_evaluations"] = 137
    config["iba"]["inertia_horizon"] = 199
    observed = []
    formula = iba.inertia_weight

    def record(sweep, total, **kwargs):
        observed.append((sweep, total))
        return formula(sweep, total, **kwargs)

    monkeypatch.setattr(iba, "inertia_weight", record)
    data, _ = make_synthetic(seed=73)
    optimizer = iba.IBA if algorithm == "iba" else hybrid.HybridIGAIBA
    result = optimizer(resolved_settings(config, data.values.shape, algorithm=algorithm)).optimize(
        data, seed=11
    )
    assert observed == [(1, 199), (2, 199)]
    assert result.metadata["evaluations"] == 137
    if algorithm == "hybrid":
        assert result.metadata["inertia_horizon"] == 199


@pytest.mark.parametrize("schedule", ["iba_then_iga", "stagnation_iba_iga"])
def test_enabled_hybrid_preserves_bounded_horizon_and_rejects_short_clock(schedule):
    config = load_config(CONFIG)
    config["search"]["max_evaluations"] = 500
    config["iba"]["inertia_horizon"] = 199
    config["hybrid"].update(iga_enabled=True, schedule=schedule)
    settings = resolved_settings(config, (40, 12), algorithm="hybrid")
    assert plan_hybrid_schedule(settings).inertia_horizon == 199
    bad = deepcopy(config)
    bad["iba"]["inertia_horizon"] = 1
    with pytest.raises(ValueError, match="inertia_horizon"):
        resolved_settings(bad, (40, 12), algorithm="hybrid")


@pytest.mark.parametrize("horizon", [0, -1, True, 1.5])
def test_bounded_horizon_rejects_nonpositive_or_noninteger_values(iba_config, horizon):
    with pytest.raises(ValueError, match="inertia_horizon"):
        validate_iba_settings({**iba_config, "inertia_horizon": horizon})


def test_fixed_inertia_rejects_an_unused_horizon(iba_config):
    with pytest.raises(ValueError, match="inertia_horizon"):
        validate_iba_settings({**iba_config, "inertia_schedule": "fixed", "inertia_horizon": 199})


def test_bounded_horizon_saved_result_round_trip(tmp_path):
    import json

    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_experiment

    config = load_config(CONFIG)
    config["search"]["max_evaluations"] = 137
    config["experiment"]["seeds"] = [11]
    config["iba"]["inertia_horizon"] = 199
    path = tmp_path / "horizon.toml"
    lines = []
    for section, values in config.items():
        lines.append(f"[{section}]")
        lines.extend(f"{key} = {json.dumps(value)}" for key, value in values.items())
    path.write_text("\n".join(lines), encoding="utf-8")
    data, runs, _ = load_experiment(run_experiment(path, output_dir=tmp_path / "saved"))
    assert len(runs) == 2
    assert runs[0].biclusters == runs[1].biclusters
    assert runs[0].metadata["best_score"] == runs[1].metadata["best_score"]
    assert all(
        r.metadata["settings"].get(
            "inertia_horizon", r.metadata["settings"].get("iba", {}).get("inertia_horizon")
        )
        == 199
        for r in runs
    )
    assert data.values.shape == (40, 12)
