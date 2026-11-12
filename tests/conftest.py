from pathlib import Path

import numpy as np
import pytest

from iga_iba.types import ExpressionData


@pytest.fixture
def expression_data():
    return ExpressionData(
        np.array([[1.0, 2.0, 3.0, 4.0], [2.0, 4.0, 6.0, 8.0]]),
        ("g0", "g1"),
        ("c0", "c1", "c2", "c3"),
    )


@pytest.fixture
def ga_config():
    return {
        "population_size": 6,
        "tournament_size": 3,
        "elite_count": 1,
        "max_generations": 5,
        "max_evaluations": 25,
        "crossover_probability": 0.8,
        "mutation_probability": 0.1,
        "min_rows": 2,
        "min_columns": 2,
        "m1": 1.0,
        "m2": 10.0,
        "variance_epsilon": 1e-12,
    }


@pytest.fixture
def iga_config(ga_config):
    return {
        **ga_config,
        "selection": "tournament",
        "crossover": "one_point",
        "adaptive_crossover": True,
        "adaptive_mutation": True,
    }


@pytest.fixture
def ga_iga_config(small_config):
    original = small_config.read_text(encoding="utf-8")
    ga_section = original.split("[ga]\n", 1)[1].split("\n[", 1)[0].strip()
    comparison = original.replace('algorithms = ["ga"]', 'algorithms = ["ga", "iga"]')
    small_config.write_text(
        comparison
        + f"\n[iga]\n{ga_section}\nadaptive_crossover = true\nadaptive_mutation = true\n",
        encoding="utf-8",
    )
    return small_config


@pytest.fixture
def ba_config():
    return {
        "population_size": 6,
        "max_generations": 5,
        "max_evaluations": 25,
        "min_rows": 2,
        "min_columns": 2,
        "m1": 1.0,
        "m2": 10.0,
        "variance_epsilon": 1e-12,
        "transfer": "v_atan",
        "local_search": "best_sparse_flip",
        "frequency_min": 0.0,
        "frequency_max": 2.0,
        "velocity_limit": 6.0,
        "loudness_initial": 0.9,
        "pulse_rate_max": 0.5,
        "alpha": 0.9,
        "gamma": 0.9,
    }


@pytest.fixture
def iba_config(ba_config):
    return {
        **ba_config,
        "inertia_schedule": "arctan_decay",
        "inertia_max": 0.9,
        "inertia_min": 0.4,
        "mutation_probability": 1 / 52,
    }


@pytest.fixture
def ba_iba_config(mixed_config):
    text = mixed_config.read_text(encoding="utf-8").replace(
        'algorithms = ["ga", "ba"]', 'algorithms = ["ba", "iba"]'
    )
    start, end = text.index("[ga]"), text.index("[objective]")
    text = text[:start] + text[end:]
    ba_section = text.split("[ba]\n", 1)[1].rstrip()
    mixed_config.write_text(
        text + f'\n[iba]\n{ba_section}\ninertia_schedule = "arctan_decay"\n'
        'inertia_max = 0.9\ninertia_min = 0.4\nmutation_probability = "auto"\n',
        encoding="utf-8",
    )
    return mixed_config


@pytest.fixture
def mixed_config(small_config):
    text = small_config.read_text(encoding="utf-8").replace(
        'algorithms = ["ga"]', 'algorithms = ["ga", "ba"]'
    )
    text += """
[ba]
transfer = "v_atan"
local_search = "best_sparse_flip"
frequency_min = 0.0
frequency_max = 2.0
velocity_limit = 6.0
loudness_initial = 0.9
pulse_rate_max = 0.5
alpha = 0.9
gamma = 0.9
"""
    small_config.write_text(text, encoding="utf-8")
    return small_config


@pytest.fixture
def small_config(tmp_path):
    text = (Path(__file__).parents[1] / "config.toml").read_text(encoding="utf-8")
    # Written config is the user's runnable baseline; tests reduce only the work budget.
    text = text.replace("population_size = 50", "population_size = 6")
    text = text.replace("max_generations = 200", "max_generations = 2")
    text = text.replace("max_evaluations = 10000", "max_evaluations = 20")
    text = text.replace("seeds = [0, 1, 2, 3, 4]", "seeds = [0, 1]")
    path = tmp_path / "config.toml"
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def completed_mixed_experiment(tmp_path_factory):
    import os
    import subprocess
    import sys

    root = tmp_path_factory.mktemp("mixed_cli")
    text = (Path(__file__).parents[1] / "configs/ga_ba_baseline.toml").read_text()
    for old, new in (
        ("population_size = 50", "population_size = 6"),
        ("max_generations = 500", "max_generations = 2"),
        ("max_evaluations = 10000", "max_evaluations = 20"),
        ("seeds = [0, 1, 2, 3, 4]", "seeds = [0, 1]"),
    ):
        text = text.replace(old, new)
    config = root / "config.toml"
    config.write_text(text)
    output = root / "experiment"
    result = subprocess.run(
        [sys.executable, "-m", "iga_iba", "run", "--config", str(config), "--output", str(output)],
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
        env={**os.environ, "MPLBACKEND": "Agg"},
    )
    assert result.returncode == 0, result.stderr
    assert "4/4 successful runs" in result.stdout
    return output


@pytest.fixture
def shared_results(expression_data, ga_config):
    """Hand-checked plotting fixtures, not outputs of biological experiments."""
    from copy import deepcopy

    from iga_iba.results import dataset_fingerprint
    from iga_iba.types import Bicluster, OptimizationResult, ProgressRecord

    objective = {
        "name": "pearson_size_v1",
        "direction": "minimize",
        "m1": 1.0,
        "m2": 10.0,
        "dispersion": "pairwise_std_ddof0",
        "variance_epsilon": 1e-12,
    }
    score = {
        "cost": 3.0,
        "mean_correlation": 1.0,
        "correlation_std": 0.0,
        "gene_penalty": 0.5,
        "condition_penalty": 2.5,
        "gene_count": 2,
        "condition_count": 4,
        "valid": True,
        "reason": None,
    }
    first = OptimizationResult(
        [Bicluster((0, 1), (0, 1, 2, 3))],
        [
            ProgressRecord(6, 0.1, {"valid_count": 6.0, "best_cost": 5.5}),
            ProgressRecord(10, 0.4, {"valid_count": 6.0, "best_cost": 3.0}),
            ProgressRecord(25, 1.0, {"valid_count": 6.0, "best_cost": 3.0}),
        ],
        {
            "schema_version": 1,
            "run_id": "ga_seed_0",
            "algorithm": "ga",
            "seed": 0,
            "dataset_id": "fixture",
            "dataset_shape": [2, 4],
            "dataset_fingerprint": dataset_fingerprint(expression_data),
            "objective": objective,
            "best_score": score,
            "evaluations": 25,
            "elapsed_seconds": 1.1,
            "settings": ga_config,
            "stop_reason": "max_evaluations",
            "metrics": {},
        },
    )
    second = deepcopy(first)
    second.metadata.update(seed=1, run_id="ga_seed_1", evaluations=20)
    second.history = [
        ProgressRecord(8, 0.1, {"valid_count": 6.0, "best_cost": 5.5}),
        ProgressRecord(20, 1.0, {"valid_count": 6.0, "best_cost": 3.0}),
    ]
    third = deepcopy(first)
    third.metadata.update(algorithm="ba", run_id="ba_seed_0")
    return [first, second, third]


@pytest.fixture
def hybrid_file(ba_iba_config):
    text = ba_iba_config.read_text(encoding="utf-8").replace(
        'algorithms = ["ba", "iba"]', 'algorithms = ["iga", "iba", "hybrid"]'
    )
    text += """
[iga]
selection = "roulette"
tournament_size = 3
crossover = "two_point"
crossover_probability = 0.8
mutation = "bit_flip"
mutation_probability = "auto"
elite_count = 0
adaptive_crossover = true
adaptive_mutation = true
crossover_floor_ratio = 0.0
mutation_floor_ratio = 0.0

[hybrid]
schedule = "iba_then_iga"
initialization = "logistic"
state_policy = "retain_survivors_reset_new"
iba_enabled = true
iga_enabled = true
"""
    ba_iba_config.write_text(text, encoding="utf-8")
    return ba_iba_config
