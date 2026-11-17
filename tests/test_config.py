import pytest

from iga_iba.config import load_config


def test_config_resolves_relative_paths_and_validates(small_config):
    cfg = load_config(small_config)
    assert cfg["ga"]["mutation_probability"] == "auto"
    assert cfg["experiment"]["output_dir"] == str(small_config.parent / "results/ga_baseline")


@pytest.mark.parametrize(
    "old,new",
    [
        ("crossover_probability = 0.8", "crossover_probability = 1.1"),
        ("max_evaluations = 20", "max_evaluations = 1"),
        ("seeds = [0, 1]", "seeds = [0, 0]"),
        ('algorithms = ["ga"]', 'algorithms = ["ba"]'),
        ("tournament_size = 3", "tournamnt_size = 3"),
        ('dispersion = "pairwise_std_ddof0"', 'dispersion = "unknown"'),
    ],
)
def test_bad_config_rejected(small_config, old, new):
    small_config.write_text(small_config.read_text().replace(old, new), encoding="utf-8")
    with pytest.raises(ValueError):
        load_config(small_config)


def test_mixed_settings_resolve_by_algorithm(mixed_config):
    from iga_iba.config import resolved_settings

    cfg = load_config(mixed_config)
    ga = resolved_settings(cfg, (40, 12))
    ba = resolved_settings(cfg, (40, 12), algorithm="ba")
    assert ga["mutation_probability"] == 1 / 52
    assert ba["frequency_max"] == 2.0 and ba["population_size"] == 6
    assert "tournament_size" not in ba and "mutation_probability" not in ba


def test_ba_only_does_not_require_ga_section(mixed_config):
    import re

    from iga_iba.config import resolved_settings

    text = mixed_config.read_text().replace('algorithms = ["ga", "ba"]', 'algorithms = ["ba"]')
    text = re.sub(r"\[ga\]\n.*?(?=\[objective\])", "", text, flags=re.DOTALL)
    mixed_config.write_text(text)
    cfg = load_config(mixed_config)
    assert "ga" not in cfg
    assert resolved_settings(cfg, (40, 12), algorithm="ba")["loudness_initial"] == 0.9


@pytest.mark.parametrize(
    "old,new",
    [
        ('algorithms = ["ga", "ba"]', "algorithms = []"),
        ('algorithms = ["ga", "ba"]', 'algorithms = ["ba", "ba"]'),
        ('algorithms = ["ga", "ba"]', 'algorithms = ["pso"]'),
        ("frequency_min = 0.0", "frequency_min = 2.0"),
        ("frequency_max = 2.0", "frequency_max = inf"),
        ("alpha = 0.9", "alpha = 0.0"),
        ("pulse_rate_max = 0.5", "pulse_rate_max = 1.5"),
        ("gamma = 0.9", "gamma = true"),
        ('transfer = "v_atan"', 'transfer = "unknown"'),
        ("velocity_limit = 6.0", "velocity_limit = -1.0"),
    ],
)
def test_invalid_ba_and_algorithm_settings_rejected(mixed_config, old, new):
    mixed_config.write_text(mixed_config.read_text().replace(old, new))
    with pytest.raises(ValueError):
        load_config(mixed_config)


def test_inactive_algorithm_sections_are_still_validated(mixed_config):
    text = mixed_config.read_text().replace('algorithms = ["ga", "ba"]', 'algorithms = ["ga"]')
    mixed_config.write_text(text.replace("alpha = 0.9", "typo_alpha = 0.9"))
    with pytest.raises(ValueError):
        load_config(mixed_config)


def test_direct_ba_validation_checks_dimensions_and_unknown_keys(ba_config):
    from iga_iba.config import validate_ba_settings

    with pytest.raises(ValueError):
        validate_ba_settings({**ba_config, "min_rows": 3}, (2, 4))
    with pytest.raises(ValueError):
        validate_ba_settings({**ba_config, "elite_count": 1}, (2, 4))


@pytest.mark.parametrize("key", ["frequency_max", "velocity_limit", "gamma", "m1", "m2"])
def test_finite_integer_parameters_match_float_parameters(ba_config, key):
    from iga_iba.config import validate_ba_settings

    integer = validate_ba_settings({**ba_config, key: 10**20}, (2, 4))
    floating = validate_ba_settings({**ba_config, key: 1e20}, (2, 4))
    assert integer == floating
    assert type(integer[key]) is float


@pytest.mark.parametrize("key", ["frequency_max", "m1", "variance_epsilon"])
def test_unrepresentable_numbers_raise_contextual_validation_error(ba_config, key):
    from iga_iba.config import validate_ba_settings

    with pytest.raises(ValueError, match=key):
        validate_ba_settings({**ba_config, key: 10**400}, (2, 4))


@pytest.mark.parametrize("value", [10**20, 10**400], ids=["outside_range", "unrepresentable"])
def test_out_of_range_integer_probability_raises_validation_error(value):
    from iga_iba.config import validate_probability

    with pytest.raises(ValueError, match="Probability"):
        validate_probability(value)


@pytest.mark.parametrize("iga_only", [False, True])
def test_iga_config_resolves_own_section(ga_iga_config, iga_only):
    from iga_iba.config import resolved_settings

    if iga_only:
        text = ga_iga_config.read_text().replace(
            'algorithms = ["ga", "iga"]', 'algorithms = ["iga"]'
        )
        start, end = text.index("[ga]"), text.index("[objective]")
        ga_iga_config.write_text(text[:start] + text[end:])
    config = load_config(ga_iga_config)
    settings = resolved_settings(config, (40, 12), algorithm="iga")
    assert ("ga" in config) is not iga_only
    assert settings["mutation_probability"] == 1 / 52
    assert settings["selection"] == "tournament" and settings["adaptive_crossover"] is True
    assert "frequency_min" not in settings


@pytest.mark.parametrize(
    "old,new",
    [
        ("adaptive_mutation = true", "adaptive_mutation = 1"),
        ("adaptive_crossover = true", 'adaptive_crossover = "true"'),
        ("adaptive_mutation = true", ""),
        ("adaptive_mutation = true", "adapt_mutation = true"),
        ('selection = "tournament"', 'selection = "random"'),
        ('crossover = "one_point"', 'crossover = "uniform"'),
    ],
)
def test_invalid_inactive_iga_config_is_rejected(ga_iga_config, old, new):
    text = ga_iga_config.read_text().replace('algorithms = ["ga", "iga"]', 'algorithms = ["ga"]')
    head, iga = text.split("[iga]")
    ga_iga_config.write_text(head + "[iga]" + iga.replace(old, new))
    with pytest.raises(ValueError):
        load_config(ga_iga_config)


def test_enabled_iga_requires_its_section(small_config):
    small_config.write_text(
        small_config.read_text().replace('algorithms = ["ga"]', 'algorithms = ["iga"]')
    )
    with pytest.raises(ValueError, match="Missing settings section"):
        load_config(small_config)


def test_iga_accepts_custom_rates_and_elites_from_toml(ga_iga_config):
    from iga_iba.config import resolved_settings

    head, iga = ga_iga_config.read_text().split("[iga]")
    iga = iga.replace("elite_count = 1", "elite_count = 3")
    ga_iga_config.write_text(
        head + "[iga]" + iga + "mutation_floor_ratio = 0.65\ncrossover_at_mean_ratio = 0.9\n"
    )
    config = load_config(ga_iga_config)
    settings = resolved_settings(config, (40, 12), algorithm="iga")
    assert settings["elite_count"] == 3
    assert settings["mutation_floor_ratio"] == 0.65
    assert settings["mutation_at_mean_ratio"] == 0.75
    assert settings["crossover_floor_ratio"] == 0.5
    assert settings["crossover_at_mean_ratio"] == 0.9
    assert resolved_settings(config, (40, 12))["elite_count"] == 1


@pytest.mark.parametrize(
    "override",
    [
        {"elite_count": 6},
        {"elite_count": True},
        {"crossover_floor_ratio": 0.95},
        {"mutation_at_mean_ratio": 1.01},
        {"mutation_floor_ratio": True},
    ],
)
def test_iga_rejects_invalid_elite_and_adaptation_settings(iga_config, override):
    from iga_iba.config import validate_iga_settings

    with pytest.raises(ValueError):
        validate_iga_settings({**iga_config, **override}, (40, 12))


@pytest.mark.parametrize("iba_only", [False, True])
def test_iba_resolves_own_settings(ba_iba_config, iba_only):
    from iga_iba.config import resolved_settings

    if iba_only:
        text = ba_iba_config.read_text().replace(
            'algorithms = ["ba", "iba"]', 'algorithms = ["iba"]'
        )
        start, end = text.index("[ba]"), text.index("[iba]")
        ba_iba_config.write_text(text[:start] + text[end:])
    config = load_config(ba_iba_config)
    settings = resolved_settings(config, (40, 12), algorithm="iba")
    assert ("ba" in config) is not iba_only
    assert settings["mutation_probability"] == 1 / 52
    assert settings["inertia_schedule"] == "arctan_decay"
    assert settings["frequency_max"] == 2
    assert "adaptive_mutation" not in settings


@pytest.mark.parametrize(
    "old,new",
    [
        ('inertia_schedule = "arctan_decay"', 'inertia_schedule = "linear"'),
        ("inertia_min = 0.4", "inertia_min = 0.95"),
        ("inertia_min = 0.4", "inertia_min = -0.1"),
        ("inertia_max = 0.9", "inertia_max = inf"),
        ("inertia_max = 0.9", "inertia_max = true"),
        ('mutation_probability = "auto"', "mutation_probability = true"),
        ('mutation_probability = "auto"', "mutation_probability = 1.01"),
        ('mutation_probability = "auto"', ""),
    ],
)
def test_invalid_inactive_iba_settings_fail(ba_iba_config, old, new):
    text = ba_iba_config.read_text().replace('algorithms = ["ba", "iba"]', 'algorithms = ["ba"]')
    ba_iba_config.write_text(text.replace(old, new))
    with pytest.raises(ValueError):
        load_config(ba_iba_config)


def test_enabled_iba_requires_its_section(ba_iba_config):
    text = ba_iba_config.read_text().split("[iba]", 1)[0]
    ba_iba_config.write_text(text)
    with pytest.raises(ValueError, match="Missing settings section"):
        load_config(ba_iba_config)


def test_cooperative_resolution_does_not_mutate_or_alias_config():
    from copy import deepcopy
    from pathlib import Path

    from iga_iba.config import resolved_settings

    path = Path(__file__).resolve().parents[1] / "configs/hybrid_cooperative.toml"
    config = load_config(path)
    original = deepcopy(config)
    for shape in (None, (40, 12), (256, 6)):
        settings = resolved_settings(config, shape, algorithm="hybrid")
        assert config == original
        expected_rate = 0.5 if shape is None else 1 / sum(shape)
        assert settings["iba"]["mutation_probability"] == expected_rate
        assert settings["iga"]["mutation_probability"] == expected_rate
        assert settings["iga"]["population_size"] == config["hybrid"]["iga_population_size"]
        settings["iba"]["inertia_horizon"] = 1
        settings["iga"]["mutation_probability"] = 0
        assert config == original
