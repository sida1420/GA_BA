"""Experiment configuration and validated GA, BA, IGA, and IBA search parameters.

This module has no optimizer, persistence, or plotting dependencies.
"""

import math
import tomllib
from collections.abc import Iterable, Mapping
from pathlib import Path

from .hybrid_schedule import plan_hybrid_schedule

_CONFIG_KEYS = {
    "experiment": {"name", "algorithms", "seeds", "output_dir"},
    "data": {"source", "path", "synthetic_seed"},
    "preprocessing": {"normalization", "missing_values"},
    "search": {
        "encoding",
        "population_size",
        "max_generations",
        "max_evaluations",
        "min_rows",
        "min_columns",
    },
    "ga": {
        "selection",
        "tournament_size",
        "crossover",
        "crossover_probability",
        "mutation",
        "mutation_probability",
        "elite_count",
    },
    "ba": {
        "transfer",
        "local_search",
        "frequency_min",
        "frequency_max",
        "velocity_limit",
        "loudness_initial",
        "pulse_rate_max",
        "alpha",
        "gamma",
    },
    "objective": {"name", "direction", "m1", "m2", "dispersion", "variance_epsilon"},
    "visualization": {"formats", "dpi"},
}
_SEARCH_OPTIONAL = {"stagnation_patience"}

_IGA_FLAGS = ("adaptive_crossover", "adaptive_mutation")
_IGA_OPTIONS = {"selection", "crossover", *_IGA_FLAGS}
IGA_RATE_DEFAULTS = {
    "crossover_floor_ratio": 0.5,
    "crossover_at_mean_ratio": 0.875,
    "mutation_floor_ratio": 0.25,
    "mutation_at_mean_ratio": 0.75,
}
_CONFIG_KEYS["iga"] = _CONFIG_KEYS["ga"] | _IGA_OPTIONS
_IGA_OPTIONAL = {*IGA_RATE_DEFAULTS, "initialization", "fitness_mapping"}
_GENETIC_MUTATIONS = ("bit_flip", "swap", "insertion", "swap_insertion")
_BAT_MUTATIONS = ("bit_flip", "best_guided_flip")
_FITNESS_MAPPINGS = ("linear", "inverse_cost")
_INITIALIZATIONS = ("uniform", "logistic")
_BAT_POLICIES = {"acceptance", "guide_update"}
_IBA_OPTIONS = {"inertia_schedule", "inertia_min", "inertia_max", "mutation_probability"}
_IBA_OPTIONAL = _BAT_POLICIES | {"initialization", "bat_mutation", "inertia_horizon"}
_CONFIG_KEYS["iba"] = _CONFIG_KEYS["ba"] | _IBA_OPTIONS
_HYBRID_CONTROLS = {"schedule", "initialization", "state_policy", "iba_enabled", "iga_enabled"}
HYBRID_OPERATOR_DEFAULTS = {
    "genetic_mutation": "swap_insertion",
    "fitness_mapping": "inverse_cost",
    "bat_mutation": "best_guided_flip",
}
_STAGNATION_DEFAULTS = {"stagnation_sweeps": 8, "cooldown_sweeps": 4}
_HYBRID_OPTIONAL = {
    *HYBRID_OPERATOR_DEFAULTS,
    *_STAGNATION_DEFAULTS,
    "bat_sweeps_per_iga",
    "genetic_parent_policy",
    "support_edit_probability",
}
_CONFIG_KEYS["hybrid"] = _HYBRID_CONTROLS
_ALGORITHMS = ("ga", "ba", "iga", "iba", "hybrid")
_COOPERATIVE_KEYS = {
    "schedule",
    "iga_population_size",
    "iba_sweeps_per_round",
    "iga_generations_per_round",
    "patience_rounds",
    "exchange_enabled",
}
_COOPERATIVE_OPTIONAL = {"warmup_patience"}


def _integer(value: object, minimum: int = 0) -> bool:
    return type(value) is int and value >= minimum


def validate_nonnegative_number(value: object, *, name: str, positive: bool = False) -> float:
    """Normalize real settings to finite floats, with contextual validation errors."""
    bound = "positive" if positive else "nonnegative"
    message = f"{name} must be a finite {bound} number"
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(message)  # noqa: TRY004 - configuration validation boundary
    try:
        number = float(value)
    except (OverflowError, ValueError) as error:
        raise ValueError(message) from error
    if not math.isfinite(number) or number < 0 or (positive and number == 0):
        raise ValueError(message)
    return number


def validate_probability(value: float) -> float:
    probability = validate_nonnegative_number(value, name="Probability")
    if probability > 1:
        raise ValueError("Probability must be in [0, 1]")
    return probability


_COMMON_KEYS = {
    "population_size",
    "max_generations",
    "max_evaluations",
    "min_rows",
    "min_columns",
    "m1",
    "m2",
    "variance_epsilon",
}
_GENETIC_KEYS = {"tournament_size", "elite_count", "crossover_probability", "mutation_probability"}
_IGA_KEYS = _GENETIC_KEYS | _IGA_OPTIONS
_BA_KEYS = _CONFIG_KEYS["ba"]


def _validate_keys(
    config: object, required: set[str], *, optional: Iterable[str] = (), error: str
) -> None:
    if isinstance(config, Mapping):
        actual = set(config)
        if required <= actual and not (actual - required - set(optional)):
            return
    raise ValueError(error)


def _search_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None = None
) -> dict[str, object]:
    """Normalize common fields after the owning validator has checked all keys."""
    settings = {key: config[key] for key in _COMMON_KEYS}
    settings.update({key: config[key] for key in _SEARCH_OPTIONAL if key in config})
    if "stagnation_patience" in settings and not _integer(settings["stagnation_patience"], 1):
        raise ValueError("Stagnation patience must be a positive integer")
    for key in ("population_size", "max_generations", "max_evaluations", "min_rows", "min_columns"):
        if not _integer(settings[key], 1):
            raise ValueError(f"{key} must be a positive integer")
    if settings["population_size"] < 2 or settings["max_evaluations"] < settings["population_size"]:
        raise ValueError("Invalid population size or evaluation budget")
    for key in ("m1", "m2", "variance_epsilon"):
        settings[key] = validate_nonnegative_number(
            settings[key], name=key, positive=key != "variance_epsilon"
        )
    for key, limit in zip(("min_rows", "min_columns"), shape or (math.inf, math.inf)):
        if not 2 <= settings[key] <= limit:
            raise ValueError(f"{key} must be between two and the matrix dimension")
    return settings


def validate_ga_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None = None
) -> dict[str, object]:
    _validate_keys(
        config,
        _COMMON_KEYS | _GENETIC_KEYS,
        optional=_SEARCH_OPTIONAL,
        error="GA settings have missing or unknown keys",
    )
    settings = _validate_genetic_settings(config, shape)
    if settings["elite_count"] != 1:
        raise ValueError("GA requires exactly one elite")
    return settings


def _validate_genetic_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None
) -> dict[str, object]:
    settings = {**config, **_search_settings(config, shape)}
    if (
        not _integer(settings["tournament_size"], 2)
        or settings["tournament_size"] > settings["population_size"]
    ):
        raise ValueError("Invalid tournament size")
    if (
        not _integer(settings["elite_count"])
        or settings["elite_count"] >= settings["population_size"]
    ):
        raise ValueError("Elite count must be an integer from zero to population size minus one")
    for key in ("crossover_probability", "mutation_probability"):
        settings[key] = validate_probability(settings[key])
    return settings


def validate_ba_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None = None
) -> dict[str, object]:
    _validate_keys(
        config,
        _COMMON_KEYS | _BA_KEYS,
        optional=_BAT_POLICIES | _SEARCH_OPTIONAL,
        error="BA settings have missing or unknown keys",
    )
    settings = {**config, **_search_settings(config, shape)}
    if settings["transfer"] != "v_atan" or settings["local_search"] not in (
        "best_sparse_flip",
        "none",
    ):
        raise ValueError("Unsupported BA transfer or local search")
    if settings.get("acceptance", "current_bat") not in (
        "current_bat",
        "global_best",
        "valid_replace",
    ):
        raise ValueError("Unsupported bat acceptance")
    if settings.get("guide_update", "immediate") not in ("immediate", "end_of_sweep"):
        raise ValueError("Unsupported bat guide_update")
    for key in _BA_KEYS - {"transfer", "local_search"}:
        settings[key] = validate_nonnegative_number(settings[key], name=f"BA {key}")
    if not settings["frequency_min"] < settings["frequency_max"]:
        raise ValueError("BA frequency_min must be smaller than frequency_max")
    for key in ("velocity_limit", "gamma"):
        if settings[key] <= 0:
            raise ValueError(f"BA {key} must be positive")
    for key in ("loudness_initial", "pulse_rate_max", "alpha"):
        if not 0 < settings[key] <= 1:
            raise ValueError(f"BA {key} must be in (0, 1]")
    return settings


def validate_inertia_bounds(inertia_min: float, inertia_max: float) -> tuple[float, float]:
    lower = validate_nonnegative_number(inertia_min, name="IBA inertia_min")
    upper = validate_nonnegative_number(inertia_max, name="IBA inertia_max")
    if not lower <= upper <= 1:
        raise ValueError("IBA inertia bounds must satisfy 0 <= inertia_min <= inertia_max <= 1")
    return lower, upper


def validate_iba_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None = None
) -> dict[str, object]:
    bat_keys = _COMMON_KEYS | _BA_KEYS
    _validate_keys(
        config,
        bat_keys | _IBA_OPTIONS,
        optional=_IBA_OPTIONAL | _SEARCH_OPTIONAL,
        error="IBA settings have missing or unknown keys",
    )
    settings = validate_ba_settings(
        {key: config[key] for key in config.keys() & (bat_keys | _BAT_POLICIES | _SEARCH_OPTIONAL)},
        shape,
    )
    schedule = config["inertia_schedule"]
    if schedule not in ("fixed", "arctan_decay", "paper_arctan"):
        raise ValueError("Unsupported IBA inertia schedule")
    lower, upper = validate_inertia_bounds(config["inertia_min"], config["inertia_max"])
    settings.update(
        inertia_schedule=schedule,
        inertia_min=lower,
        inertia_max=upper,
        mutation_probability=validate_probability(config["mutation_probability"]),
    )
    if "inertia_horizon" in config:
        horizon = config["inertia_horizon"]
        if schedule == "fixed" or not _integer(horizon, 1):
            raise ValueError(
                "IBA inertia_horizon requires arctangent inertia and a positive integer"
            )
        settings["inertia_horizon"] = horizon
    _copy_choices(config, settings, initialization=_INITIALIZATIONS, bat_mutation=_BAT_MUTATIONS)
    return settings


def _copy_choices(config, settings, **choices):
    for key, allowed in choices.items():
        if key in config:
            if config[key] not in allowed:
                raise ValueError(f"Unsupported {key}")
            settings[key] = config[key]


def validate_iga_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None = None
) -> dict[str, object]:
    genetic_keys = _COMMON_KEYS | _GENETIC_KEYS
    _validate_keys(
        config,
        _COMMON_KEYS | _IGA_KEYS,
        optional=_IGA_OPTIONAL | {"mutation"} | _SEARCH_OPTIONAL,
        error="IGA settings have missing or unknown keys",
    )
    settings = _validate_genetic_settings(
        {key: config[key] for key in config.keys() & (genetic_keys | _SEARCH_OPTIONAL)}, shape
    )
    if config["selection"] not in ("tournament", "roulette"):
        raise ValueError("Unsupported IGA selection")
    if config["crossover"] not in ("one_point", "two_point"):
        raise ValueError("Unsupported IGA crossover")
    for key in _IGA_FLAGS:
        if type(config[key]) is not bool:
            raise ValueError(f"IGA {key} must be Boolean")
    settings.update({key: config[key] for key in _IGA_OPTIONS})
    for key, default in IGA_RATE_DEFAULTS.items():
        settings[key] = validate_probability(config.get(key, default))
    for operator in ("crossover", "mutation"):
        if settings[f"{operator}_floor_ratio"] > settings[f"{operator}_at_mean_ratio"]:
            raise ValueError(f"IGA {operator} floor ratio cannot exceed its at-mean ratio")
    _copy_choices(
        config,
        settings,
        initialization=_INITIALIZATIONS,
        fitness_mapping=_FITNESS_MAPPINGS,
        mutation=_GENETIC_MUTATIONS,
    )
    return settings


def validate_hybrid_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None = None
) -> dict[str, object]:
    _validate_keys(
        config,
        _COMMON_KEYS | _HYBRID_CONTROLS | {"iga", "iba"},
        optional=_HYBRID_OPTIONAL | _SEARCH_OPTIONAL,
        error="Hybrid settings have missing or unknown keys",
    )
    common = _search_settings(config, shape)
    settings = {
        **common,
        **{k: config[k] for k in _HYBRID_CONTROLS},
    }
    if settings["schedule"] not in ("iba_then_iga", "stagnation_iba_iga") or settings[
        "state_policy"
    ] not in (
        "retain_survivors_reset_new",
        "retain_slots",
        "retain_bat_population",
    ):
        raise ValueError("Unsupported hybrid schedule or state policy")
    if settings["initialization"] not in _INITIALIZATIONS:
        raise ValueError("Unsupported hybrid initialization")
    for key in ("iba_enabled", "iga_enabled"):
        if type(settings[key]) is not bool:
            raise ValueError(f"Hybrid {key} must be Boolean")
    if not (settings["iba_enabled"] or settings["iga_enabled"]):
        raise ValueError("At least one hybrid phase must be enabled")
    sweeps = config.get("bat_sweeps_per_iga", 1)
    if not _integer(sweeps, 1) or sweeps not in (1, 3, 7):
        raise ValueError("Hybrid bat_sweeps_per_iga must be 1, 3, or 7")
    if sweeps != 1 and not (settings["iba_enabled"] and settings["iga_enabled"]):
        raise ValueError("A bat-heavy schedule requires both hybrid phases")
    if "bat_sweeps_per_iga" in config:
        settings["bat_sweeps_per_iga"] = sweeps
    if settings["schedule"] == "stagnation_iba_iga":
        if (
            not (settings["iba_enabled"] and settings["iga_enabled"])
            or "bat_sweeps_per_iga" in config
        ):
            raise ValueError("Stagnation scheduling requires both phases and no fixed sweep ratio")
        for key, default in _STAGNATION_DEFAULTS.items():
            value = config.get(key, default)
            if not _integer(value, 1):
                raise ValueError(f"Hybrid {key} must be a positive integer")
            settings[key] = value
    elif _STAGNATION_DEFAULTS.keys() & config.keys():
        raise ValueError("Stagnation settings require the stagnation_iba_iga schedule")
    for name, validator in (("iga", validate_iga_settings), ("iba", validate_iba_settings)):
        settings[name] = validator(config[name], shape)
        if any(settings[name][k] != v for k, v in common.items()):
            raise ValueError("Hybrid phases must share common search and objective settings")
    # The hybrid has one initializer, selected at its top level. Phase operators
    # can inherit standalone choices, unless the hybrid makes an explicit override.
    inherited = {
        "genetic_mutation": settings["iga"].get("mutation"),
        "fitness_mapping": settings["iga"].get("fitness_mapping"),
        "bat_mutation": settings["iba"].get("bat_mutation"),
    }
    for key, default in HYBRID_OPERATOR_DEFAULTS.items():
        settings[key] = config.get(key, default if inherited[key] is None else inherited[key])
    _copy_choices(
        settings,
        settings,
        genetic_mutation=_GENETIC_MUTATIONS,
        fitness_mapping=_FITNESS_MAPPINGS,
        bat_mutation=_BAT_MUTATIONS,
    )
    _copy_choices(config, settings, genetic_parent_policy=("population", "archive_roulette"))
    if "support_edit_probability" in config:
        settings["support_edit_probability"] = validate_probability(
            config["support_edit_probability"]
        )
    if not settings["iga_enabled"] and (
        settings.get("genetic_parent_policy") == "archive_roulette"
        or settings.get("support_edit_probability", 0) > 0
    ):
        raise ValueError("Genetic refinement requires an enabled IGA phase")
    return settings


def resolved_settings(
    config: dict, shape: tuple[int, int] | None = None, *, algorithm: str = "ga"
) -> dict:
    if algorithm not in _ALGORITHMS or algorithm not in config:
        raise ValueError(f"Missing or unsupported algorithm settings: {algorithm}")
    if algorithm == "hybrid" and config["hybrid"].get("schedule") == "cooperative":
        return resolved_cooperative_settings(config, shape)
    search, objective = config["search"], config["objective"]
    settings = {key: search[key] for key in _CONFIG_KEYS["search"] - {"encoding"}}
    settings.update({key: search[key] for key in _SEARCH_OPTIONAL if key in search})
    settings.update({key: objective[key] for key in ("m1", "m2", "variance_epsilon")})
    section = config[algorithm]
    if algorithm == "hybrid":
        if "iga" not in config or "iba" not in config:
            raise ValueError("Hybrid requires both iga and iba settings sections")
        hybrid_settings = validate_hybrid_settings(
            {
                **settings,
                **section,
                "iga": resolved_settings(config, shape, algorithm="iga"),
                "iba": resolved_settings(config, shape, algorithm="iba"),
            },
            shape,
        )
        plan_hybrid_schedule(hybrid_settings)
        return hybrid_settings
    if algorithm == "ba":
        settings.update(section)
        return validate_ba_settings(settings, shape)

    if algorithm == "iba":
        settings.update(section)
    else:
        keys = _IGA_KEYS if algorithm == "iga" else _GENETIC_KEYS
        settings.update({key: section[key] for key in keys})
    if settings["mutation_probability"] == "auto":
        settings["mutation_probability"] = 1 / sum(shape) if shape is not None else 0.5
    if algorithm == "iba":
        return validate_iba_settings(settings, shape)
    if algorithm == "iga":
        settings.update({key: section[key] for key in _IGA_OPTIONAL if key in section})
        if section["mutation"] != "bit_flip":
            settings["mutation"] = section["mutation"]
        return validate_iga_settings(settings, shape)
    return validate_ga_settings(settings, shape)


def validate_cooperative_settings(
    config: Mapping[str, object], shape: tuple[int, int] | None = None
) -> dict:
    _validate_keys(
        config,
        _COMMON_KEYS | _COOPERATIVE_KEYS | {"iba", "iga"},
        optional=_SEARCH_OPTIONAL | _COOPERATIVE_OPTIONAL,
        error="Cooperative settings have missing or unknown keys",
    )
    common = _search_settings(config, shape)
    settings = {**common, **{key: config[key] for key in _COOPERATIVE_KEYS}}
    if "warmup_patience" in config:
        if not _integer(config["warmup_patience"]):
            raise ValueError("Cooperative warmup_patience must be a nonnegative integer")
        settings["warmup_patience"] = config["warmup_patience"]
    if settings["schedule"] != "cooperative" or type(settings["exchange_enabled"]) is not bool:
        raise ValueError("Cooperative schedule and exchange_enabled are invalid")
    for key in _COOPERATIVE_KEYS - {"schedule", "exchange_enabled"}:
        if not _integer(settings[key], 1):
            raise ValueError(f"Cooperative {key} must be a positive integer")
    if settings["iga_population_size"] < 2:
        raise ValueError("Cooperative genetic population must contain at least two individuals")
    settings["iba"] = validate_iba_settings(config["iba"], shape)
    settings["iga"] = validate_iga_settings(config["iga"], shape)
    for name, size in (
        ("iba", settings["population_size"]),
        ("iga", settings["iga_population_size"]),
    ):
        phase = settings[name]
        if phase["population_size"] != size or any(
            phase[key] != common[key]
            for key in (
                "max_evaluations",
                "min_rows",
                "min_columns",
                "m1",
                "m2",
                "variance_epsilon",
            )
        ):
            raise ValueError("Cooperative components must share objective and safety settings")
    if settings["max_evaluations"] < settings["population_size"] + settings["iga_population_size"]:
        raise ValueError("Cooperative safety limit must allow initialization of both populations")
    horizon = settings["max_generations"] * settings["iba_sweeps_per_round"]
    if settings["iba"].get("inertia_horizon", settings["iba"]["max_generations"]) < horizon:
        raise ValueError("Cooperative bat inertia horizon is shorter than the possible sweep count")
    return settings


def resolved_cooperative_settings(config: dict, shape: tuple[int, int] | None = None) -> dict:
    section = config["hybrid"]
    common = {key: config["search"][key] for key in _CONFIG_KEYS["search"] - {"encoding"}}
    common.update({key: config["objective"][key] for key in ("m1", "m2", "variance_epsilon")})
    phases = {}
    for name, factor in (
        ("iba", section["iba_sweeps_per_round"]),
        ("iga", section["iga_generations_per_round"]),
    ):
        if not _integer(factor, 1):
            raise ValueError("Cooperative phase steps must be positive integers")
        child = {
            **config,
            "search": {**config["search"], "max_generations": common["max_generations"] * factor},
        }
        if name == "iga":
            child["search"]["population_size"] = section["iga_population_size"]
        elif child["iba"]["inertia_schedule"] != "fixed":
            child["iba"] = {**config["iba"], "inertia_horizon": child["search"]["max_generations"]}
        phases[name] = resolved_settings(child, shape, algorithm=name)
    return validate_cooperative_settings({**common, **section, **phases}, shape)


def load_config(path: Path) -> dict[str, object]:
    path = Path(path).resolve()
    with path.open("rb") as stream:
        cfg = tomllib.load(stream)
    required = set(_CONFIG_KEYS) - set(_ALGORITHMS)
    if not required <= set(cfg) or set(cfg) - set(_CONFIG_KEYS):
        raise ValueError("Configuration sections are missing or unknown")
    for section, values in cfg.items():
        if section == "hybrid" and values.get("schedule") == "cooperative":
            _validate_keys(
                values,
                _COOPERATIVE_KEYS,
                optional=_COOPERATIVE_OPTIONAL,
                error="Cooperative settings have missing or unknown keys",
            )
            continue
        _validate_keys(
            values,
            _CONFIG_KEYS[section],
            optional={
                "search": _SEARCH_OPTIONAL,
                "ba": _BAT_POLICIES,
                "iba": _IBA_OPTIONAL,
                "iga": _IGA_OPTIONAL,
                "hybrid": _HYBRID_OPTIONAL,
            }.get(section, ()),
            error=f"Missing/unknown keys in [{section}]",
        )
    expected = (
        ("preprocessing", "normalization", "none"),
        ("preprocessing", "missing_values", "reject"),
        ("search", "encoding", "gene_condition_mask"),
        ("ga", "selection", "tournament"),
        ("ga", "crossover", "one_point"),
        ("ga", "mutation", "bit_flip"),
        ("objective", "name", "pearson_size_v1"),
        ("objective", "direction", "minimize"),
        ("objective", "dispersion", "pairwise_std_ddof0"),
    )
    for section, key, value in expected:
        if section in cfg and cfg[section][key] != value:
            raise ValueError(f"Unsupported {section}.{key}; expected {value!r}")
    algorithms = cfg["experiment"]["algorithms"]
    if (
        not isinstance(algorithms, list)
        or not algorithms
        or any(not isinstance(name, str) or name not in _ALGORITHMS for name in algorithms)
        or len(set(algorithms)) != len(algorithms)
    ):
        raise ValueError(
            "Algorithms must be a nonempty unique list drawn from ga/ba/iga/iba/hybrid"
        )
    if any(name not in cfg for name in algorithms):
        raise ValueError("Missing settings section for an enabled algorithm")
    seeds = cfg["experiment"]["seeds"]
    if (
        not isinstance(seeds, list)
        or not seeds
        or not all(_integer(s) for s in seeds)
        or len(set(seeds)) != len(seeds)
    ):
        raise ValueError("Seeds must be unique nonnegative integers")
    if not isinstance(cfg["experiment"]["name"], str) or not cfg["experiment"]["name"].strip():
        raise ValueError("Experiment name must be nonempty")
    if cfg["data"]["source"] not in ("synthetic", "csv") or not _integer(
        cfg["data"]["synthetic_seed"]
    ):
        raise ValueError("Invalid data source or synthetic seed")
    if not isinstance(cfg["data"]["path"], str):
        raise ValueError("data.path must be a string")  # noqa: TRY004 - config validation boundary
    if cfg["data"]["source"] == "csv":
        if not cfg["data"]["path"].strip():
            raise ValueError("CSV source requires data.path")
        cfg["data"]["path"] = str((path.parent / cfg["data"]["path"]).resolve())
    output = cfg["experiment"]["output_dir"]
    if not isinstance(output, str) or not output.strip():
        raise ValueError("output_dir must be nonempty")
    cfg["experiment"]["output_dir"] = str((path.parent / output).resolve())
    formats, dpi = cfg["visualization"]["formats"], cfg["visualization"]["dpi"]
    if (
        not isinstance(formats, list)
        or not all(isinstance(x, str) for x in formats)
        or sorted(formats) != ["png", "svg"]
        or not _integer(dpi, 1)
    ):
        raise ValueError("Visualization requires PNG and SVG formats and positive integer DPI")
    for algorithm in _ALGORITHMS:
        if algorithm in cfg:
            resolved_settings(cfg, algorithm=algorithm)
    return cfg
