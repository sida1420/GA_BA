"""Read, validate, and persist the common schema for experiment results.

Numerical artifact readers do not import optimizers, the runner, or visualizations.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from dataclasses import asdict
from pathlib import Path

import numpy as np

from .config import validate_cooperative_settings, validate_hybrid_settings
from .data import validate_expression
from .encoding import validate_bicluster_indices
from .hybrid_schedule import (
    ALTERNATING_HYBRID,
    FIXED_BUDGET_HYBRID,
    STAGNATION_HYBRID,
    plan_hybrid_schedule,
)
from .objectives import objective_settings, score_bicluster
from .types import Bicluster, ExpressionData, ObjectiveScore, OptimizationResult, ProgressRecord


def canonical_json(value: object) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8"
    )


def read_json(path: Path) -> object:
    def reject(value):
        raise ValueError(f"Non-finite JSON value: {value}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def _integer(value: object, minimum: int = 0) -> bool:
    return type(value) is int and value >= minimum


def _number(value: object, minimum: float = 0) -> bool:
    return type(value) in (int, float) and np.isfinite(value) and value >= minimum


def dataset_fingerprint(data: ExpressionData) -> str:
    validate_expression(data)
    header = canonical_json(
        {"shape": list(data.values.shape), "genes": data.gene_ids, "conditions": data.condition_ids}
    ).encode("utf-8")
    digest = hashlib.sha256(header)
    digest.update(np.asarray(data.values, dtype="<f8", order="C").tobytes(order="C"))
    return digest.hexdigest()


def validate_result(result: OptimizationResult) -> None:
    """Validate schema-v1 successful records without assuming a particular optimizer."""
    try:
        canonical_json(asdict(result))  # Also rejects non-finite nested provenance/metric numbers.
        meta = result.metadata
        required = {
            "schema_version",
            "run_id",
            "algorithm",
            "seed",
            "dataset_id",
            "dataset_fingerprint",
            "dataset_shape",
            "objective",
            "evaluations",
            "elapsed_seconds",
            "best_score",
            "metrics",
            "settings",
            "stop_reason",
        }
        if (
            not required <= set(meta)
            or type(meta["schema_version"]) is not int
            or meta["schema_version"] != 1
        ):
            raise ValueError("Missing or unsupported result schema")
        metrics = meta["metrics"]
        if not isinstance(metrics, dict):
            raise ValueError("Metrics must be a mapping")  # noqa: TRY004 - artifact validation boundary
        domains = {
            "fmi": (0, 1),
            "ari": (-1, 1),
            "silhouette": (-1, 1),
            "davies_bouldin": (0, np.inf),
            "cell_jaccard": (0, 1),
        }
        for name, metric in metrics.items():
            if (
                not isinstance(name, str)
                or not name
                or not isinstance(metric, dict)
                or set(metric) != {"value", "status", "reason"}
            ):
                raise ValueError("Malformed metric record")
            value, status, reason = metric["value"], metric["status"], metric["reason"]
            if status == "unavailable":
                if value is not None or not isinstance(reason, str) or not reason.strip():
                    raise ValueError("Unavailable metric must have a null value and a reason")
            elif status == "available":
                lower, upper = domains.get(name, (-np.inf, np.inf))
                if not _number(value, lower) or value > upper or reason is not None:
                    raise ValueError("Available metric must have a finite value in its domain")
            else:
                raise ValueError("Unknown metric status")
        if (
            not isinstance(meta["algorithm"], str)
            or not re.fullmatch(r"[a-z][a-z0-9_-]*", meta["algorithm"])
            or not _integer(meta["seed"])
            or meta["run_id"] != f"{meta['algorithm']}_seed_{meta['seed']}"
        ):
            raise ValueError("Invalid run identity")
        if (
            not isinstance(meta["dataset_id"], str)
            or not meta["dataset_id"]
            or not re.fullmatch(r"[0-9a-f]{64}", meta["dataset_fingerprint"])
        ):
            raise ValueError("Invalid dataset identity")
        shape = meta["dataset_shape"]
        if (
            not isinstance(shape, (list, tuple))
            or len(shape) != 2
            or not all(_integer(n, 2) for n in shape)
        ):
            raise ValueError("Invalid dataset shape")
        obj = meta["objective"]
        if (
            obj != objective_settings(obj)
            or not all(_number(obj[k]) for k in ("m1", "m2", "variance_epsilon"))
            or obj["m1"] == 0
            or obj["m2"] == 0
        ):
            raise ValueError("Unsupported objective identity")
        if len(result.biclusters) != 1:
            raise ValueError("Schema v1 requires one best bicluster")
        bic = result.biclusters[0]
        validate_bicluster_indices(bic, n_genes=shape[0], n_conditions=shape[1])
        if len(bic.rows) < 2 or len(bic.columns) < 2:
            raise ValueError("Bicluster is too small")
        best = ObjectiveScore(**meta["best_score"])
        if (
            best.valid is not True
            or best.reason is not None
            or not all(
                _number(x)
                for x in (
                    best.cost,
                    best.correlation_std,
                    best.gene_penalty,
                    best.condition_penalty,
                )
            )
            or not isinstance(best.mean_correlation, (int, float))
            or not -1 <= best.mean_correlation <= 1
            or best.gene_count != len(bic.rows)
            or best.condition_count != len(bic.columns)
        ):
            raise ValueError("Invalid best score")
        if not _integer(meta["evaluations"], 1) or not _number(meta["elapsed_seconds"]):
            raise ValueError("Invalid run resource counters")
        if meta["evaluations"] > meta["settings"]["max_evaluations"] or meta["stop_reason"] not in (
            "max_evaluations",
            "max_generations",
            "stagnation",
        ):
            raise ValueError("Invalid stop reason or evaluation budget")
        previous_evaluations, previous_time, previous_best = 0, 0.0, np.inf
        if not result.history:
            raise ValueError("Successful result has no convergence history")
        for point in result.history:
            if (
                not _integer(point.evaluations, 1)
                or point.evaluations <= previous_evaluations
                or not _number(point.elapsed_seconds)
                or point.elapsed_seconds < previous_time
                or not isinstance(point.scores, dict)
                or "valid_count" not in point.scores
                or not all(_number(v, -np.inf) for v in point.scores.values())
                or not 0
                <= point.scores["valid_count"]
                <= (
                    meta.get("population_capacity", 0)
                    if meta.get("variant") == "cooperative_iga_iba_v1"
                    else meta["settings"]["population_size"]
                )
            ):
                raise ValueError("Invalid convergence history")
            if "best_cost" in point.scores:
                if not 0 <= point.scores["best_cost"] <= previous_best:
                    raise ValueError("Best-so-far cost increased")
                previous_best = point.scores["best_cost"]
            elif previous_best < np.inf:
                raise ValueError("Best-so-far cost disappeared")
            previous_evaluations, previous_time = point.evaluations, point.elapsed_seconds
        if (
            previous_evaluations != meta["evaluations"]
            or previous_time > meta["elapsed_seconds"]
            or not np.isclose(previous_best, best.cost, rtol=1e-10, atol=1e-12)
        ):
            raise ValueError("Final history and result disagree")
        if meta.get("variant") == "cooperative_iga_iba_v1":
            _validate_cooperative_history(result, shape)
        elif meta["algorithm"] == "hybrid" or meta.get("variant") in (
            ALTERNATING_HYBRID,
            FIXED_BUDGET_HYBRID,
            STAGNATION_HYBRID,
        ):
            _validate_hybrid_history(result, shape)
    except (TypeError, KeyError, AttributeError, OverflowError) as error:
        raise ValueError("Malformed result record") from error


def _validate_cooperative_history(result: OptimizationResult, shape: tuple[int, int]) -> None:
    meta = result.metadata
    cfg = validate_cooperative_settings(meta["settings"], shape)
    sizes = {name: cfg[name]["population_size"] for name in ("iba", "iga")}
    capacity = sum(sizes.values())
    phases = meta.get("phase_evaluations", {})
    components = meta.get("component_evaluations", {})
    if (
        meta["algorithm"] != "hybrid"
        or meta.get("population_capacity") != capacity
        or set(phases) != {"initialization", "iba", "iga"}
        or set(components) != {"iba", "iga"}
        or not all(_integer(v) for v in (*phases.values(), *components.values()))
        or phases["initialization"] != capacity
        or sum(phases.values()) != meta["evaluations"]
        or any(components[name] != sizes[name] + phases[name] for name in sizes)
        or result.history[0].evaluations != capacity
        or result.history[0].scores.get("phase") != 0
        or not _integer(meta.get("completed_rounds"))
        or meta.get("winner") not in sizes
        or meta.get("rng_streams") != {"iba": [meta["seed"], 0], "iga": [meta["seed"], 1]}
    ):
        raise ValueError("Cooperative counters or population settings disagree")
    actual = {"iba": 0, "iga": 0}
    completed = {"iba": 0, "iga": 0}
    cycles = {}
    bat_ranges = {}
    step_sizes = {"iba": sizes["iba"], "iga": sizes["iga"] - cfg["iga"]["elite_count"]}
    round_steps = {"iba": cfg["iba_sweeps_per_round"], "iga": cfg["iga_generations_per_round"]}
    previous = capacity
    for point in result.history[1:]:
        phase = point.scores.get("phase")
        cycle = point.scores.get("cycle", -1)
        if phase not in (1, 2) or cycle != int(cycle) or not 1 <= cycle <= cfg["max_generations"]:
            raise ValueError("Cooperative checkpoint has invalid phase or round")
        name = "iba" if phase == 1 else "iga"
        spent = point.evaluations - previous
        if not 1 <= spent <= step_sizes[name]:
            raise ValueError("Cooperative step work is invalid")
        if spent < step_sizes[name] and point is not result.history[-1]:
            raise ValueError("Cooperative interrupted step must terminate the history")
        cycle_counts = cycles.setdefault(int(cycle), {"iba": 0, "iga": 0})
        if name == "iba" and cycle_counts["iga"]:
            raise ValueError("Cooperative bat work follows genetic work in the same round")
        if name == "iga" and cycle_counts["iba"] != cfg["iba_sweeps_per_round"]:
            raise ValueError("Cooperative genetic work starts before a complete bat block")
        actual[name] += spent
        completed[name] += spent == step_sizes[name]
        cycle_counts[name] += spent == step_sizes[name]
        if cycle_counts[name] > round_steps[name]:
            raise ValueError("Cooperative round exceeds its phase step limit")
        if name == "iba":
            start, _ = bat_ranges.get(int(cycle), (previous, previous))
            bat_ranges[int(cycle)] = (start, point.evaluations)
        if (
            point.scores.get("iba_sweeps") != completed["iba"]
            or point.scores.get("iga_generations") != completed["iga"]
        ):
            raise ValueError("Cooperative checkpoint completed-step counts disagree")
        previous = point.evaluations
    if any(actual[name] != phases[name] for name in sizes):
        raise ValueError("Cooperative phase history disagrees with counters")
    full_rounds = sum(counts == round_steps for counts in cycles.values())
    if (
        not _integer(meta.get("iba_sweeps"))
        or not _integer(meta.get("iga_generations"))
        or meta["iba_sweeps"] != completed["iba"]
        or meta["iga_generations"] != completed["iga"]
        or meta["completed_rounds"] != full_rounds
        or sorted(cycles) != list(range(1, len(cycles) + 1))
        or any(counts != round_steps for index, counts in cycles.items() if index != len(cycles))
    ):
        raise ValueError("Cooperative completed work disagrees with checkpoints")
    blocks = meta.get("bat_blocks")
    if not isinstance(blocks, list) or len(blocks) != len(bat_ranges):
        raise ValueError("Cooperative bat-block records disagree with checkpoints")
    original_fields = {"round", "start_guide", "best_before", "best_after"}
    extended_fields = original_fields | {"start_evaluations", "end_evaluations", "complete"}
    for block, (cycle, bounds) in zip(blocks, bat_ranges.items(), strict=True):
        guide = block.get("start_guide")
        before, after = block.get("best_before"), block.get("best_after")
        fields = set(block)
        extended = fields == extended_fields
        if (
            fields not in (original_fields, extended_fields)
            or block.get("round") != cycle
            or (extended and (block["start_evaluations"], block["end_evaluations"]) != bounds)
            or (extended and type(block["complete"]) is not bool)
            or (
                extended
                and block["complete"] != (cycles[cycle]["iba"] == cfg["iba_sweeps_per_round"])
            )
            or (guide is None) != (before is None)
            or (
                guide is not None
                and (not isinstance(guide, str) or not re.fullmatch(r"[0-9a-f]{64}", guide))
            )
            or (before is not None and not _number(before))
            or (after is not None and not _number(after))
            or (before is not None and (after is None or after > before))
        ):
            raise ValueError("Cooperative bat-block provenance is invalid")
    if meta["stop_reason"] == "max_evaluations" and meta["evaluations"] != cfg["max_evaluations"]:
        raise ValueError("Cooperative evaluation safety stop disagrees with its cap")
    if (
        meta["stop_reason"] == "max_generations"
        and meta["completed_rounds"] != cfg["max_generations"]
    ):
        raise ValueError("Cooperative round stop disagrees with its limit")
    events = meta.get("exchanges")
    if not isinstance(events, list) or (not cfg["exchange_enabled"] and events):
        raise ValueError("Cooperative exchange records disagree with configuration")
    for event in events:
        if (
            event.get("direction") not in ("iba_to_iga", "iga_to_iba")
            or not _integer(event.get("round"), 1)
            or event["round"] > cfg["max_generations"]
            or not isinstance(event.get("fingerprint"), str)
            or not re.fullmatch(r"[0-9a-f]{64}", event["fingerprint"])
            or not _number(event.get("candidate_cost"))
            or type(event.get("population_accepted")) is not bool
            or type(event.get("archive_accepted")) is not bool
        ):
            raise ValueError("Cooperative exchange record is invalid")
        before, after = event.get("receiver_before"), event.get("receiver_after")
        if after is not None and not _number(after):
            raise ValueError("Cooperative exchange result is invalid")
        if before is not None and (not _number(before) or after is None or after > before):
            raise ValueError("Cooperative exchange worsens the archive")
        if event["archive_accepted"] and (
            after != event["candidate_cost"] or (before is not None and after >= before)
        ):
            raise ValueError("Cooperative archive acceptance disagrees with scores")


def _validate_hybrid_history(result: OptimizationResult, shape: tuple[int, int]) -> None:
    """Validate phase allocation against actual counted checkpoints, without running search."""
    meta = result.metadata
    cfg = validate_hybrid_settings(meta["settings"], shape)
    schedule = plan_hybrid_schedule(cfg)
    size, cap = cfg["population_size"], cfg["max_evaluations"]
    first = result.history[0]
    if (
        meta["algorithm"] != "hybrid"
        or meta.get("variant") != schedule.variant
        or first.evaluations != size
        or first.scores.get("phase") != 0
        or first.scores.get("cycle") != 0
        or meta.get("phase_codes") != {"0": "initialization", "1": "iba", "2": "iga"}
    ):
        raise ValueError("Invalid hybrid phase initialization")
    terminal = schedule.terminal
    stop_reason = "max_evaluations" if terminal == cap else "max_generations"
    if meta["evaluations"] != terminal or meta["stop_reason"] != stop_reason:
        raise ValueError("Hybrid terminal evaluations or stop reason disagree with its schedule")
    allocation = {"initialization": size, "iba": 0, "iga": 0}
    trace = meta.get("phase_events")
    has_trace = schedule.variant != ALTERNATING_HYBRID
    if has_trace and (
        not isinstance(trace, list)
        or len(trace) != len(result.history)
        or not _integer(meta.get("reachable_bat_sweeps"))
    ):
        raise ValueError("Invalid hybrid phase trace")
    best_cost = None
    events = schedule.events(lambda: best_cost)
    sweeps = cycle = 0
    for index, (point, event) in enumerate(zip(result.history, events, strict=True)):
        phase = event["phase"]
        cycle = event["cycle"]
        if (
            point.scores.get("phase") != phase
            or point.scores.get("cycle") != cycle
            or point.evaluations != event["end"]
        ):
            raise ValueError("Invalid hybrid phase checkpoint")
        if phase:
            allocation["iba" if phase == 1 else "iga"] += event["end"] - event["start"]
        sweeps += phase == 1
        if has_trace and (
            trace[index] != event
            or not all(_integer(trace[index][key]) for key in ("phase", "cycle", "start", "end"))
        ):
            raise ValueError("Invalid hybrid phase event")
        best_cost = point.scores.get("best_cost")
    counts = meta.get("phase_evaluations")
    if (
        not isinstance(counts, dict)
        or counts != allocation
        or not all(_integer(v) for v in counts.values())
        or sum(allocation.values()) != meta["evaluations"]
        or meta.get("reachable_cycles") != cycle
        or (has_trace and meta["reachable_bat_sweeps"] != sweeps)
        or meta.get("inertia_horizon") != schedule.inertia_horizon
        or not _integer(meta.get("initial_unique_masks"), 1)
        or meta["initial_unique_masks"] > size
    ):
        raise ValueError("Invalid hybrid phase totals or provenance")


def write_result(result: OptimizationResult, directory: Path) -> None:
    validate_result(result)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    write_json(directory / "result.json", asdict(result))
    score_keys = sorted({key for point in result.history for key in point.scores})
    with (directory / "history.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["evaluations", "elapsed_seconds", *score_keys])
        writer.writeheader()
        for point in result.history:
            writer.writerow(
                dict(
                    evaluations=point.evaluations,
                    elapsed_seconds=point.elapsed_seconds,
                    **point.scores,
                )
            )


def read_result(path: Path) -> OptimizationResult:
    try:
        payload = read_json(Path(path))
        if set(payload) != {"biclusters", "history", "metadata"}:
            raise ValueError("Unknown result fields")
        result = OptimizationResult(
            [Bicluster(tuple(b["rows"]), tuple(b["columns"])) for b in payload["biclusters"]],
            [ProgressRecord(**point) for point in payload["history"]],
            payload["metadata"],
        )
        validate_result(result)
        return result
    except (KeyError, TypeError) as error:
        raise ValueError("Malformed result file") from error


def _artifact(directory: Path, relative: str) -> Path:
    if not isinstance(relative, str):
        raise ValueError("Artifact path must be a relative string")  # noqa: TRY004 - artifact validation boundary
    path = (directory / relative).resolve()
    if not path.is_relative_to(directory.resolve()) or not path.is_file():
        raise ValueError(f"Missing or invalid listed artifact: {relative}")
    return path


def load_experiment(directory: Path) -> tuple[ExpressionData, list[OptimizationResult], dict]:
    directory = Path(directory).resolve()
    manifest = read_json(directory / "manifest.json")
    config = read_json(directory / "effective_config.json")
    if manifest["schema_version"] != 1 or manifest["objective"] != config["objective"]:
        raise ValueError("Manifest/config objective identity mismatch")
    with np.load(directory / "dataset.npz", allow_pickle=False) as arrays:
        data = ExpressionData(
            arrays["values"],
            tuple(arrays["gene_ids"].tolist()),
            tuple(arrays["condition_ids"].tolist()),
        )
    fingerprint = dataset_fingerprint(data)
    if fingerprint != manifest["dataset_fingerprint"]:
        raise ValueError("Dataset fingerprint mismatch")
    results, seen = [], set()
    for entry in manifest["runs"]:
        identity = (entry["algorithm"], entry["seed"])
        if identity in seen:
            raise ValueError("Duplicate run in manifest")
        seen.add(identity)
        path = _artifact(directory, entry["path"])
        if entry["status"] == "failed":
            failure = read_json(path)
            if (failure["algorithm"], failure["seed"]) != identity or not failure["reason"]:
                raise ValueError("Invalid failed-run record")
            continue
        if entry["status"] != "success":
            raise ValueError("Unknown run status")
        result = read_result(path)
        meta = result.metadata
        if (
            (meta["algorithm"], meta["seed"]) != identity
            or meta["dataset_fingerprint"] != fingerprint
            or meta["dataset_shape"] != list(data.values.shape)
            or meta["objective"] != manifest["objective"]
        ):
            raise ValueError("Result dataset/objective identity mismatch")
        score = score_bicluster(
            data,
            result.biclusters[0],
            **{k: meta["objective"][k] for k in ("m1", "m2", "variance_epsilon")},
        )
        if not score.valid:
            raise ValueError("Saved solution is not feasible for saved data")
        for key, value in asdict(score).items():
            saved = meta["best_score"][key]
            matches = (
                np.isclose(value, saved, rtol=1e-10, atol=1e-12)
                if type(value) is float
                else value == saved
            )
            if not matches:
                raise ValueError("Saved objective components disagree with actual data")
        results.append(result)
    return data, results, manifest


def load_results(directory: Path) -> list[OptimizationResult]:
    return load_experiment(directory)[1]
