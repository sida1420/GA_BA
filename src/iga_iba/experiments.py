"""Execute configured optimization runs and save their shared result artifacts.

Configuration parsing, artifact storage, and command-line handling have dedicated
modules. Legacy imports below remain available for existing callers.
"""

import csv
import importlib.metadata
import platform
import sys
from collections.abc import Sequence
from dataclasses import asdict
from itertools import product
from pathlib import Path

import numpy as np

from .algorithms.ba import BA
from .algorithms.ga import GA
from .algorithms.hybrid import HybridIGAIBA
from .algorithms.iba import IBA
from .algorithms.iga import IGA
from .config import HYBRID_OPERATOR_DEFAULTS, IGA_RATE_DEFAULTS, load_config, resolved_settings
from .data import load_expression, make_synthetic
from .metrics import result_metrics
from .objectives import objective_settings
from .results import (
    dataset_fingerprint,
    load_experiment,
    load_results,
    read_result,
    validate_result,
    write_json,
    write_result,
)

__all__ = [
    "dataset_fingerprint",
    "load_config",
    "load_experiment",
    "load_results",
    "main",
    "read_result",
    "resolved_settings",
    "run_experiment",
    "validate_result",
    "write_result",
]

_OPTIMIZERS = {"ga": GA, "ba": BA, "iga": IGA, "iba": IBA, "hybrid": HybridIGAIBA}


def run_experiment(config_path: Path, *, output_dir: Path | None = None) -> Path:
    cfg = load_config(config_path)
    if cfg["data"]["source"] == "synthetic":
        data, truth = make_synthetic(seed=cfg["data"]["synthetic_seed"])
        dataset_id = f"synthetic_40x12_seed_{cfg['data']['synthetic_seed']}"
    else:
        data, truth = load_expression(Path(cfg["data"]["path"])), None
        dataset_id = Path(cfg["data"]["path"]).stem
    algorithms = cfg["experiment"]["algorithms"]
    settings_by_algorithm = {
        name: resolved_settings(cfg, data.values.shape, algorithm=name) for name in algorithms
    }
    settings = settings_by_algorithm[algorithms[0]]
    for name in ("ga", "iga", "iba"):
        if name not in cfg:
            continue
        optimizer_settings = settings_by_algorithm.get(name) or resolved_settings(
            cfg, data.values.shape, algorithm=name
        )
        rate_keys = ("mutation_probability",)
        if name == "iga":
            rate_keys += tuple(IGA_RATE_DEFAULTS)
        cfg[name].update({key: optimizer_settings[key] for key in rate_keys})
    for key in ("m1", "m2", "variance_epsilon"):
        cfg["objective"][key] = settings[key]
    if "hybrid" in cfg:
        hybrid_settings = settings_by_algorithm.get("hybrid") or resolved_settings(
            cfg, data.values.shape, algorithm="hybrid"
        )
        cfg["hybrid"].update({key: hybrid_settings[key] for key in HYBRID_OPERATOR_DEFAULTS})
        for key in ("stagnation_sweeps", "cooldown_sweeps"):
            if key in hybrid_settings:
                cfg["hybrid"][key] = hybrid_settings[key]
    output = Path(output_dir or cfg["experiment"]["output_dir"]).resolve()
    output.mkdir(parents=True, exist_ok=False)
    cfg["experiment"]["output_dir"] = str(output)
    write_json(output / "effective_config.json", cfg)
    np.savez_compressed(
        output / "dataset.npz",
        values=np.asarray(data.values, dtype=np.float64),
        gene_ids=np.asarray(data.gene_ids, dtype=str),
        condition_ids=np.asarray(data.condition_ids, dtype=str),
    )
    fingerprint = dataset_fingerprint(data)
    manifest = {
        "schema_version": 1,
        "dataset_id": dataset_id,
        "dataset_fingerprint": fingerprint,
        "objective": objective_settings(settings),
        "visualization": cfg["visualization"],
        "planted_truth": asdict(truth) if truth is not None else None,
        "runs": [],
    }
    environment = {
        "python": sys.version,
        "platform": platform.platform(),
        "processor": platform.processor(),
        "packages": {
            name: importlib.metadata.version(name)
            for name in ("numpy", "pandas", "matplotlib", "seaborn")
        },
    }
    summaries = []
    for algorithm, seed in product(algorithms, cfg["experiment"]["seeds"]):
        run_id = f"{algorithm}_seed_{seed}"
        run_dir = output / "runs" / run_id
        try:
            result = _OPTIMIZERS[algorithm](settings_by_algorithm[algorithm]).optimize(
                data, seed=seed
            )
        except ValueError as error:
            run_dir.mkdir(parents=True)
            failure = {"algorithm": algorithm, "seed": seed, "reason": str(error)}
            write_json(run_dir / "error.json", failure)
            manifest["runs"].append(
                {
                    "algorithm": algorithm,
                    "seed": seed,
                    "status": "failed",
                    "path": f"runs/{run_id}/error.json",
                }
            )
        else:
            result.metadata.update(
                schema_version=1,
                run_id=run_id,
                dataset_id=dataset_id,
                dataset_fingerprint=fingerprint,
                dataset_shape=list(data.values.shape),
                preprocessing=cfg["preprocessing"],
                environment=environment,
                metrics=result_metrics(result.biclusters[0], truth),
            )
            write_result(result, run_dir)
            manifest["runs"].append(
                {
                    "algorithm": algorithm,
                    "seed": seed,
                    "status": "success",
                    "path": f"runs/{run_id}/result.json",
                }
            )
            score = result.metadata["best_score"]
            summaries.append(
                {
                    "algorithm": algorithm,
                    "seed": seed,
                    "cost": score["cost"],
                    "mean_correlation": score["mean_correlation"],
                    "genes": score["gene_count"],
                    "conditions": score["condition_count"],
                    "elapsed_seconds": result.metadata["elapsed_seconds"],
                    "evaluations": result.metadata["evaluations"],
                    "cell_jaccard": result.metadata["metrics"]["cell_jaccard"]["value"],
                }
            )
        write_json(output / "manifest.json", manifest)
    with (output / "summary.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = [
            "algorithm",
            "seed",
            "cost",
            "mean_correlation",
            "genes",
            "conditions",
            "elapsed_seconds",
            "evaluations",
            "cell_jaccard",
        ]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(summaries)
    return output


def main(argv: Sequence[str] | None = None) -> int:
    """Compatibility entry point; new command-line code lives in :mod:`iga_iba.cli`."""
    from .cli import main as cli_main

    return cli_main(argv)
