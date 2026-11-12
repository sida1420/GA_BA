import json

import numpy as np
import pytest

from iga_iba.experiments import run_experiment
from iga_iba.results import load_experiment, validate_result


def test_corrupted_dataset_rejected(small_config, tmp_path):
    output = run_experiment(small_config, output_dir=tmp_path / "run")
    data, _, _ = load_experiment(output)
    changed = data.values.copy()
    changed[0, 0] += 1
    np.savez_compressed(
        output / "dataset.npz",
        values=changed,
        gene_ids=data.gene_ids,
        condition_ids=data.condition_ids,
    )
    with pytest.raises(ValueError, match="fingerprint"):
        load_experiment(output)


@pytest.mark.parametrize("corruption", ["index", "nan", "objective", "missing", "score"])
def test_invalid_artifacts_rejected(small_config, tmp_path, corruption):
    output = run_experiment(small_config, output_dir=tmp_path / "run")
    path = output / "runs/ga_seed_0/result.json"
    content = json.loads(path.read_text())
    if corruption == "index":
        content["biclusters"][0]["rows"] = [-1, 0]
    elif corruption == "nan":
        content["history"][0]["scores"]["best_cost"] = float("nan")
    elif corruption == "objective":
        content["metadata"]["objective"]["m1"] = 9.0
    elif corruption == "score":
        content["metadata"]["best_score"]["mean_correlation"] = 0.0
    else:
        path.unlink()
    if corruption != "missing":
        path.write_text(json.dumps(content), encoding="utf-8")
    with pytest.raises((ValueError, OSError)):
        load_experiment(output)


@pytest.mark.parametrize(
    "bad_metrics",
    [
        None,
        {"cell_jaccard": {"value": 999.0, "status": "unavailable", "reason": "No membership"}},
        {"cell_jaccard": {"value": 999.0, "status": "available", "reason": None}},
        {"ari": {"value": -2.0, "status": "available", "reason": None}},
        {"fmi": {"value": None, "status": "available", "reason": None}},
        {"silhouette": {"value": None, "status": "unavailable", "reason": ""}},
        {"davies_bouldin": {"value": -1.0, "status": "available", "reason": None}},
    ],
)
def test_saved_metric_values_and_statuses_are_validated(shared_results, bad_metrics):
    from copy import deepcopy

    result = deepcopy(shared_results[0])
    result.metadata["metrics"] = bad_metrics
    with pytest.raises(ValueError, match="[Mm]etric"):
        validate_result(result)


def test_actual_ba_result_round_trips_shared_schema(mixed_config, tmp_path):
    from dataclasses import asdict

    from iga_iba.results import read_result, write_result

    output = run_experiment(mixed_config, output_dir=tmp_path / "mixed")
    _, results, _ = load_experiment(output)
    actual = next(result for result in results if result.metadata["algorithm"] == "ba")
    write_result(actual, tmp_path / "ba_copy")
    loaded = read_result(tmp_path / "ba_copy/result.json")
    assert asdict(loaded) == asdict(actual)
    assert loaded.metadata["metrics"]["fmi"]["value"] is None
