import csv
import json
import subprocess
import sys
from contextlib import nullcontext

import pytest

from scripts import tuning


class InlinePool:
    def map(self, function, jobs):
        return map(function, jobs)


@pytest.mark.parametrize("module", ["scripts.tune_iga", "scripts.tune_iba", "scripts.tune_hybrid"])
def test_tuning_module_entry_point(module):
    result = subprocess.run(
        [sys.executable, "-m", module, "--help"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert "--workers" in result.stdout and "--output" in result.stdout


def test_tuning_selects_from_training_before_validation(monkeypatch, tmp_path):
    output = tmp_path / "study"
    monkeypatch.setattr(tuning, "ProcessPoolExecutor", lambda **kwargs: nullcontext(InlinePool()))
    training_costs = {"baseline": 3.0, "training_best": 1.0, "validation_best": 2.0}
    validation_costs = {"baseline": 1.0, "training_best": 5.0, "validation_best": 0.0}
    evaluated = []

    def trial(job):
        name, _, dataset, seed, budget = job
        if dataset == 2:
            selected = json.loads((output / "selected.json").read_text())
            assert selected["configuration"] == "training_best"
        evaluated.append((dataset, name))
        costs = training_costs if dataset == 1 else validation_costs
        return {
            "configuration": name,
            "dataset_seed": dataset,
            "optimizer_seed": seed,
            "evaluations": budget,
            "final_cost": costs[name],
        }

    winner = tuning.run_study(
        candidates={name: {} for name in training_costs},
        references=["baseline"],
        train=[(1, 0)],
        validation=[(2, 1)],
        stages=[(100, 1)],
        run_trial=trial,
        output=output,
        workers=1,
    )
    assert winner == "training_best"
    assert (2, "validation_best") not in evaluated
    assert json.loads((output / "protocol.json").read_text())["train"] == [[1, 0]]


def test_completed_trial_rows_survive_a_later_failure(tmp_path):
    path = tmp_path / "trials.csv"

    def trial(job):
        name, *_ = job
        if name == "fails":
            raise RuntimeError("controlled trial failure")
        return {"configuration": name, "final_cost": 1.0}

    with pytest.raises(RuntimeError, match="controlled trial failure"):
        tuning.evaluate(
            InlinePool(),
            {"works": {}, "fails": {}},
            ["works", "fails"],
            [(1, 0)],
            100,
            path,
            run_trial=trial,
        )
    with path.open(newline="") as stream:
        assert list(csv.DictReader(stream)) == [{"configuration": "works", "final_cost": "1.0"}]


def test_eligible_baseline_can_win_without_duplicate_trials(monkeypatch, tmp_path):
    monkeypatch.setattr(tuning, "ProcessPoolExecutor", lambda **kwargs: nullcontext(InlinePool()))
    observed = []

    def trial(job):
        name, _, dataset, seed, budget = job
        assert (name, dataset, seed, budget) not in observed
        observed.append((name, dataset, seed, budget))
        if dataset == 2:
            assert (
                json.loads((tmp_path / "study/selected.json").read_text())["configuration"]
                == "baseline"
            )
            assert (tmp_path / "study/frozen_config.txt").read_text() == "baseline"
        return {"configuration": name, "final_cost": 1.0 if name == "baseline" else 2.0}

    winner = tuning.run_study(
        candidates={"baseline": {}, "sample": {}},
        references=["baseline"],
        eligible_references=["baseline"],
        on_selected=lambda name, overrides: (tmp_path / "study/frozen_config.txt").write_text(name),
        train=[(1, 0)],
        validation=[(2, 1)],
        stages=[(10, 1), (20, 1)],
        run_trial=trial,
        output=tmp_path / "study",
        workers=1,
    )
    assert winner == "baseline"
    assert len([item for item in observed if item[0] == "baseline"]) == 3
