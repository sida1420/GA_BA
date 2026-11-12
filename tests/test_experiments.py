import json
from dataclasses import asdict

import pytest

from iga_iba.experiments import run_experiment
from iga_iba.results import (
    dataset_fingerprint,
    load_experiment,
    load_results,
    read_result,
    write_result,
)


def test_experiment_round_trip_and_effective_mutation(small_config, tmp_path):
    output = run_experiment(small_config, output_dir=tmp_path / "run")
    data, results, manifest = load_experiment(output)
    assert len(results) == 2
    assert data.values.shape == (40, 12)
    assert all(r.metadata["settings"]["mutation_probability"] == 1 / 52 for r in results)
    assert all(r.metadata["evaluations"] == 16 for r in results)
    assert manifest["dataset_fingerprint"] == dataset_fingerprint(data)
    assert (output / "summary.csv").exists()
    assert (output / "runs/ga_seed_0/history.csv").exists()
    assert results[0].metadata["metrics"]["fmi"]["value"] is None
    assert results[0].metadata["metrics"]["cell_jaccard"]["status"] == "available"
    assert len(load_results(output)) == 2
    copy_dir = tmp_path / "copy"
    write_result(results[0], copy_dir)
    assert asdict(read_result(copy_dir / "result.json")) == asdict(results[0])
    effective = json.loads((output / "effective_config.json").read_text())
    assert effective["ga"]["mutation_probability"] == 1 / 52
    with pytest.raises(FileExistsError):
        run_experiment(small_config, output_dir=output)


def test_all_failed_runs_are_saved(small_config, tmp_path):
    csv_path = tmp_path / "constant.csv"
    csv_path.write_text("gene_id,x,y\na,1,1\nb,2,2\n", encoding="utf-8")
    text = small_config.read_text().replace('source = "synthetic"', 'source = "csv"')
    small_config.write_text(text.replace('path = ""', 'path = "constant.csv"'), encoding="utf-8")
    output = run_experiment(small_config, output_dir=tmp_path / "failed")
    _, results, manifest = load_experiment(output)
    assert results == []
    assert all(run["status"] == "failed" for run in manifest["runs"])
    assert (output / "runs/ga_seed_0/error.json").exists()


def test_mixed_experiment_saves_real_ga_and_ba_results(mixed_config, tmp_path):
    import csv

    output = run_experiment(mixed_config, output_dir=tmp_path / "mixed")
    data, results, manifest = load_experiment(output)
    assert len(results) == 4
    assert {r.metadata["run_id"] for r in results} == {
        "ga_seed_0",
        "ga_seed_1",
        "ba_seed_0",
        "ba_seed_1",
    }
    assert all(r.metadata["dataset_fingerprint"] == dataset_fingerprint(data) for r in results)
    assert len({json.dumps(r.metadata["objective"], sort_keys=True) for r in results}) == 1
    for result in results:
        if result.metadata["algorithm"] == "ba":
            assert result.metadata["variant"] == "binary_v_atan_v1"
            assert result.metadata["evaluations"] == 18
            assert "tournament_size" not in result.metadata["settings"]
        else:
            assert result.metadata["evaluations"] == 16
    assert all(run["status"] == "success" for run in manifest["runs"])
    with (output / "summary.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 4 and {row["algorithm"] for row in rows} == {"ga", "ba"}
    effective = json.loads((output / "effective_config.json").read_text())
    assert effective["ga"]["mutation_probability"] == 1 / 52
    assert effective["ba"]["frequency_max"] == 2.0


def test_ba_only_experiment_needs_no_ga_section(mixed_config, tmp_path):
    import re

    text = mixed_config.read_text().replace('algorithms = ["ga", "ba"]', 'algorithms = ["ba"]')
    mixed_config.write_text(re.sub(r"\[ga\]\n.*?(?=\[objective\])", "", text, flags=re.DOTALL))
    output = run_experiment(mixed_config, output_dir=tmp_path / "ba_only")
    _, results, _ = load_experiment(output)
    assert len(results) == 2
    assert all(result.metadata["algorithm"] == "ba" for result in results)


@pytest.mark.parametrize(
    "fixture,first,second",
    [("mixed_config", "ga", "ba"), ("ga_iga_config", "ga", "iga"), ("ba_iba_config", "ba", "iba")],
)
def test_algorithm_order_does_not_change_seeded_results(fixture, first, second, tmp_path, request):
    config = request.getfixturevalue(fixture)
    first_dir = run_experiment(config, output_dir=tmp_path / "forward")
    config.write_text(
        config.read_text().replace(
            f'algorithms = ["{first}", "{second}"]', f'algorithms = ["{second}", "{first}"]'
        )
    )
    second_dir = run_experiment(config, output_dir=tmp_path / "reverse")

    def numerical(results):
        return {
            r.metadata["run_id"]: (
                r.biclusters,
                r.metadata["best_score"],
                [(p.evaluations, p.scores) for p in r.history],
            )
            for r in results
        }

    assert numerical(load_results(first_dir)) == numerical(load_results(second_dir))


@pytest.mark.parametrize("iga_only", [False, True])
def test_experiment_saves_real_iga_runs_and_resolved_settings(ga_iga_config, tmp_path, iga_only):
    if iga_only:
        text = ga_iga_config.read_text().replace(
            'algorithms = ["ga", "iga"]', 'algorithms = ["iga"]'
        )
        start, end = text.index("[ga]"), text.index("[objective]")
        ga_iga_config.write_text(text[:start] + text[end:])
    output = run_experiment(ga_iga_config, output_dir=tmp_path / "comparison")
    data, runs, manifest = load_experiment(output)
    ids = {"iga_seed_0", "iga_seed_1"}
    if not iga_only:
        ids.update(("ga_seed_0", "ga_seed_1"))
    assert len(runs) == len(manifest["runs"]) == len(ids)
    assert {r.metadata["run_id"] for r in runs} == ids
    assert all(r.metadata["objective"] == manifest["objective"] for r in runs)
    assert all(r.metadata["dataset_fingerprint"] == dataset_fingerprint(data) for r in runs)
    for run in runs:
        if run.metadata["algorithm"] == "iga":
            assert run.metadata["variant"] == "adaptive_ga_v1"
            assert run.metadata["settings"]["adaptive_mutation"] is True
            assert run.metadata["settings"]["mutation_probability"] == 1 / 52
            assert run.metadata["evaluations"] == 16
    effective = json.loads((output / "effective_config.json").read_text())
    assert effective["iga"]["mutation_probability"] == 1 / 52
    assert ("ga" in effective) is not iga_only


def test_inactive_iga_mutation_is_resolved_in_saved_settings(ga_iga_config, tmp_path):
    ga_iga_config.write_text(
        ga_iga_config.read_text().replace('algorithms = ["ga", "iga"]', 'algorithms = ["ga"]')
    )
    output = run_experiment(ga_iga_config, output_dir=tmp_path / "ga_with_iga_settings")
    effective = json.loads((output / "effective_config.json").read_text())
    assert effective["iga"]["mutation_probability"] == 1 / 52
    assert len(load_results(output)) == 2


@pytest.mark.parametrize("iba_only", [False, True])
def test_experiment_saves_real_iba_runs_and_resolved_settings(ba_iba_config, tmp_path, iba_only):
    if iba_only:
        text = ba_iba_config.read_text().replace(
            'algorithms = ["ba", "iba"]', 'algorithms = ["iba"]'
        )
        start, end = text.index("[ba]"), text.index("[iba]")
        ba_iba_config.write_text(text[:start] + text[end:])
    output = run_experiment(ba_iba_config, output_dir=tmp_path / "comparison")
    data, runs, manifest = load_experiment(output)
    ids = {"iba_seed_0", "iba_seed_1"}
    if not iba_only:
        ids.update(("ba_seed_0", "ba_seed_1"))
    assert len(runs) == len(manifest["runs"]) == len(ids)
    assert {r.metadata["run_id"] for r in runs} == ids
    assert all(r.metadata["objective"] == manifest["objective"] for r in runs)
    assert all(r.metadata["dataset_fingerprint"] == dataset_fingerprint(data) for r in runs)
    assert all(r.metadata["evaluations"] == 18 for r in runs)
    for run in runs:
        if run.metadata["algorithm"] == "iba":
            assert run.metadata["variant"] == "binary_v_atan_iba_v1"
            assert run.metadata["settings"]["mutation_probability"] == 1 / 52
            assert run.metadata["settings"]["inertia_min"] == 0.4
    effective = json.loads((output / "effective_config.json").read_text())
    assert effective["iba"]["mutation_probability"] == 1 / 52
    assert effective["iba"]["inertia_schedule"] == "arctan_decay"
    assert ("ba" in effective) is not iba_only


@pytest.mark.parametrize("fixture,name", [("mixed_config", "ba"), ("ba_iba_config", "iba")])
def test_one_bat_failure_does_not_hide_other_runs(fixture, name, tmp_path, monkeypatch, request):
    from iga_iba.algorithms import BA, IBA

    config = request.getfixturevalue(fixture)
    optimizer = {"ba": BA, "iba": IBA}[name]
    original = optimizer.optimize

    def fail_one(self, data, *, seed):
        if seed == 0:
            raise ValueError("controlled failure")
        return original(self, data, seed=seed)

    monkeypatch.setattr(optimizer, "optimize", fail_one)
    output = run_experiment(config, output_dir=tmp_path / "partial")
    _, results, manifest = load_experiment(output)
    assert len(results) == 3
    assert sum(item["status"] == "failed" for item in manifest["runs"]) == 1
    failure = json.loads((output / f"runs/{name}_seed_0/error.json").read_text())
    assert failure == {"algorithm": name, "seed": 0, "reason": "controlled failure"}


def test_persistence_errors_are_not_recorded_as_optimizer_failures(
    mixed_config, tmp_path, monkeypatch
):
    from iga_iba import experiments

    def fail_write(*args):
        raise ValueError("storage validation failed")

    monkeypatch.setattr(experiments, "write_result", fail_write)
    with pytest.raises(ValueError, match="storage validation failed"):
        run_experiment(mixed_config, output_dir=tmp_path / "storage_error")
