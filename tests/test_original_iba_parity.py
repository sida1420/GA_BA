"""Pin the original IBA behavior before enabling a genetic phase."""

from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

from iga_iba.algorithms import ba, hybrid, iba
from iga_iba.algorithms.base import SearchContext
from iga_iba.config import load_config, resolved_settings
from iga_iba.types import ExpressionData

CONFIGS = Path(__file__).resolve().parents[1] / "configs"


def parity_configs():
    return (
        load_config(CONFIGS / "ba_iba_comparison.toml"),
        load_config(CONFIGS / "hybrid_original_iba_parity.toml"),
    )


def numerical_history(result):
    return [
        (p.evaluations, {k: v for k, v in p.scores.items() if k not in ("phase", "cycle")})
        for p in result.history
    ]


@pytest.mark.parametrize("shape", [(40, 12), (64, 6), (64, 25)])
@pytest.mark.parametrize("seed", [0, 11, 29])
@pytest.mark.parametrize(
    "budget,generations,evaluations,stop,horizon",
    [
        (50, 500, 50, "max_evaluations", 0),
        (51, 500, 51, "max_evaluations", 1),
        (137, 500, 137, "max_evaluations", 2),
        (200, 500, 200, "max_evaluations", 3),
        (10000, 2, 150, "max_generations", 2),
    ],
)
def test_original_iba_matches_hybrid_at_every_proposal(
    monkeypatch, shape, seed, budget, generations, evaluations, stop, horizon
):
    standalone, config = parity_configs()
    for cfg in (standalone, config):
        cfg["search"].update(max_evaluations=budget, max_generations=generations)
    data = ExpressionData(
        np.random.default_rng(607).normal(size=shape),
        tuple(f"gene_{i}" for i in range(shape[0])),
        tuple(f"condition_{i}" for i in range(shape[1])),
    )
    settings = resolved_settings(standalone, shape, algorithm="iba")
    hybrid_settings = resolved_settings(config, shape, algorithm="hybrid")
    assert hybrid_settings["iba"] == settings
    assert settings["mutation_probability"] == 1 / sum(shape)
    contexts = []

    class RecordedContext(SearchContext):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.proposals = []
            self.populations = []
            contexts.append(self)

        def evaluate(self, mask):
            candidate, score = super().evaluate(mask)
            self.proposals.append((candidate.tobytes(), score))
            return candidate, score

        def checkpoint(self, population, **kwargs):
            self.populations.append(
                (tuple(mask.tobytes() for mask in population.masks), tuple(population.scores))
            )
            super().checkpoint(population, **kwargs)

    monkeypatch.setattr(ba, "SearchContext", RecordedContext)
    monkeypatch.setattr(hybrid, "SearchContext", RecordedContext)
    reference = iba.IBA(settings).optimize(data, seed=seed)
    isolated = hybrid.HybridIGAIBA(hybrid_settings).optimize(data, seed=seed)
    assert reference.biclusters == isolated.biclusters
    assert numerical_history(reference) == numerical_history(isolated)
    for key in ("best_score", "objective", "evaluations", "stop_reason"):
        assert reference.metadata[key] == isolated.metadata[key]
    assert isolated.metadata["evaluations"] == evaluations
    assert isolated.metadata["stop_reason"] == stop
    assert isolated.metadata["inertia_horizon"] == horizon
    assert isolated.metadata["phase_evaluations"] == {
        "initialization": 50,
        "iba": evaluations - 50,
        "iga": 0,
    }
    assert contexts[0].proposals == contexts[1].proposals
    assert contexts[0].populations == contexts[1].populations
    assert contexts[0].rng.bit_generator.state == contexts[1].rng.bit_generator.state


def test_original_iba_parity_survives_saved_experiment(tmp_path):
    import json

    from iga_iba.experiments import run_experiment
    from iga_iba.results import load_experiment

    _, config = parity_configs()
    config = deepcopy(config)
    config["search"]["max_evaluations"] = 137
    config["experiment"]["seeds"] = [11]
    path = tmp_path / "parity.toml"
    lines = []
    for section, values in config.items():
        lines.append(f"[{section}]")
        lines.extend(f"{key} = {json.dumps(value)}" for key, value in values.items())
    path.write_text("\n".join(lines), encoding="utf-8")
    output = run_experiment(path, output_dir=tmp_path / "experiment")
    data, results, manifest = load_experiment(output)
    assert len(results) == 2
    reference = next(r for r in results if r.metadata["algorithm"] == "iba")
    isolated = next(r for r in results if r.metadata["algorithm"] == "hybrid")
    original, _ = parity_configs()
    expected = iba.IBA(
        resolved_settings(
            {**original, "search": config["search"]}, data.values.shape, algorithm="iba"
        )
    ).optimize(data, seed=11)
    assert reference.biclusters == isolated.biclusters == expected.biclusters
    assert (
        numerical_history(reference) == numerical_history(isolated) == numerical_history(expected)
    )
    assert reference.metadata["dataset_fingerprint"] == isolated.metadata["dataset_fingerprint"]
    assert reference.metadata["best_score"] == isolated.metadata["best_score"]
    assert manifest["objective"]["m1"] == 1 and manifest["objective"]["m2"] == 10
