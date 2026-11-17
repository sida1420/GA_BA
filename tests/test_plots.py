import itertools
from copy import deepcopy
from xml.etree import ElementTree

import matplotlib
import numpy as np
import pytest
from matplotlib.figure import Figure
from PIL import Image

from iga_iba import plots
from iga_iba.types import ExpressionData


@pytest.fixture
def figures(monkeypatch):
    captured = []
    original = Figure.savefig

    def save(figure, *args, **kwargs):
        captured.append(figure)
        return original(figure, *args, **kwargs)

    monkeypatch.setattr(Figure, "savefig", save)
    return captured


def test_shared_figures_accept_multiple_algorithms(
    expression_data, shared_results, tmp_path, figures
):
    paths = plots.plot_heatmap(expression_data, shared_results[0], tmp_path)
    paths += plots.plot_convergence(shared_results, tmp_path)
    paths += plots.plot_comparison(shared_results, tmp_path)
    assert len(paths) == 8
    for path in paths:
        if path.suffix == ".png":
            with Image.open(path) as image:
                image.verify()
        else:
            assert ElementTree.parse(path).getroot().tag.endswith("svg")
    np.testing.assert_array_equal(
        figures[0].axes[0].collections[0].get_array(), expression_data.values
    )
    assert [x.get_text() for x in figures[0].axes[0].get_xticklabels()] == list(
        expression_data.condition_ids
    )
    assert matplotlib.get_backend().lower() == "agg"
    from matplotlib import pyplot as plt

    assert plt.get_fignums() == []


def test_convergence_uses_step_alignment_and_stops_aggregate_at_shortest_run(
    shared_results, tmp_path, figures
):
    plots.plot_convergence(shared_results, tmp_path)
    axis = figures[0].axes[0]
    median = next(line for line in axis.lines if line.get_label() == "ga")
    np.testing.assert_array_equal(median.get_xdata(), [8, 10, 20])
    np.testing.assert_allclose(median.get_ydata(), [5.5, 4.25, 3.0])
    assert "evaluations" in axis.get_xlabel().lower()
    assert "lower is better" in axis.get_ylabel().lower()


def test_disjoint_seed_histories_keep_their_actual_endpoints(shared_results, tmp_path, figures):
    from dataclasses import replace

    runs = deepcopy(shared_results[:2])
    runs[1].history = [
        replace(runs[1].history[0], evaluations=30),
        replace(runs[1].history[-1], evaluations=40),
    ]
    runs[1].metadata["evaluations"] = 40
    runs[1].metadata["settings"]["max_evaluations"] = 40
    plots.plot_convergence(runs, tmp_path)
    axis = figures[0].axes[0]
    assert len(axis.lines) == 2 and not axis.collections
    np.testing.assert_array_equal(axis.lines[0].get_xdata(), [6, 10, 25])
    np.testing.assert_array_equal(axis.lines[1].get_xdata(), [30, 40])
    assert [text.get_text() for text in axis.get_legend().get_texts()] == ["ga"]


def test_palette_is_stable_under_input_reordering(shared_results, tmp_path, figures):
    plots.plot_convergence(shared_results, tmp_path / "one")
    first = {
        line.get_label(): line.get_color()
        for line in figures[-1].axes[0].lines
        if line.get_label() in ("ga", "ba")
    }
    plots.plot_convergence(shared_results[::-1], tmp_path / "two")
    second = {
        line.get_label(): line.get_color()
        for line in figures[-1].axes[0].lines
        if line.get_label() in ("ga", "ba")
    }
    assert first == second == {"ga": "#2563eb", "ba": "#ea580c"}


def test_real_ga_ba_convergence_matches_saved_scores(completed_mixed_experiment, tmp_path, figures):
    from iga_iba.results import load_experiment

    _, results, _ = load_experiment(completed_mixed_experiment)
    plots.plot_convergence(results, tmp_path)
    axis = figures[-1].axes[0]
    for name, color in (("ga", "#2563eb"), ("ba", "#ea580c")):
        runs = [result for result in results if result.metadata["algorithm"] == name]
        line = next(line for line in axis.lines if line.get_label() == name)
        grid = line.get_xdata()
        assert grid[-1] == min(result.history[-1].evaluations for result in runs)
        aligned = np.array(
            [
                [
                    next(
                        point.scores["best_cost"]
                        for point in reversed(result.history)
                        if point.evaluations <= evaluation
                    )
                    for evaluation in grid
                ]
                for result in runs
            ]
        )
        np.testing.assert_allclose(line.get_ydata(), np.median(aligned, axis=0))
        from matplotlib.colors import to_rgba

        band = next(
            band
            for band in axis.collections
            if np.allclose(band.get_facecolor()[0][:3], to_rgba(color)[:3])
        )
        vertices = band.get_paths()[0].vertices
        for index, evaluation in enumerate(grid):
            expected = np.percentile(aligned[:, index], [25, 75])
            if index + 1 < len(grid):
                # Step polygons have two levels at a boundary; inspect the interval interior.
                midpoint = (evaluation + grid[index + 1]) / 2
                ordinates = [
                    left[1]
                    for left, right in itertools.pairwise(vertices)
                    if left[1] == right[1]
                    and min(left[0], right[0]) < midpoint < max(left[0], right[0])
                ]
                np.testing.assert_allclose([min(ordinates), max(ordinates)], expected)
            else:
                ordinates = vertices[vertices[:, 0] == evaluation, 1]
                assert all(np.isclose(ordinates, bound).any() for bound in expected)
        assert line.get_color() == color
    assert "evaluations" in axis.get_xlabel().lower()


def test_one_run_and_missing_initial_best_are_supported(shared_results, tmp_path):
    from dataclasses import replace

    single = deepcopy(shared_results[0])
    single.history[0] = replace(single.history[0], scores={"valid_count": 0.0})
    assert len(plots.plot_convergence([single], tmp_path)) == 2
    assert len(plots.plot_comparison([single], tmp_path)) == 4
    assert plots.plot_convergence([], tmp_path) == []
    assert plots.plot_comparison([], tmp_path) == []


@pytest.mark.parametrize("field", ["dataset_fingerprint", "objective"])
def test_incompatible_comparisons_rejected(shared_results, tmp_path, field):
    changed = deepcopy(shared_results)
    if field == "objective":
        changed[1].metadata[field]["m1"] = 99.0
    else:
        changed[1].metadata[field] = "0" * 64
    with pytest.raises(ValueError):
        plots.plot_convergence(changed, tmp_path)
    with pytest.raises(ValueError):
        plots.plot_comparison(changed, tmp_path)


def test_heatmap_checks_actual_dataset(expression_data, shared_results, tmp_path):
    other = ExpressionData(
        expression_data.values + 1, expression_data.gene_ids, expression_data.condition_ids
    )
    with pytest.raises(ValueError, match="fingerprint"):
        plots.plot_heatmap(other, shared_results[0], tmp_path)


def test_long_labels_are_thinned_without_changing_ids(shared_results, tmp_path, figures):
    from dataclasses import asdict

    from iga_iba.objectives import score_bicluster
    from iga_iba.results import dataset_fingerprint
    from iga_iba.types import Bicluster

    ids = tuple(f"long_original_identifier_{'x' * 60}_{i}" for i in range(80))
    data = ExpressionData(np.arange(6400, dtype=float).reshape(80, 80), ids, ids)
    result = deepcopy(shared_results[0])
    result.biclusters = [Bicluster(tuple(range(70)), tuple(range(70)))]
    score = score_bicluster(data, result.biclusters[0], m1=1, m2=10)
    result.metadata.update(
        dataset_fingerprint=dataset_fingerprint(data),
        dataset_shape=[80, 80],
        best_score=asdict(score),
    )
    result.history[-1].scores["best_cost"] = score.cost
    plots.plot_heatmap(data, result, tmp_path)
    axis = figures[0].axes[0]
    assert len(axis.get_xticklabels()) <= 40
    assert len(axis.get_yticklabels()) <= 40
    assert len({tick.get_text() for tick in axis.get_xticklabels()}) == len(axis.get_xticklabels())
    assert len({tick.get_text() for tick in axis.get_yticklabels()}) == len(axis.get_yticklabels())
    assert data.gene_ids == ids
