"""Shared figures over schema-v1 results, independent of optimizer internals."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Sequence
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns

from .results import dataset_fingerprint, validate_result
from .types import ExpressionData, OptimizationResult

_COLORS = {
    "ga": "#2563eb",
    "ba": "#ea580c",
    "iga": "#16a34a",
    "iba": "#9333ea",
    "hybrid": "#dc2626",
}
_FALLBACK = ("#0891b2", "#a16207", "#be185d", "#475569", "#4f46e5")


def _color(algorithm: str) -> str:
    index = int(hashlib.sha256(algorithm.encode()).hexdigest()[:8], 16) % len(_FALLBACK)
    return _COLORS.get(algorithm, _FALLBACK[index])


def _compatible(results: Sequence[OptimizationResult]) -> None:
    for result in results:
        validate_result(result)
    identities = {
        (r.metadata["dataset_fingerprint"], json.dumps(r.metadata["objective"], sort_keys=True))
        for r in results
    }
    if len(identities) > 1:
        raise ValueError("Cannot compare different dataset fingerprints or objective settings")


def _save(figure, output_dir: Path, name: str, formats: Sequence[str], dpi: int) -> list[Path]:
    try:
        if not formats or any(fmt not in ("png", "svg") for fmt in formats):
            raise ValueError("Figure formats must be PNG or SVG")
        directory = Path(output_dir)
        directory.mkdir(parents=True, exist_ok=True)
        paths = [directory / f"{name}.{fmt}" for fmt in formats]
        for path in paths:
            figure.savefig(path, dpi=dpi, facecolor="white", bbox_inches="tight")
        return paths
    finally:
        plt.close(figure)


def _decorate(axis) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", alpha=0.18)
    axis.set_axisbelow(True)


def _short_label(text: str, index: int) -> str:
    return text if len(text) <= 28 else f"{text[:10]}...{text[-8:]} [{index}]"


def _display_scale(values) -> float:
    """Keep tick generation and quantiles away from floating-point extremes."""
    largest = max((abs(float(value)) for value in values), default=0.0)
    if largest and (largest >= 1e100 or largest <= 1e-100):
        return 10.0 ** math.floor(math.log10(largest))
    return 1.0


def plot_heatmap(
    data: ExpressionData,
    result: OptimizationResult,
    output_dir: Path,
    *,
    formats: Sequence[str] = ("png", "svg"),
    dpi: int = 150,
    label: str | None = None,
) -> list[Path]:
    _compatible([result])
    if dataset_fingerprint(data) != result.metadata["dataset_fingerprint"]:
        raise ValueError("Heatmap dataset fingerprint does not match the result")
    bic = result.biclusters[0]
    values = data.values[np.ix_(bic.rows, bic.columns)]
    height = min(14, max(4.5, len(bic.rows) * 0.2))
    width = min(15, max(7, len(bic.columns) * 0.3))
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    sns.heatmap(
        values,
        ax=ax,
        cmap="vlag",
        vmin=float(data.values.min()),
        vmax=float(data.values.max()),
        xticklabels=False,
        yticklabels=False,
        cbar_kws={"label": "Expression (input units)"},
    )
    for indices, ids, axis in (
        (bic.columns, data.condition_ids, "x"),
        (bic.rows, data.gene_ids, "y"),
    ):
        positions = np.linspace(0, len(indices) - 1, min(40, len(indices)), dtype=int)
        labels = [_short_label(ids[indices[i]], indices[i]) for i in positions]
        if axis == "x":
            ax.set_xticks(positions + 0.5, labels=labels, rotation=60, ha="right", fontsize=8)
        else:
            ax.set_yticks(positions + 0.5, labels=labels, rotation=0, fontsize=8)
    ax.set(
        xlabel="Conditions",
        ylabel="Genes",
        title=f"{label or result.metadata['algorithm'].upper()} | seed {result.metadata['seed']} | "
        f"{len(bic.rows)} genes x {len(bic.columns)} conditions",
    )
    fig.supxlabel(
        "Dataset-wide color range; [index] maps abbreviated IDs to report tables", fontsize=8
    )
    return _save(fig, output_dir, result.metadata["run_id"] + "_heatmap", formats, dpi)


def plot_convergence(
    results: Sequence[OptimizationResult],
    output_dir: Path,
    *,
    formats: Sequence[str] = ("png", "svg"),
    dpi: int = 150,
) -> list[Path]:
    _compatible(results)
    if not results:
        return []
    scale = _display_scale(
        point.scores["best_cost"]
        for result in results
        for point in result.history
        if "best_cost" in point.scores
    )
    fig, ax = plt.subplots(figsize=(10, 5.5), layout="constrained")
    for algorithm in sorted({r.metadata["algorithm"] for r in results}):
        group = sorted(
            (r for r in results if r.metadata["algorithm"] == algorithm),
            key=lambda r: r.metadata["seed"],
        )
        trajectories = []
        seed_lines = []
        for result in group:
            points = [p for p in result.history if "best_cost" in p.scores]
            x = np.array([p.evaluations for p in points])
            y = np.array([p.scores["best_cost"] / scale for p in points])
            trajectories.append((x, y))
            seed_lines.extend(
                ax.step(
                    x,
                    y,
                    where="post",
                    color=_color(algorithm),
                    alpha=0.25,
                    linewidth=1,
                    label="_nolegend_",
                )
            )
        lower = max(x[0] for x, _ in trajectories)
        upper = min(x[-1] for x, _ in trajectories)
        if lower <= upper:
            grid = np.unique(
                np.concatenate(
                    [x[(x >= lower) & (x <= upper)] for x, _ in trajectories]
                    + [np.array([lower, upper])]
                )
            )
            values = np.array(
                [y[np.searchsorted(x, grid, side="right") - 1] for x, y in trajectories]
            )
            lo, median, hi = np.quantile(values, [0.25, 0.5, 0.75], axis=0)
            ax.step(
                grid,
                median,
                where="post",
                color=_color(algorithm),
                linewidth=2.5,
                label=algorithm,
                marker="o" if len(grid) == 1 else None,
            )
            ax.fill_between(grid, lo, hi, step="post", alpha=0.15, color=_color(algorithm))
        else:
            seed_lines[0].set_label(algorithm)
    ax.set(
        xlabel="Objective evaluations",
        ylabel=(
            "Best-so-far cost" + (f" / {scale:.0e}" if scale != 1 else "") + " (lower is better)"
        ),
        title="Convergence | seed traces, median and interquartile range",
    )
    ax.legend(title="Algorithm")
    _decorate(ax)
    return _save(fig, output_dir, "convergence", formats, dpi)


def _distribution(axis, results, getter, ylabel: str, title: str) -> None:
    algorithms = sorted({r.metadata["algorithm"] for r in results})
    values = [
        [
            getter(r)
            for r in sorted(results, key=lambda r: r.metadata["seed"])
            if r.metadata["algorithm"] == name
        ]
        for name in algorithms
    ]
    scale = _display_scale(value for group in values for value in group)
    if scale != 1:
        values = [[value / scale for value in group] for group in values]
        ylabel += f" / {scale:.0e}"
    boxes = axis.boxplot(
        values,
        positions=np.arange(len(algorithms)),
        widths=0.35,
        patch_artist=True,
        manage_ticks=False,
    )
    for i, (name, group, box) in enumerate(zip(algorithms, values, boxes["boxes"])):
        box.set(facecolor=_color(name), alpha=0.3)
        offset = np.linspace(-0.07, 0.07, len(group)) if len(group) > 1 else np.array([0])
        axis.scatter(i + offset, group, color=_color(name), s=30, zorder=3)
    axis.set_xticks(np.arange(len(algorithms)), labels=algorithms)
    axis.set(ylabel=ylabel, title=title)
    _decorate(axis)


def plot_comparison(
    results: Sequence[OptimizationResult],
    output_dir: Path,
    *,
    formats: Sequence[str] = ("png", "svg"),
    dpi: int = 150,
) -> list[Path]:
    _compatible(results)
    if not results:
        return []
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    for ax, key, label, title in zip(
        axes.flat,
        ("cost", "mean_correlation", "gene_count", "condition_count"),
        ("Cost (lower is better)", "Mean Pearson correlation", "Genes", "Conditions"),
        ("Final objective", "Coherence", "Selected genes", "Selected conditions"),
    ):
        _distribution(ax, results, lambda r, k=key: r.metadata["best_score"][k], label, title)
    axes[0, 1].set_ylim(-1.05, 1.05)
    fig.suptitle("Result quality | individual seeds and distributions")
    paths = _save(fig, output_dir, "quality", formats, dpi)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained")
    for ax, key, label, title in zip(
        axes,
        ("elapsed_seconds", "evaluations"),
        ("Seconds", "Objective evaluations"),
        ("Optimization runtime", "Search work"),
    ):
        _distribution(ax, results, lambda r, k=key: r.metadata[k], label, title)
    fig.suptitle("Computing resources | loading and plotting excluded")
    return paths + _save(fig, output_dir, "resources", formats, dpi)


def render_report(experiment_dir: Path) -> Path:
    """Compatibility wrapper; HTML generation lives in :mod:`iga_iba.report`."""
    from .report import render_report as render

    return render(experiment_dir)
