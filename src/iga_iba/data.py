"""Validated gene-by-condition input and a seeded demonstration dataset."""

import csv
from pathlib import Path

import numpy as np

from .types import Bicluster, ExpressionData


def validate_expression(data: ExpressionData) -> None:
    values = data.values
    if not isinstance(values, np.ndarray) or values.ndim != 2 or min(values.shape) < 2:
        raise ValueError("Expression data must have at least two genes and conditions")
    if values.dtype.kind not in "fiu" or not np.isfinite(values).all():
        raise ValueError(
            "Expression values must be finite real numbers; missing values are rejected"
        )
    for ids, count in ((data.gene_ids, values.shape[0]), (data.condition_ids, values.shape[1])):
        if len(ids) != count or any(not isinstance(x, str) or not x.strip() for x in ids):
            raise ValueError(
                "Expression identifier lengths and nonempty identifiers must match data"
            )
        if len(set(ids)) != count:
            raise ValueError("Expression identifiers must be unique")


def load_expression(path: Path) -> ExpressionData:
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        try:
            rows = list(csv.reader(stream, strict=True))
        except csv.Error as error:
            raise ValueError(f"Malformed expression CSV: {error}") from error
    if not rows or rows[0][0:1] != ["gene_id"]:
        raise ValueError("CSV must start with gene_id followed by condition headers")
    header, *records = rows
    if any(len(row) != len(header) for row in records):
        raise ValueError("Each CSV row must have the same number of fields as its header")
    try:
        values = np.array([row[1:] for row in records], dtype=np.float64)
    except (ValueError, TypeError) as error:
        raise ValueError("CSV expression cells must contain finite numbers") from error
    result = ExpressionData(values, tuple(row[0] for row in records), tuple(header[1:]))
    validate_expression(result)
    return result


def make_synthetic(*, seed: int = 42) -> tuple[ExpressionData, Bicluster]:
    rng = np.random.default_rng(seed)
    values = rng.normal(size=(40, 12))
    scales = rng.uniform(0.5, 2.0, size=(8, 1))
    offsets = rng.normal(size=(8, 1))
    noise = rng.normal(scale=0.05, size=(8, 6))
    values[:8, :6] = scales * np.linspace(-1, 1, 6) + offsets + noise
    return (
        ExpressionData(
            values, tuple(f"g{i}" for i in range(40)), tuple(f"c{i}" for i in range(12))
        ),
        Bicluster(tuple(range(8)), tuple(range(6))),
    )
