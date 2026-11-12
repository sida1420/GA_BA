"""Shared expression data, bicluster, objective score, and optimization result types."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray


@dataclass(frozen=True)
class Bicluster:
    """Selected zero-based row and column indices in a gene-expression matrix.

    Encoding validates index bounds and uniqueness; optimizers enforce minimum sizes.
    """

    rows: tuple[int, ...]
    columns: tuple[int, ...]


@dataclass(frozen=True)
class ExpressionData:
    """Expression matrix with genes in rows and experimental conditions in columns."""

    values: NDArray[np.float64]
    gene_ids: tuple[str, ...]
    condition_ids: tuple[str, ...]


@dataclass(frozen=True)
class ProgressRecord:
    """Snapshot under a shared evaluation budget; score names must be documented."""

    evaluations: int
    elapsed_seconds: float
    scores: dict[str, float]


@dataclass
class OptimizationResult:
    """Output container for one optimizer run, supporting multiple biclusters."""

    biclusters: list[Bicluster]
    history: list[ProgressRecord] = field(default_factory=list)
    metadata: dict[str, object] = field(default_factory=dict)


@dataclass(frozen=True)
class ObjectiveScore:
    """Components of pearson_size_v1; undefined values are explicit nulls."""

    cost: float | None
    mean_correlation: float | None
    correlation_std: float | None
    gene_penalty: float | None
    condition_penalty: float | None
    gene_count: int
    condition_count: int
    valid: bool
    reason: str | None
