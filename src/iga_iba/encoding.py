"""Binary row/column masks and seeded minimum-cardinality repair."""

import numpy as np
from numpy.typing import NDArray

from .types import Bicluster


def _validate_dimensions(n_genes: int, n_conditions: int) -> None:
    if any(
        isinstance(x, bool) or not isinstance(x, (int, np.integer)) or x < 1
        for x in (n_genes, n_conditions)
    ):
        raise ValueError("Matrix dimensions must be positive integers")


def validate_bicluster_indices(bicluster: Bicluster, *, n_genes: int, n_conditions: int) -> None:
    """Check that every row and column index is a unique integer in bounds."""
    _validate_dimensions(n_genes, n_conditions)
    for indices, size in ((bicluster.rows, n_genes), (bicluster.columns, n_conditions)):
        if any(
            isinstance(i, (bool, np.bool_))
            or not isinstance(i, (int, np.integer))
            or i < 0
            or i >= size
            for i in indices
        ) or len(set(indices)) != len(indices):
            raise ValueError("Bicluster indices must be unique integers within matrix bounds")


def encode(bicluster: Bicluster, *, n_genes: int, n_conditions: int) -> NDArray[np.bool_]:
    """Create a Boolean vector with gene bits first and condition bits second.

    A true bit includes that row or column in the selected submatrix.
    """
    validate_bicluster_indices(bicluster, n_genes=n_genes, n_conditions=n_conditions)
    mask = np.zeros(n_genes + n_conditions, dtype=bool)
    for index in bicluster.rows:
        mask[index] = True
    for index in bicluster.columns:
        mask[n_genes + index] = True
    return mask


def _validate_mask(mask: NDArray[np.bool_], *, n_genes: int, n_conditions: int) -> None:
    _validate_dimensions(n_genes, n_conditions)
    if (
        not isinstance(mask, np.ndarray)
        or mask.dtype != np.bool_
        or mask.ndim != 1
        or len(mask) != n_genes + n_conditions
    ):
        raise ValueError("Mask must be a one-dimensional Boolean gene/condition vector")


def decode(mask: NDArray[np.bool_], *, n_genes: int, n_conditions: int) -> Bicluster:
    """Split the mask at ``n_genes`` and return the selected row and column indices."""
    _validate_mask(mask, n_genes=n_genes, n_conditions=n_conditions)
    return Bicluster(
        tuple(int(i) for i in np.flatnonzero(mask[:n_genes])),
        tuple(int(i) for i in np.flatnonzero(mask[n_genes:])),
    )


def repair(
    mask: NDArray[np.bool_],
    *,
    n_genes: int,
    n_conditions: int,
    min_rows: int,
    min_columns: int,
    rng: np.random.Generator,
) -> NDArray[np.bool_]:
    """Copy the mask and fill any shortfall in its selected genes or conditions.

    Repair each segment independently. Sample only unselected positions
    and add exactly enough bits to meet the minimum. Keep existing selections.
    """
    _validate_mask(mask, n_genes=n_genes, n_conditions=n_conditions)
    result = mask.copy()
    for segment, minimum in ((result[:n_genes], min_rows), (result[n_genes:], min_columns)):
        if (
            isinstance(minimum, bool)
            or not isinstance(minimum, int)
            or not 2 <= minimum <= len(segment)
        ):
            raise ValueError("Minimum bicluster dimensions must be integers within matrix size")
        deficit = minimum - int(segment.sum())
        if deficit > 0:
            segment[rng.choice(np.flatnonzero(~segment), size=deficit, replace=False)] = True
    return result
