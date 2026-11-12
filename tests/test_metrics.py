import pytest

from iga_iba import metrics
from iga_iba.types import Bicluster


def test_cell_jaccard_is_cell_based():
    left, right = Bicluster((0, 1), (0, 1)), Bicluster((1, 2), (1, 2))
    assert metrics.cell_jaccard(left, right) == pytest.approx(1 / 7)
    assert metrics.cell_jaccard(left, left) == 1
    assert metrics.cell_jaccard(left, Bicluster((2, 3), (2, 3))) == 0
