import numpy as np
import pytest

from iga_iba import encoding
from iga_iba.types import Bicluster


def test_decode_round_trip_and_cartesian_values():
    mask = np.array([0, 1, 0, 1, 0, 1, 0, 1], dtype=bool)
    bic = encoding.decode(mask, n_genes=4, n_conditions=4)
    assert bic == Bicluster((1, 3), (1, 3))
    np.testing.assert_array_equal(encoding.encode(bic, n_genes=4, n_conditions=4), mask)
    np.testing.assert_array_equal(
        np.arange(16).reshape(4, 4)[np.ix_(bic.rows, bic.columns)], [[5, 7], [13, 15]]
    )


@pytest.mark.parametrize(
    "bic", [Bicluster((4,), (0,)), Bicluster((-1,), (0,)), Bicluster((1, 1), (0,))]
)
def test_encode_rejects_bad_indices(bic):
    with pytest.raises(ValueError):
        encoding.encode(bic, n_genes=4, n_conditions=4)


@pytest.mark.parametrize(
    "mask", [np.zeros(7, dtype=bool), np.zeros((2, 4), dtype=bool), np.zeros(8, dtype=int)]
)
def test_decode_rejects_malformed_masks(mask):
    with pytest.raises(ValueError):
        encoding.decode(mask, n_genes=4, n_conditions=4)


def test_repair_is_deterministic_and_does_not_change_parent():
    parent = np.zeros(8, dtype=bool)
    kwargs = {"n_genes": 4, "n_conditions": 4, "min_rows": 2, "min_columns": 2}
    first = encoding.repair(parent, rng=np.random.default_rng(7), **kwargs)
    second = encoding.repair(parent, rng=np.random.default_rng(7), **kwargs)
    np.testing.assert_array_equal(first, second)
    assert first[:4].sum() == first[4:].sum() == 2
    assert not parent.any()
    third = encoding.repair(first, rng=np.random.default_rng(8), **kwargs)
    np.testing.assert_array_equal(third, first)
    assert not np.shares_memory(third, first)
