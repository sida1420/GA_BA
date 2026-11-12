import numpy as np
import pytest

from iga_iba import data
from iga_iba.types import Bicluster, ExpressionData


def test_csv_preserves_orientation_and_ids(tmp_path):
    path = tmp_path / "expression.csv"
    path.write_text("gene_id,c1,c2\ng1,1,2\ng2,3,4\n", encoding="utf-8")
    result = data.load_expression(path)
    assert result.gene_ids == ("g1", "g2")
    assert result.condition_ids == ("c1", "c2")
    np.testing.assert_array_equal(result.values, [[1, 2], [3, 4]])


@pytest.mark.parametrize(
    "text",
    [
        "gene_id,c,c\ng1,1,2\ng2,2,3\n",
        "gene_id,c1,c2\ng1,1,2\ng1,2,3\n",
        "gene_id,c1,c2\n,1,2\ng2,2,3\n",
        "gene_id,,c2\ng1,1,2\ng2,2,3\n",
        "gene_id,c1,c2\ng1,no,2\ng2,2,3\n",
        "gene_id,c1,c2\ng1,,2\ng2,2,3\n",
        "gene_id,c1,c2\ng1,NaN,2\ng2,2,3\n",
        "gene_id,c1,c2\ng1,inf,2\ng2,2,3\n",
        "condition,g1,g2\nc1,1,2\nc2,2,3\n",
        "gene_id,c1\ng1,1\ng2,2\n",
        'gene_id,c1,c2\ng1,"1,2\ng2,3,4\n',
    ],
)
def test_csv_rejects_invalid_data(text, tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError):
        data.load_expression(path)


def test_identifier_lengths_are_checked(expression_data):
    bad = ExpressionData(expression_data.values, ("only_one",), expression_data.condition_ids)
    with pytest.raises(ValueError, match="identif"):
        data.validate_expression(bad)


def test_synthetic_reproducible_with_known_membership():
    first, truth = data.make_synthetic(seed=42)
    second, other_truth = data.make_synthetic(seed=42)
    assert first.values.shape == (40, 12)
    assert truth == other_truth == Bicluster(tuple(range(8)), tuple(range(6)))
    np.testing.assert_array_equal(first.values, second.values)
    assert np.corrcoef(first.values[:8, :6])[0, 1] > 0.9
