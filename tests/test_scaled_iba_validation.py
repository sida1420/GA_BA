import pytest


def test_probe_join_keeps_only_finite_nonconstant_unambiguous_orfs():
    from scripts.prepare_geo_validation import eligible_rows

    rows = [
        ["one", "1", "2", "3"],
        ["two", "3", "1", "2"],
        ["duplicate_a", "1", "3", "2"],
        ["duplicate_b", "2", "3", "4"],
        ["missing", "NaN", "1", "2"],
        ["constant", "2", "2", "2"],
        ["not_annotated", "1", "2", "3"],
        ["non_orf", "1", "2", "3"],
    ]
    probes = dict(
        zip(
            ("one", "two", "duplicate_a", "duplicate_b", "missing", "constant", "non_orf"),
            ("YAL001C", "YBR002W", "YDL003C", "YDL003C", "YER001W", "YFL002C", "25S rRNA"),
            strict=True,
        )
    )
    assert eligible_rows(rows, probes, [2, 0, 1]) == [
        ("YAL001C", "one", [3.0, 1.0, 2.0]),
        ("YBR002W", "two", [2.0, 3.0, 1.0]),
    ]


@pytest.mark.parametrize(
    "gain,lower,recovery,real,expected",
    [
        (0.02, 0.004, -0.02, [-0.04, 0.01], True),
        (0.009, 0.004, 0.0, [0.0, 0.0], False),
        (0.02, 0.0, 0.0, [0.0, 0.0], False),
        (0.02, 0.004, -0.021, [0.0, 0.0], False),
        (0.02, 0.004, 0.0, [-0.06, 0.03], False),
        (0.02, 0.004, 0.0, [-0.03, -0.02], False),
    ],
)
def test_recommendation_requires_every_frozen_gate(gain, lower, recovery, real, expected):
    from scripts.validate_scaled_iba import CRITERIA, recommendation_checks

    assert all(recommendation_checks(gain, lower, recovery, real, CRITERIA).values()) is expected
