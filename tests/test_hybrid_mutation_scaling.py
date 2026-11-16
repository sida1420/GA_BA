from copy import deepcopy

import numpy as np
import pytest


def test_mutation_observer_reuses_rng_and_distinguishes_gate_from_bit_changes():
    from iga_iba.algorithms.iba import best_guided_mutation
    from scripts.study_hybrid_mutation_scaling import GuidedMutationCounts

    proposal = np.array([True, True, False, False, True, False])
    guide = np.array([True, False, True, True, False, False])
    rng = np.random.default_rng(11)
    reference_rng = np.random.default_rng(11)
    observer = GuidedMutationCounts()
    actual = observer.mutate(proposal, guide, rng, probability=0.5)
    expected = best_guided_mutation(proposal, guide, reference_rng, probability=0.5)

    np.testing.assert_array_equal(actual, expected)
    assert rng.bit_generator.state == reference_rng.bit_generator.state
    assert observer.totals == {
        "proposals": 1,
        "gated_bits": 4,
        "changed_from_proposal": 5,
        "changed_from_guide": 1,
    }


def test_automatic_hybrid_rate_is_the_only_search_setting_change():
    from iga_iba.config import resolved_settings
    from scripts.study_hybrid_mutation_scaling import configurations

    configs = configurations()
    fixed = configs["fixed_hybrid"]
    scaled = deepcopy(configs["scaled_hybrid"])
    assert scaled["iba"]["mutation_probability"] == "auto"
    scaled["iba"]["mutation_probability"] = 2 / 52
    assert scaled == fixed
    for shape in ((40, 12), (256, 23)):
        effective = resolved_settings(configs["scaled_hybrid"], shape, algorithm="hybrid")
        assert effective["iba"]["mutation_probability"] * sum(shape) == pytest.approx(1)
        assert effective["iba"]["inertia_horizon"] == 624
        assert effective["max_evaluations"] == 10000
