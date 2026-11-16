from iga_iba.config import resolved_settings
from scripts import final_optimizer_benchmark as final


def test_final_grid_uses_only_reserved_cases_and_frozen_candidate():
    protocol, configs, datasets = final.frozen_inputs()
    assert len(configs) == 12
    assert len(datasets) == 8
    assert len([row for row in datasets if row["domain"] == "synthetic"]) == 6
    assert {row["shape"][1] for row in datasets if row["domain"] == "real"} == {6, 25}
    assert set(protocol["holdout"]["optimizer_seeds"]) == {7, 17, 37, 47}
    for dataset in datasets:
        assert dataset["matrix_seed"] not in protocol["development"]["matrix_seeds"]
    primary = final.at_budget(configs["selected_hybrid"], 10000)
    assert primary["search"]["population_size"] == 32
    assert primary["iba"]["inertia_horizon"] == 624
    secondary = final.at_budget(configs["wu_iba"], 20000)
    assert secondary["iba"]["inertia_horizon"] == 1249
    assert resolved_settings(secondary, (256, 6), algorithm="iba")["max_evaluations"] == 20000


def test_promotion_requires_cost_recovery_and_other_domain_margins():
    criteria = {
        "minimum_relative_cost_gain": 0.01,
        "maximum_other_domain_regression": 0.02,
        "maximum_per_real_matrix_regression": 0.05,
        "maximum_synthetic_jaccard_loss": 0.02,
    }
    decision = final.promotion_decision(
        synthetic_gain=0.02,
        synthetic_lower=0.01,
        synthetic_current_gain=0.02,
        real_gains=[0.02, 0.03],
        real_current_gains=[0.03, 0.04],
        recovery_difference=-0.01,
        criteria=criteria,
    )
    assert decision["synthetic_domain"] and decision["real_domain"]
    failed = final.promotion_decision(
        synthetic_gain=0.02,
        synthetic_lower=0.01,
        synthetic_current_gain=0.02,
        real_gains=[0.02, 0.03],
        real_current_gains=[0.03, 0.04],
        recovery_difference=-0.03,
        criteria=criteria,
    )
    assert not failed["synthetic_domain"] and not failed["real_domain"]


def test_final_reports_can_use_the_reserved_representative_seed(tmp_path):
    from scripts.benchmark_optimizer_variants import load_paired_results
    from scripts.hybrid_ablation import ablation_configs, run_arm

    config, _ = ablation_configs(64)
    config["experiment"]["seeds"] = [7]
    path = run_arm((tmp_path, "candidate", config))
    groups = load_paired_results(tmp_path, [path], representative_seed=7)
    assert len(next(iter(groups.values()))["candidate"]) == 1
    assert list((path / "figures").glob("*seed_7_heatmap.png"))


def test_final_statistics_are_identical_after_directory_order_changes():
    from types import SimpleNamespace

    from iga_iba.types import Bicluster

    protocol, _, datasets = final.frozen_inputs()

    def run(algorithm, cost, seed):
        return SimpleNamespace(
            biclusters=[Bicluster((0, 1), (0, 1))],
            metadata={
                "algorithm": algorithm,
                "seed": seed,
                "dataset_shape": [4, 4],
                "best_score": {
                    "cost": cost,
                    "gene_count": 2,
                    "condition_count": 2,
                    "mean_correlation": 0.8,
                    "correlation_std": 0.1,
                    "gene_penalty": 0.5,
                    "condition_penalty": 5.0,
                },
                "metrics": {"cell_jaccard": {"value": 0.4}},
                "elapsed_seconds": 1.0,
            },
        )

    groups = {}
    for index, dataset in enumerate(datasets):
        name = (
            f"synthetic_40x12_seed_{dataset['matrix_seed']}"
            if dataset["domain"] == "synthetic"
            else dataset["name"]
        )
        groups[name] = {
            label: [run(algorithm, cost, seed) for seed in (7, 17)]
            for label, algorithm, cost in (
                ("ga", "ga", 1.0),
                ("current_hybrid", "hybrid", 1.3),
                ("selected_hybrid", "hybrid", 0.9 + 0.03 * index),
                ("selected_hybrid_matched_iba", "hybrid", 1.4),
                ("selected_hybrid_matched_iga", "hybrid", 1.2),
            )
        }
    forward = final.primary_statistics(groups, protocol)[1]
    reverse = final.primary_statistics(dict(reversed(list(groups.items()))), protocol)[1]
    assert forward == reverse
