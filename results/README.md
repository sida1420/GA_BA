# Experiment results

Each run directory contains the effective config, saved matrix and IDs, run manifest, score and history records, and any generated figures. Use a new directory for each run. Rebuild shared figures from saved data with `python -m iga_iba visualize --results OUTPUT`.

| Directory | Contents |
| --- | --- |
| [Five-algorithm comparison](five_algorithm_comparison/report.html) | GA, BA, IGA, IBA, and cooperative IGA–IBA across four matrices and three seeds. [Per-matrix CSV](five_algorithm_comparison/comparison.csv) |
| [cooperative_hybrid/](cooperative_hybrid/) | Development and archived confirmation of cooperative IGA–IBA. |
| [optimizer_simplification/](optimizer_simplification/) | Baseline snapshots, deterministic replays, test logs, and line audit evidence. |
| [optimizer_study/](optimizer_study/) | Earlier variants, holdout comparisons, and ablation runs. |
| [assignment_report/](assignment_report/) | Generated offline assignment report. |

Results are local and ignored by Git. The experiment notes link to the relevant outputs. [Experiment reference](../docs/experiment_reference.md) · [Simplification audit](../docs/optimizer_simplification_progress.md)

Frozen studies match source files by their byte hashes. Use the matching source snapshot to resume those studies or regenerate archived confirmation views. [Simplification source snapshot](optimizer_simplification/final_source_snapshot.zip) · [Confirmation source snapshot](cooperative_hybrid/warmup/confirmation/source_snapshot.zip)
