# Experiment reference

Run these commands from the repository root. Use a fresh output directory for each run. See the [project README](../README.md) for setup and the [results index](../results/README.md) for saved studies.

## Baseline and standalone runs

| Configuration | Comparison |
| --- | --- |
| `config.toml` | GA on a seeded 40-by-12 synthetic matrix, five seeds, 50 candidates, and limits of 200 generations and 10,000 evaluations per seed. |
| `configs/ga_ba_baseline.toml` | GA versus BA with five seeds per method, 50 candidates, a 500-generation ceiling, and 10,000 evaluations per run. |
| `configs/ga_iga_comparison.toml` | GA versus adaptive IGA with five seeds per method and a 10,000-evaluation cap. |
| `configs/ba_iba_comparison.toml` | BA versus IBA under a common evaluation budget. |

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config config.toml --output results/ga_demo
Start-Process results/ga_demo/report.html

.\.venv\Scripts\python.exe -m iga_iba run --config configs/ga_ba_baseline.toml --output results/ga_ba_demo
Start-Process results/ga_ba_demo/report.html

.\.venv\Scripts\python.exe -m iga_iba run --config configs/ga_iga_comparison.toml --output results/ga_iga_demo
Start-Process results/ga_iga_demo/report.html

.\.venv\Scripts\python.exe -m iga_iba run --config configs/ba_iba_comparison.toml --output results/ba_iba_demo
Start-Process results/ba_iba_demo/report.html
```

Tuned standalone settings and held-out comparisons are recorded in the [IGA tuning results](../results/iga_tuning/tuning_report.md) and [IBA tuning report](../results/iba_tuning/tuning_report.md). The tuned IBA config compares BA and IBA at population 72. The tuning references used population 50.

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/iga_tuned.toml

.\.venv\Scripts\python.exe -m iga_iba run --config configs/iba_tuned.toml --output results/iba_tuned_run
```

Reproduce the original IBA search with `python scripts/tune_iba.py --output results/iba_tuning/study_rerun`.

## Hybrid variants

The cooperative hybrid keeps separate bat and genetic populations. Its default config is `configs/hybrid_cooperative.toml`. The independent confirmation and the effect of disabling exchange are documented with the [cooperative method and results](hybrid_redesign_results.md).

The earlier shared-population hybrid follows Fig. 8 of Wu et al. with Logistic initialization, alternating IBA and IGA, the paper's arctangent inertia, V-shaped transfer, guide-based mutation, inverse-cost roulette, two-point crossover, zero-floor adaptive rates, and swap or insertion mutation. Each evaluated proposal, including duplicates and invalid proposals, spends one evaluation. See [Wu et al.](https://www.nature.com/articles/s41598-025-18326-x), the [implementation ledger](archive/hybrid_implementation_progress.md), and the [fidelity audit](algorithm_fidelity_audit.md).

The `[hybrid]` section controls initialization and can disable either phase or select alternative operators. Both component sections remain required. `max_generations` counts outer cycles. The evaluation ceiling can interrupt either phase. Under `retain_slots`, velocity, loudness, and pulse rate stay with each slot. Under `retain_survivors_reset_new`, survivors keep their state and evaluated children start with fresh state. With zero elites, the latter clears cross-cycle inertia. Both policies preserve the best-evaluated archive. See the [demo report](../results/hybrid_paper_demo/report.html) and [validation tables](../results/hybrid_paper_validation/summary.csv).

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_comparison.toml --output results/hybrid_comparison
Start-Process results/hybrid_comparison/report.html

.\.venv\Scripts\python.exe -m iga_iba run --config configs/iga_wu_ref.toml
.\.venv\Scripts\python.exe -m iga_iba run --config configs/iba_wu_ref.toml
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_wu_ref.toml
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage allocation --output results/optimizer_study/allocation_rerun
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage stagnation --output results/optimizer_study/stagnation_rerun
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage refinement --output results/optimizer_study/refinement_rerun
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage handoff --output results/optimizer_study/handoff_rerun
```

### Earlier study results

| Comparison | Setting and finding |
| --- | --- |
| Allocation | Tested `bat_sweeps_per_iga` of 1, 3, and 7. Set `[iba].inertia_horizon` when testing different allocations with a common denominator. [Plots and tables](../results/optimizer_study/allocation_screen/screen.md) |
| Stagnation | The `stagnation_iba_iga` schedule triggers genetic work when the archive stalls. Saved histories record the triggers and actual work. Add `--report-only --output <study-directory>` to rebuild the comparison. [Saved comparison](../results/optimizer_study/stagnation_screen/screen.md) |
| Genetic refinement | Tested `genetic_parent_policy = "archive_roulette"` and `support_edit_probability = 0.25` under fixed and triggered schedules. Both options belong in `[hybrid]`. [Comparison](../results/optimizer_study/refinement_screen/screen.md) |
| Bat-state handoff | Compared retaining state by slot, resetting evaluated children, and retaining the bat population after IGA. The diagnostic replays the first handoff and subsequent bat sweep. [Comparison](../results/optimizer_study/handoff_screen/screen.md) |
| Parameter selection | Screened 12 candidates, advanced six to 5,000 evaluations, then compared three at 10,000. `--resume` validates completed runs and preserves interrupted directories before retrying. [Selection report](../results/optimizer_study/active_retuning/selection_report.md) |
| Reserved holdout | The selected legacy hybrid failed promotion at 10,000 and 20,000 evaluations. Its primary synthetic mean cost was 3.67% higher than the strongest standalone, and original IBA won both real matrices. [Primary](../results/optimizer_study/final_holdout/primary/report.html) · [Sensitivity](../results/optimizer_study/final_holdout/sensitivity/report.html) · [Study summary](archive/optimizer_final_summary.md) |
| Original IBA parity | An IBA-only hybrid matched standalone IBA in 12 pairs across four matrices. It used population 50, uniform initialization, bounded inertia, and mutation at `1 / (genes + conditions)`. [Plan and verification](archive/original_iba_parity_plan.md) · [Report](../results/optimizer_study/original_iba_parity/report.html) |
| IGA refinement | In the 84-trial refinement study, the hybrid under a common bat clock cost 0.12% more on synthetic matrices and 0.69% more on CDC15 than the IBA-only control. These small development effects establish neither superiority nor equivalence. [Plan](archive/original_iba_refinement_plan.md) · [Report](../results/optimizer_study/original_iba_refinement/report.html) |
| Add/remove mutation | A 25% per-child chance to add or remove one gene or condition produced more novel candidates. Mean cost rose 0.04% on synthetic matrices and 0.29% on CDC15 relative to permutation mutation. [Report](../results/optimizer_study/original_iba_novelty/report.html) |
| Bat mutation scaling | Compared fixed `2/52` with `1 / (genes + conditions)` at the selected settings, alongside original IBA. [Report](../results/optimizer_study/hybrid_mutation_scaling/report.html) |
| Scaled IGA ablation | Compared the scaled hybrid with full-budget and matched-work bat-only runs. Includes the CDC15 seed-29 trajectory. [Report](../results/optimizer_study/scaled_hybrid_ablation/report.html) |
| Fresh validation | Compared the scaled bat-only candidate with original IBA on eight new synthetic matrices and two GEO yeast studies. [Data notes](../data/README.md) · [Protocol](archive/scaled_iba_validation_plan.md) · [Report](../results/optimizer_study/scaled_iba_validation/report.html) |
| KEGG | Tested 416 pathway overlaps across 16 gene sets using the cached yeast annotations, the eligible matrix backgrounds, and global Benjamini–Yekutieli adjustment. [Results](kegg_enrichment_results.md) · [Report](../results/optimizer_study/kegg_validation/report.html) |
| Training-selected hybrid | The earlier tuner screened 162 configurations over 17 numeric settings and chose population 16 and 10,000 evaluations. [Tuning report](../results/hybrid_tuning/tuning_report.md) · [IGA phase ablation](../results/hybrid_iga_ablation/report.html) |

For the benchmark controls and source boundaries, see the [improvement ledger](archive/optimizer_improvement_progress.md). Use the saved dataset fingerprints, configs, and source snapshots when rebuilding study outputs.

```powershell
.\.venv\Scripts\python.exe -m scripts.diagnose_handoff --results results/optimizer_study/handoff_rerun

.\.venv\Scripts\python.exe -m scripts.tune_optimizer_variants --output results/optimizer_study/retuning_rerun

.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_original_iba_parity.toml --output results/original_iba_parity_run

.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --output results/optimizer_study/original_iba_refinement_rerun
.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --report-only --output results/optimizer_study/original_iba_refinement_rerun

.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --comparison support_edit --output results/optimizer_study/original_iba_novelty_rerun
.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --report-only --output results/optimizer_study/original_iba_novelty_rerun

.\.venv\Scripts\python.exe -m scripts.study_hybrid_mutation_scaling --output results/optimizer_study/hybrid_mutation_scaling_rerun
.\.venv\Scripts\python.exe -m scripts.study_hybrid_mutation_scaling --report-only --output results/optimizer_study/hybrid_mutation_scaling_rerun

.\.venv\Scripts\python.exe -m scripts.study_scaled_hybrid_ablation --output results/optimizer_study/scaled_hybrid_ablation_rerun
.\.venv\Scripts\python.exe -m scripts.study_scaled_hybrid_ablation --report-only --output results/optimizer_study/scaled_hybrid_ablation_rerun

.\.venv\Scripts\python.exe -m scripts.validate_scaled_iba --output results/optimizer_study/scaled_iba_validation_rerun
.\.venv\Scripts\python.exe -m scripts.validate_scaled_iba --report-only --output results/optimizer_study/scaled_iba_validation_rerun

.\.venv\Scripts\python.exe -m scripts.analyze_kegg --output results/optimizer_study/kegg_validation

.\.venv\Scripts\python.exe -m scripts.final_optimizer_benchmark --output results/optimizer_study/final_rerun
.\.venv\Scripts\python.exe -m scripts.final_optimizer_benchmark --report-only --output results/optimizer_study/final_rerun

.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_tuned.toml

.\.venv\Scripts\python.exe -m scripts.tune_hybrid --workers 6 --output results/hybrid_tuning_rerun

.\.venv\Scripts\python.exe -m scripts.hybrid_ablation --output results/ablation_rerun
```

## Saved figures and reports

```powershell
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/ga_ba_demo
```

The offline `report.html` embeds images and lists selected gene and condition IDs. It also records failed runs. The `figures/` directory contains PNG and SVG heatmaps, convergence plots, and quality and resource comparisons. Comparisons require common data and objective settings. The CLI returns 0 if runs succeeded, 1 if every run failed, and 2 for invalid configuration or artifacts.

## Real expression data

Copy `config.toml`, set `[data] source = "csv"`, and provide `path`. Config paths resolve relative to the TOML file. CLI `--output` resolves relative to the working directory.

```csv
gene_id,condition_1,condition_2,condition_3
gene_a,1.0,2.0,3.0
gene_b,2.0,4.0,6.0
```

Genes are rows and conditions are columns. Gene IDs and condition names must each be unique and nonempty. Cells must be finite numeric values. The baseline loads values as given. Dataset preparation and download steps are recorded in the [data notes](../data/README.md).

## Method and interpretation

| Method | Settings and rules |
| --- | --- |
| GA | Gene bits followed by condition bits, uniform initialization, size-3 tournament, one-point crossover at 0.8, independent bit flips at `1 / mask_length`, and one elite. Repair adds selections to meet two genes and two conditions. Constant selected profiles are invalid. [GA plan](archive/ga_implementation_plan.md) |
| IGA | `adaptive_ga_v1` sets crossover from the stronger parent's fitness and bit flips from each parent's fitness. Tied or invalid fitness uses the base rate. Use `adaptive_crossover` and `adaptive_mutation` to isolate the adaptive rules, or choose roulette and two-point crossover with `selection` and `crossover`. The optional `crossover_floor_ratio`, `crossover_at_mean_ratio`, `mutation_floor_ratio`, and `mutation_at_mean_ratio` scale the base probabilities. Each ratio is in [0, 1], with floor at or below at-mean. `elite_count` ranges from zero to population size minus one. [IGA plan and worked example](archive/iga_implementation_plan.md) |
| BA | `binary_v_atan_v1` draws frequency in [0, 2), updates `v += (mask - best) * frequency`, clips to [−6, 6], and flips bits with probability `abs(2/pi * atan(pi*v/2))`. If a draw exceeds the pulse rate, it proposes sparse flips around the guide with probability `mean_loudness / mask_length`. Each repaired proposal can improve the archive. A proposal replaces its current bat only on strict improvement plus a draw below loudness. Initial loudness is 0.9 and pulse starts at 0. On acceptance, loudness is multiplied by 0.9 and pulse becomes `0.5 * (1 - exp(-0.9 * generation))`. Rejected proposals retain the updated velocity. Bat 0 guides until a valid archive exists. [BA rules and equations](archive/ba_implementation_plan.md#1-baseline-definition-and-source-boundaries) |
| IBA | `binary_v_atan_iba_v1` adds bounded inertia and pre-repair mutation to the shared bat sweep. `arctan_decay` moves from 0.9 to 0.4 over reachable sweeps, including a partial final sweep. With `mutation_probability = "auto"`, each proposed bit flips independently with probability `1 / mask_length`. The same seed reproduces BA with `inertia_schedule = "fixed"` and `mutation_probability = 0.0`. [IBA plan](archive/iba_implementation_plan.md) · [Execution ledger](archive/iba_implementation_progress.md) |

The shared minimizing objective is `1 − mean_pairwise_Pearson + std_pairwise_Pearson + M1/genes + M2/conditions`. Defaults are `M1 = 1`, `M2 = 10`, and population standard deviation (`ddof = 0`). These choices are recorded as `pearson_size_v1`. See the [source interpretation](archive/implementation_overview.md).

Planted membership is evaluated with cell-Jaccard. Cost measures within-block coherence and size, while cell-Jaccard measures agreement with the planted cells. FMI and ARI need a reference partition, and SC and DBI need a partition evaluation. Saved single-bicluster results record those four metrics as unavailable.
