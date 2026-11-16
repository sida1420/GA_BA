# GA, BA, IGA, IBA, and hybrid biclustering

Simple GA, binary Bat Algorithm (BA), Improved Genetic Algorithm (IGA), and
Improved Bat Algorithm (IBA) search for one coherent gene/condition submatrix.
They share encoding, fitness, saved results, plots, and an offline report.
The hybrid alternates IBA and IGA on one population under one evaluation budget.

The [final assignment report](results/assignment_report/final_assignment_report.html)
includes the algorithm, benchmark, KEGG findings, and reproducibility appendix.
The [editable report source](docs/final_assignment_report.md) is available in Markdown.

## Structure

```text
GA_BA/
├── src/iga_iba/
│   ├── __main__.py      # python -m iga_iba entry point
│   ├── cli.py           # Run/visualize commands and exit codes
│   ├── config.py        # TOML loading and parameter validation
│   ├── algorithms/      # GA, binary BA, IGA, IBA, and hybrid phases
│   ├── data.py          # CSV validation and seeded synthetic example
│   ├── encoding.py      # Gene/condition masks and minimum-size repair
│   ├── objectives.py    # Pearson coherence, dispersion, size penalties
│   ├── experiments.py   # Execute runs across seeds and collect summaries
│   ├── results.py       # Save/load artifacts, schema validation, fingerprints
│   ├── metrics.py       # Known-membership matching and metric eligibility
│   ├── plots.py         # Algorithm-independent Matplotlib figures
│   ├── report.py        # Offline HTML report using saved results and figures
│   ├── kegg.py          # Reserved pathway-analysis module (not implemented)
│   └── types.py         # Common inputs, scores, history, results
├── tests/               # Tests named for the modules/workflows they exercise
├── docs/                # Report outline, literature, implementation plan
├── configs/             # Matched algorithm comparison configurations
├── scripts/             # IGA diagnosis and shared IGA, IBA, and hybrid tuning
├── data/                # Local input datasets
├── results/             # Generated artifacts (ignored by Git)
├── config.toml          # Runnable five-seed synthetic baseline
└── pyproject.toml
```

Start in `cli.py` to follow a command, `algorithms/ga.py` to study the genetic search,
`algorithms/iga.py` for adaptive operators, `algorithms/ba.py` for binary BA, or
`report.py` to change the shared report.
Module responsibilities and dependency direction are documented in
[architecture](docs/architecture.md).

For scripts and notebooks, use the focused modules directly:

```python
from pathlib import Path

from iga_iba.config import load_config
from iga_iba.experiments import run_experiment
from iga_iba.results import load_experiment
from iga_iba.report import render_report

data, runs, manifest = load_experiment(Path("results/ga_baseline"))
```

Earlier imports through `iga_iba.experiments` for configuration/result helpers,
`iga_iba.experiments.main`, and `iga_iba.plots.render_report` remain supported.

## Setup

Requires Python 3.11 or later. In a fresh checkout:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e ".[dev]"
```

The current workspace already has a project environment at `.venv`.

## Run and view results

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config config.toml --output results/ga_demo
Start-Process results/ga_demo/report.html
```

Use a new output directory for each experiment; existing directories are not overwritten.
The default config runs five seeds on the same 40-by-12 synthetic dataset, using
50 candidates, at most 200 generations, and at most 10,000 objective evaluations per seed.
This example is for implementation validation, not a biological benchmark.

Compare both algorithms on the same dataset and seeds:

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/ga_ba_baseline.toml --output results/ga_ba_demo
Start-Process results/ga_ba_demo/report.html
```

The comparison uses five seeds per algorithm, 50 candidates, a 500-generation ceiling,
and 10,000 evaluations per run, including initialization and invalid/duplicate proposals.
The higher generation ceiling allows both methods to reach the same evaluation cap.
`config.toml` remains the GA-only default. The comparison config's default output
`../results/ga_ba_baseline` resolves relative to `configs/`; CLI `--output` resolves
relative to your current directory.

Compare GA and adaptive IGA on the same five seeds and 10,000-evaluation cap:

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/ga_iga_comparison.toml --output results/ga_iga_demo
Start-Process results/ga_iga_demo/report.html
```

Compare BA and IBA with the same evaluation budget:

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/ba_iba_comparison.toml --output results/ba_iba_demo
Start-Process results/ba_iba_demo/report.html
```

Compare standalone IGA, standalone IBA, and the paper-guided hybrid:

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_comparison.toml --output results/hybrid_comparison
Start-Process results/hybrid_comparison/report.html
```

The hybrid follows [Wu et al. (2025), Fig. 8](https://www.nature.com/articles/s41598-025-18326-x):
Logistic initialization → IBA → IGA, repeatedly on the same population. Its defaults
use the printed arctangent inertia equation, V-shaped transfer, best-guided flip
mutation, inverse-cost roulette fitness, two-point crossover, zero-floor adaptive
rates, and swap/insertion mutation. All evaluated proposals, including duplicates,
spend the shared budget. History records each phase and its cumulative evaluations.

`[hybrid]` can select uniform initialization, disable either phase, choose ordinary
bit flips for controlled comparisons, or use the standalone linear fitness mapping.
Both `[iga]` and `[iba]` remain required and validated. `max_generations` limits outer
cycles; the shared evaluation cap stops immediately during either phase.

The paper leaves coefficients, mutation scheduling, and bat-state handoff incomplete.
The [implementation record](docs/hybrid_implementation_progress.md) maps the code to
its equations and lists every project choice. The paper configuration retains
velocity, loudness, and pulse rate by bat index across genetic replacement
(`state_policy = "retain_slots"`). Scores always come from the new chromosome.
The alternative `retain_survivors_reset_new` copies survivor state by provenance and
resets each evaluated child. With zero elites, that alternative erases cross-cycle
inertia. Both policies retain an independent best-evaluated archive.

The baseline standalone configs use their original fitness and mutation rules.
The uniform/Logistic hybrid ablation holds operators fixed to measure
initialization separately. The generated [demo report](results/hybrid_paper_demo/report.html)
and [validation tables](results/hybrid_paper_validation/summary.csv) use synthetic data.

The [optimizer improvement study](docs/optimizer_improvement_progress.md) adds
standalone and hybrid Wu-oriented reference configs and a paired benchmark.
Hybrid operator settings inherit optional standalone settings unless overridden in
`[hybrid]`. The shared initialization comes from `[hybrid]`.

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/iga_wu_ref.toml
.\.venv\Scripts\python.exe -m iga_iba run --config configs/iba_wu_ref.toml
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_wu_ref.toml
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage allocation --output results/optimizer_study/allocation_rerun
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage stagnation --output results/optimizer_study/stagnation_rerun
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage refinement --output results/optimizer_study/refinement_rerun
.\.venv\Scripts\python.exe -m scripts.benchmark_optimizer_variants --stage handoff --output results/optimizer_study/handoff_rerun
```

The allocation benchmark sets `bat_sweeps_per_iga` to 1, 3, or 7 and records
the evaluations actually charged to each phase, including partial phases. Set
`[iba].inertia_horizon` explicitly when comparing different allocations with
paper or bounded arctangent inertia so the formula uses the same denominator.
Without this optional value, existing configurations keep their original
denominator policy. Compare the [shared
convergence plots and per-dataset tables](results/optimizer_study/allocation_screen/screen.md).

The `stagnation_iba_iga` schedule triggers genetic work when the archive stalls.
Its benchmark records each trigger and matches the standalone phase controls
to the work actually performed. Use `--report-only --output <study-directory>`
to rebuild the [comparison and plots](results/optimizer_study/stagnation_screen/screen.md)
from saved trials.

The [genetic refinement comparison](results/optimizer_study/refinement_screen/screen.md)
tests `genetic_parent_policy = "archive_roulette"` and
`support_edit_probability = 0.25` independently under fixed and triggered
scheduling. Both options belong in `[hybrid]`.

The [handoff comparison](results/optimizer_study/handoff_screen/screen.md)
tests state retained by slot, state reset for evaluated children, and the
previous bat population retained after IGA. Replay the first transfer and next
bat sweep with the original cap and inertia horizon to check their inputs and
acceptance decisions.

```powershell
.\.venv\Scripts\python.exe -m scripts.diagnose_handoff --results results/optimizer_study/handoff_rerun
```

The [active parameter selection](results/optimizer_study/active_retuning/selection_report.md)
screens 12 hybrids, advances six to 5,000 evaluations, and selects among three
finalists at 10,000. It uses the wider development matrices, equal weight per
matrix, and the strongest screened standalone means. The selected TOML is
an experimental development configuration.

```powershell
.\.venv\Scripts\python.exe -m scripts.tune_optimizer_variants --output results/optimizer_study/retuning_rerun
```

Add `--resume` to continue the same study. Completed runs are checked against
the requested algorithm, settings, seeds, and input fingerprint. Incomplete
jobs are preserved in sibling directories before retrying.

The [final holdout report](results/optimizer_study/final_holdout/primary/report.html)
compares the frozen hybrid with the original, tuned and Wu-oriented controls.
It embeds shared plots and biological heatmaps for offline viewing. The
[20,000-evaluation sensitivity](results/optimizer_study/final_holdout/sensitivity/report.html)
uses two paired seeds and a declared larger inertia horizon.

The candidate fails promotion at both budgets. At 10,000 evaluations its
synthetic mean cost is 3.67% higher than the strongest standalone benchmark;
original IBA wins both biological matrices. Original IBA was missing from
the standalone control set used during development tuning. The final study
includes it and keeps the selected hybrid experimental.

The original-IBA parity configuration runs standalone IBA and an IBA-only
hybrid together, using the original population of 50, uniform initialization,
bounded inertia and ordinary mutation with probability 1/(genes + conditions):

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_original_iba_parity.toml --output results/original_iba_parity_run
```

In this configuration the report's HYBRID label means IBA-only: IGA is
disabled. The [parity plan and verification](docs/original_iba_parity_plan.md)
records the regression coverage and development proof. This is the control
for a subsequent genetic-refinement experiment.
The [shared parity report](results/optimizer_study/original_iba_parity/report.html)
shows twelve identical method pairs on four development matrices at 10,000
evaluations and adds 46 parity regression cases.

The original-IBA genetic-refinement study compares IGA disabled against the
same bat settings with IGA enabled, using a common bounded inertia horizon.
A third arm measures the effect of using the enabled hybrid's reachable
horizon. Independent phase controls match both actual work and the full
run's bat clock. The study uses development cases and does not tune parameters:

```powershell
.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --output results/optimizer_study/original_iba_refinement_rerun
.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --report-only --output results/optimizer_study/original_iba_refinement_rerun
```

[Shared refinement report](results/optimizer_study/original_iba_refinement/report.html)
and [implementation plan](docs/original_iba_refinement_plan.md).
The 84-trial study finds no advantage from this IGA bundle: common-clock
mean cost is 0.12% higher on synthetic cases and 0.69% higher on CDC15.
The small development effects establish neither superiority nor equivalence.
The study includes regression tests for frozen-report validation.

The add/remove mutation study compares the same hybrid with a 25% per-child
chance of adding or dropping one gene or condition. It uses the same four
development matrices and 10,000-evaluation budget. The edit produced more
novel candidates, while mean cost rose 0.04% on the synthetic matrices and
0.29% on CDC15 relative to permutation mutation.

```powershell
.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --comparison support_edit --output results/optimizer_study/original_iba_novelty_rerun
.\.venv\Scripts\python.exe -m scripts.study_original_iba_refinement --report-only --output results/optimizer_study/original_iba_novelty_rerun
```

[Add/remove mutation results and shared plots](results/optimizer_study/original_iba_novelty/report.html)

The bat mutation scaling study compares the selected hybrid at fixed `2/52`
and `1/(genes + conditions)`, with original IBA as an equal-budget reference.
It uses the saved development-selected configuration and records actual
mutation gates and bit changes before repair.

```powershell
.\.venv\Scripts\python.exe -m scripts.study_hybrid_mutation_scaling --output results/optimizer_study/hybrid_mutation_scaling_rerun
.\.venv\Scripts\python.exe -m scripts.study_hybrid_mutation_scaling --report-only --output results/optimizer_study/hybrid_mutation_scaling_rerun
```

[Bat mutation scaling results and shared plots](results/optimizer_study/hybrid_mutation_scaling/report.html)

The scaled hybrid IGA ablation uses those saved hybrid and original IBA
runs. It adds a full-budget bat-only run and an exact matched-work bat-only
run for each case. The report includes a separate CDC15 seed-29 trajectory.

```powershell
.\.venv\Scripts\python.exe -m scripts.study_scaled_hybrid_ablation --output results/optimizer_study/scaled_hybrid_ablation_rerun
.\.venv\Scripts\python.exe -m scripts.study_scaled_hybrid_ablation --report-only --output results/optimizer_study/scaled_hybrid_ablation_rerun
```

[Scaled hybrid IGA ablation](results/optimizer_study/scaled_hybrid_ablation/report.html)

Fresh validation compares the scaled bat-only candidate with original IBA
on eight new synthetic matrices and two GEO yeast studies. Prepare the
public data first using the commands in the dataset notes.
[Dataset notes](data/README.md) · [Frozen validation protocol](docs/scaled_iba_validation_plan.md)

```powershell
.\.venv\Scripts\python.exe -m scripts.validate_scaled_iba --output results/optimizer_study/scaled_iba_validation_rerun
.\.venv\Scripts\python.exe -m scripts.validate_scaled_iba --report-only --output results/optimizer_study/scaled_iba_validation_rerun
```

[Fresh validation results, convergence and heatmaps](results/optimizer_study/scaled_iba_validation/report.html)

The KEGG step uses the saved biological biclusters and a cached KEGG `sce`
snapshot. It tests 416 pathway overlaps across 16 gene sets using the
eligible matrix backgrounds and global Benjamini–Yekutieli adjustment.
The data notes document the four source responses and their acquisition.

```powershell
.\.venv\Scripts\python.exe -m scripts.analyze_kegg --output results/optimizer_study/kegg_validation
```

[KEGG results and shared plots](results/optimizer_study/kegg_validation/report.html) · [Chapter 4.5 draft](docs/kegg_enrichment_results.md)

```powershell
.\.venv\Scripts\python.exe -m scripts.final_optimizer_benchmark --output results/optimizer_study/final_rerun
.\.venv\Scripts\python.exe -m scripts.final_optimizer_benchmark --report-only --output results/optimizer_study/final_rerun
```

The [Chapter 3/4 summary](docs/optimizer_final_summary.md) maps paper mechanisms
to the executed variants and lists the numerical tables, identifiers and
timing artifacts.

Run the training-selected hybrid with 16 candidates and 10,000 evaluations per seed.

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_tuned.toml
```

The search varied 17 numeric parameters across 162 configurations and selected
population size 16 on training cost. The full-budget comparison on four held-out
synthetic matrices is in the [tuning report](results/hybrid_tuning/tuning_report.md).
To reproduce the search, run the tuner into a fresh directory.

```powershell
.\.venv\Scripts\python.exe -m scripts.tune_hybrid --workers 6 --output results/hybrid_tuning_rerun
```

The [IGA phase ablation](results/hybrid_iga_ablation/report.html) compares the
tuned hybrid with its IGA phase disabled. It includes matched synthetic runs,
phase-level duplicate counts, and a Spellman CDC15 yeast pilot. The source and
sampling recipe are in [the dataset notes](data/README.md).

```powershell
.\.venv\Scripts\python.exe -m scripts.hybrid_ablation --output results/ablation_rerun
```

Regenerate figures and the report from saved data without running an optimizer:

```powershell
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/ga_ba_demo
```

`report.html` embeds its images and opens offline as a single shareable file. It
also includes complete selected gene/condition IDs for each run. The `figures/`
directory contains PNG and SVG heatmaps, convergence curves, quality
comparisons, and runtime/evaluation comparisons. All plots consume the common result
contract rather than GA internals; comparison inputs must share data and objective settings.

## Real expression data

Copy `config.toml`; set `[data] source = "csv"` and `path` to the dataset file.
Paths in the config resolve relative to the config file. CLI `--output` resolves
relative to the current directory.

```csv
gene_id,condition_1,condition_2,condition_3
gene_a,1.0,2.0,3.0
gene_b,2.0,4.0,6.0
```

Genes are rows and conditions are columns. IDs must be nonempty and unique; cells
must be numeric and finite. Missing values are rejected. The baseline does not silently
normalize, impute, or filter the input. Preserve the raw dataset and document any
preprocessing before using the CSV loader.

## Method and interpretation

A chromosome concatenates gene-selection and condition-selection bits. The GA uses
uniform initialization, size-3 tournament selection, one-point crossover (probability
0.8), independent bit-flip mutation (probability `1 / chromosome_length`), and one elite.
Repair only adds selections to meet the minimum of two genes and two conditions.
Constant selected gene profiles are invalid candidates.

IGA (`adaptive_ga_v1`) keeps GA's mask, initialization, fitness, and elite.
It derives crossover rates from the stronger parent's fitness and bit-flip rates
from each corresponding parent's fitness. Strong parents get lower rates; tied
or invalid fitness falls back to the configured base rate. Parent scores are
already available, so rate calculation does not spend an extra evaluation.
The comparison config keeps tournament selection and one-point crossover.
In `[iga]`, set `adaptive_crossover` or `adaptive_mutation` to `false` to isolate
the other rate. Set `selection = "roulette"` or `crossover = "two_point"` to test
one operator at a time in a fresh output directory. See the
[IGA plan](docs/iga_implementation_plan.md) for the formula and a worked example.

Run the [tuned IGA comparison](configs/iga_tuned.toml) with:

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/iga_tuned.toml
```

IGA accepts optional `crossover_floor_ratio`, `crossover_at_mean_ratio`,
`mutation_floor_ratio`, and `mutation_at_mean_ratio` settings. Each multiplies
its operator's base probability. Use ratios between zero and one, with each
floor at or below its corresponding at-mean ratio. IGA's `elite_count` can range
from zero to one fewer than the population size. The
[tuning results](results/iga_tuning/tuning_report.md) include the search ranges,
the selected settings, and the comparison on held-out matrices.

The BA variant is recorded as `binary_v_atan_v1`. Each bat has the same Boolean
gene/condition mask as GA, plus a real velocity per bit, loudness, and pulse rate.
It starts from the same uniform initialization for a matching seed. Each proposal:

1. Samples frequency in `[0, 2)`, updates `v = v + (mask - best) * frequency`
   using numeric bits, and clips velocity to `[-6, 6]`.
2. Independently flips bits with probability `abs(2/pi * atan(pi*v/2))`.
3. When a uniform draw exceeds the bat's pulse rate, replaces that proposal with
   sparse flips around the best mask, at probability `mean_loudness / mask_length`
   per bit. Mean loudness is frozen for the sweep; no flip is forced.
4. Repairs minimum dimensions and evaluates this final proposal once. The best
   feasible evaluated solution updates the archive immediately, even if rejected.
5. Accepts into the bat's current position only for strict improvement and a draw
   below its loudness. Acceptance multiplies loudness by `0.9` and sets pulse rate
   to `0.5 * (1 - exp(-0.9 * generation))`. Rejection retains the previous position,
   score, and acoustics; its newly computed velocity persists.

Initial loudness is `0.9` and pulse rate is zero. If no initial candidate is valid,
bat 0 temporarily guides proposals until a feasible archive exists. Exhausting the
search without a feasible candidate records a failed run. This is a documented
project adaptation of binary BA; parameter choices are baseline defaults. Source
boundaries and equations are in the [BA plan](docs/ba_implementation_plan.md#1-baseline-definition-and-source-boundaries).

IBA (`binary_v_atan_iba_v1`) shares BA's search loop and adds two configurable
operators. The `arctan_decay` schedule decreases inertia from `inertia_max = 0.9`
to `inertia_min = 0.4` over the sweeps reachable within the evaluation budget,
including a partial final sweep. Extra mutation independently flips each bit
of the selected global or local proposal before repair, at probability `1/D`
with `mutation_probability = "auto"`. The final proposal gets one objective
evaluation. Set `inertia_schedule = "fixed"` to use weight 1, and set
`mutation_probability = 0.0` to disable extra mutation. With both changes off,
IBA reproduces BA's numerical results for the same data and seed.
The normalized inertia schedule is a project choice documented in the
[IBA plan](docs/iba_implementation_plan.md). Per-seed comparisons and the separate
operator experiments are recorded in the [IBA execution ledger](docs/iba_implementation_progress.md).

Run the selected IBA parameters with a fresh output directory:

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/iba_tuned.toml --output results/iba_tuned_run
```

The selected config compares BA and IBA at population 72. The tuning study used
BA and original IBA at population 50 as references. The
[IBA tuning report](results/iba_tuning/tuning_report.md) records the full parameter
search, held-out comparison, and exact selected values. Reproduce the search with
`python scripts/tune_iba.py --output results/iba_tuning/study_rerun`.

The shared minimizing objective is:

```text
cost = 1 - mean_pairwise_Pearson + std_pairwise_Pearson + M1/genes + M2/conditions
```

Defaults are `M1=1`, `M2=10`. The dispersion uses population standard deviation
(`ddof=0`), explicitly recorded as the project's `pearson_size_v1` interpretation.
See [implementation overview](docs/implementation_overview.md) for the source ambiguity.
This baseline is not a claim of exact paper reproduction.

The synthetic example has known bicluster membership, evaluated with cell-Jaccard.
FMI/ARI need a defined reference partition; SC/DBI need a defined partition evaluation.
They remain explicitly unavailable for the single-bicluster baseline, with reasons in
results and the report. The optimizer does not use planted truth as fitness.
Lower objective cost does not guarantee better planted-block recovery: cost rewards
coherence and larger selected dimensions, whereas cell-Jaccard measures agreement
with the planted cells. Report both; this synthetic example establishes implementation
behavior, not biological or statistical superiority.

Each experiment saves effective settings, the exact matrix and IDs, a dataset fingerprint,
per-seed JSON/history CSV, summary CSV, objective components, timing, and environment
metadata. Reloading validates provenance and recomputes the saved best objective.
Failed seeds get error records and appear in the report. Exit codes: `0` for a report
with successful runs, `1` when all runs failed, `2` for invalid configuration or artifacts.

## Verification

```powershell
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m compileall -q src
```

See the [GA plan](docs/ga_implementation_plan.md), [BA plan](docs/ba_implementation_plan.md),
and [IGA execution progress](docs/iga_implementation_progress.md) for scope and evidence.
