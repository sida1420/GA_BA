# GA, BA, IGA, IBA, and hybrid biclustering

Simple GA, binary Bat Algorithm (BA), Improved Genetic Algorithm (IGA), and
Improved Bat Algorithm (IBA) search for one coherent gene/condition submatrix.
They share encoding, fitness, saved results, plots, and an offline report.
The hybrid alternates IBA and IGA on one population under one evaluation budget.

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
├── scripts/             # IGA diagnosis and shared IGA/IBA tuning experiments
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

The supplied standalone methods keep their established fitness and bit-flip semantics;
the hybrid adds the paper-specific operators. Those comparisons measure the complete
methods. The uniform/Logistic hybrid ablation holds operators fixed to measure
initialization separately. The generated [demo report](results/hybrid_paper_demo/report.html)
and [validation tables](results/hybrid_paper_validation/summary.csv) use synthetic data.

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
