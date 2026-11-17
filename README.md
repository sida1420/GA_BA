# GA, BA, IGA, IBA, and hybrid biclustering

Search for a coherent subset of genes and experimental conditions in an expression matrix. The project includes baseline GA and binary BA, standalone IGA and IBA, a legacy alternating hybrid, and a cooperative IGA–IBA hybrid. All methods use the same result format and visualizations.

## Setup

Use Python 3.11 or later. Run the commands from the repository root. If `.venv` is already set up, start with the run commands below.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e ".[dev]"
```

## Run and view results

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config config.toml --output results/ga_demo
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_cooperative.toml --output results/cooperative_demo
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/cooperative_demo
```

`run` requires a fresh output directory. `visualize` rebuilds the figures and offline `report.html` from saved runs. Each result records the selected gene and condition IDs, objective components, settings, convergence history, and actual evaluation count. See the [results index](results/README.md) for recorded experiments and verification evidence.

| Configuration | Use |
| --- | --- |
| [config.toml](config.toml) | Run the GA baseline on a seeded synthetic matrix. |
| [ga_ba_baseline.toml](configs/ga_ba_baseline.toml) | Compare GA and BA. |
| [ga_iga_comparison.toml](configs/ga_iga_comparison.toml) | Compare GA and standalone IGA. |
| [ba_iba_comparison.toml](configs/ba_iba_comparison.toml) | Compare BA and standalone IBA. |
| [hybrid_cooperative.toml](configs/hybrid_cooperative.toml) | Run IGA and IBA with separate populations, independent warm-up, and solution exchange. |
| [hybrid_comparison.toml](configs/hybrid_comparison.toml) | Run the legacy alternating hybrid alongside standalone IGA and IBA. |
| [cooperative_study.toml](configs/cooperative_study.toml) | Configure development and confirmation runs for the cooperative study driver. |

Choose one of the eight prepared yeast matrices for a real-data run. Copy `config.toml`, set `[data] source = "csv"`, and provide the matrix path relative to your config. CLI output paths resolve relative to the current directory. [Dataset catalog](data/README.md) · [CSV format](docs/experiment_reference.md#real-expression-data)

## Where to read the code

| Path | Responsibility |
| --- | --- |
| [cli.py](src/iga_iba/cli.py) and [experiments.py](src/iga_iba/experiments.py) | Run commands, resolve inputs, dispatch optimizers, and persist results. |
| [iga.py](src/iga_iba/algorithms/iga.py) and [ba.py](src/iga_iba/algorithms/ba.py) | Shared genetic generation and bat sweep. GA and IBA use these same loops. |
| [cooperative.py](src/iga_iba/algorithms/cooperative.py) and [hybrid.py](src/iga_iba/algorithms/hybrid.py) | Cooperative search and legacy hybrid scheduling. |
| [base.py](src/iga_iba/algorithms/base.py) and [objectives.py](src/iga_iba/objectives.py) | Counted evaluation, best solution tracking, and Pearson-based cost. |
| [results.py](src/iga_iba/results.py), [plots.py](src/iga_iba/plots.py), and [report.py](src/iga_iba/report.py) | Saved data validation, shared plots, and offline reports. |
| [study_cooperative_hybrid.py](scripts/study_cooperative_hybrid.py) | Freeze trial settings, resume runs, and analyze cooperative results. |

## Project references

- Overview of current documentation and archived implementation notes. [Documentation index](docs/README.md)
- Code ownership and execution flow. [Architecture](docs/architecture.md)
- Detailed algorithm settings, benchmark commands, and past tuning runs. [Experiment reference](docs/experiment_reference.md)
- Cooperative hybrid design and independent confirmation. [Method and results](docs/hybrid_redesign_results.md)
- Line audit and comparisons with the original implementation. [Simplification progress](docs/optimizer_simplification_progress.md)
- Assignment material. [Report source](docs/final_assignment_report.md) · [Offline report](results/assignment_report/final_assignment_report.html)

## Verify

```powershell
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m ruff check src scripts tests
.\.venv\Scripts\python.exe -m ruff format --check src scripts tests
```
