# Architecture

The assignment uses a Python `src/` layout. Keep source code in `src/iga_iba/`,
research and report material in `docs/`, local datasets in `data/`, generated
experiments in `results/`, and tests in `tests/`. `config.toml` stays at the root
so the documented run command and relative paths remain straightforward.

## Source responsibilities

| Module | Responsibility |
| --- | --- |
| `__main__.py` | Thin entry point for `python -m iga_iba`. |
| `cli.py` | Argument parsing, command orchestration, output messages, exit codes. |
| `config.py` | Load TOML, validate common and per-algorithm settings, resolve paths and numeric parameters. |
| `types.py` | Shared data, bicluster, objective score, history, and result dataclasses. |
| `data.py` | Validate gene-by-condition input, load CSV, generate the seeded synthetic example. |
| `encoding.py` | Encode/decode row and condition masks; repair minimum cardinalities. |
| `objectives.py` | Objective metadata and component-wise Pearson/dispersion/size cost. |
| `algorithms/base.py` | Optimizer contract, Population, counted SearchContext evaluator and copied best archive. |
| `algorithms/ga.py` | Baseline operators, one-generation genetic_step with survivor provenance, and standalone loop. |
| `algorithms/ba.py` | Binary transfer, local proposals, acceptance, acoustic updates, BatState, and shared bat_step. |
| `algorithms/iga.py` | Fitness utilities, adaptive rates, roulette selection, and two-point crossover. |
| `algorithms/iba.py` | Bounded arctangent or printed paper inertia and reusable mutation/inertia callbacks. |
| `algorithms/hybrid.py` | Shared-population IBA→IGA orchestration, Logistic masks, paper mutation and bat-state reconciliation. |
| `metrics.py` | Cell-Jaccard and eligibility-aware evaluation results. |
| `experiments.py` | Dispatch configured GA, BA, IGA, IBA, and hybrid runs across seeds, collect provenance and summaries, persist through `results.py`. |
| `results.py` | Strict JSON, schema validation, dataset fingerprints, reading/writing experiment artifacts. |
| `plots.py` | Shared heatmaps, convergence, quality, and resource figures. |
| `report.py` | Embed shared figures, selected-ID tables, metrics, and provenance in offline HTML. |
| `kegg.py` | Reserved biological enrichment module; no implemented network calls. |

Only algorithms need a subpackage at the present size. Keep related domain functions
in these focused modules rather than introducing a folder for every short file or
an unrelated catch-all utilities module.

The experiment scripts in `scripts/` include IGA and IBA parameter searches.
`tuning.py` provides their shared staged evaluation, ranking, and CSV writing.
It saves the training-selected configuration before running held-out cases and
flushes each completed trial row so it survives a later trial failure.

## Execution flow

```text
python -m iga_iba
    __main__.py -> cli.main
        run:
            config.load_config -> experiments.run_experiment
                data -> configured optimizer -> encoding + objectives
                metrics -> results.write_result + manifest/summary
            report.render_report
        visualize:
            report.render_report (saved artifacts only)

report.render_report
    results.load_experiment -> validated data and runs
    plots -> heatmaps / convergence / quality / resources
    HTML -> embedded figures + selected IDs + metrics + provenance
```

`config.toml` keeps the original GA-only defaults. The GA/BA, GA/IGA, and BA/IBA configs
under `configs/` compare methods with the same seeds and evaluation cap. The runner loads data
once and resolves one settings dictionary per enabled algorithm. Each run owns a
local RNG and has an algorithm/seed identity such as `iga_seed_0`. Optimizer
failures are recorded per run; persistence errors propagate to the CLI.

GA and IGA share one genetic search loop. Their mating factories choose parents,
crossover, and the two mutation rates. The shared loop owns mutation, repair,
scoring, the evaluation budget, and history. IGA's adaptive utilities use saved
parent costs, so fitness-dependent rates do not add hidden objective calls.

BA and IBA share a counted search loop. IBA supplies inertia and mutation callbacks.
Inertia scales the previous velocity once per sweep. Mutation acts on the selected
global or local proposal before repair and its single objective evaluation.
Both methods keep accepted positions/scores separate from the best-evaluated archive.
History's best fields describe that archive; mean cost and valid count describe
the current accepted population. This preserves a feasible result even when the
loudness gate rejects it. See the [BA plan](ba_implementation_plan.md) for exact rules.

`config.py` does not import the optimizer or experiment runner. `results.py` depends
on the domain data/encoding/objective contracts, rather than GA or plotting code.
`plots.py` reads the shared result contracts and validators, rather than the runner.
`report.py` combines results and plots. `cli.py` loads the report renderer only when
needed, so reading numeric artifacts and CLI help do not load Matplotlib.

## Public imports and compatibility

Use `iga_iba.config.load_config`, `iga_iba.experiments.run_experiment`,
`iga_iba.results.load_experiment`, and `iga_iba.report.render_report` in new code.
Top-level optimizer imports such as `from iga_iba import GA` remain supported.

For existing callers, `experiments.py` re-exports the former public configuration
and artifact helpers and forwards `main` to `cli.main`. `plots.render_report`
forwards to `report.render_report`. These small wrappers preserve existing imports
without duplicating implementation. The compatibility wrappers load their targets
locally to avoid import cycles.

## Results and scientific behavior

Schema v1 has one best bicluster per successful run. Its metadata records algorithm,
seed, dataset shape/fingerprint, objective definition/weights, effective settings,
evaluation count, optimization time, components, and eligibility-aware metrics.
The manifest lists successful and failed runs. Readers validate data identities,
indices, histories, and the recomputed best score before rendering. Existing schema-v1
experiment directories remain readable after the module refactor.

Heatmaps show selected Cartesian submatrices in original expression units with a
shared dataset-wide color range. Ticks are thinned to at most 40 per axis; long labels
include their dataset index. The standalone HTML embeds complete selected-ID mappings.
Convergence uses previous-observation alignment within the common observed interval.
Comparisons require matching dataset/objective identities. PNG/SVG exports accompany
the HTML's embedded PNGs.

The objective retains signed Pearson correlation, population SD (`ddof=0`), and the
reciprocal size penalties. The synthetic generator, GA operators, random streams,
search budget, output schema, and CLI behavior were preserved during this refactor.
FMI/ARI/SC/DBI still require an explicitly defined partition evaluation.

## Tests and maintenance

Tests follow their subjects: `test_data.py`, `test_encoding.py`, `test_config.py`,
`test_objectives.py`, `test_ga.py`, `test_ba.py`, `test_results.py`, `test_metrics.py`,
`test_experiments.py`, `test_plots.py`, and `test_cli.py`. Shared fixtures live in
`conftest.py`. `test_module_interfaces.py` exercises focused imports, legacy entry
points, and numeric-module use without loading the visualization stack.

Run `python -m pytest -q`, `python -m ruff check src tests`, and
`python -m compileall -q src` from the root in the configured Python environment.
The active source map is this document; the original implementation plan/progress
files describe the earlier GA implementation and are retained as historical records.
See `implementation_overview.md` for research limitations and `outline.md` for the
assignment report outline.

## Hybrid flow

`SearchContext` owns one RNG, repaired-mask evaluator, evaluation counter, copied
best archive, and history per run. GA, IGA, BA, and IBA now use this same evaluator.
`genetic_step` returns a population plus source indices: retained survivors name
their original input row; every evaluated child has `None`, including identical
copies. `bat_step` updates the supplied population and its own `BatState` in place.

Hybrid passes the post-IBA population directly into IGA. `retain_slots` (the paper
configuration) keeps bat velocity/acoustics by index across genetic replacement.
`retain_survivors_reset_new` preserves survivor state by source index and gives new
offspring zero velocity, initial loudness, and zero pulse rate. The archive is independent of both population replacements and
acceptance. Initialization is phase 0, IBA phase 1, and IGA phase 2; each checkpoint
also records the one-based outer cycle (zero at initialization).

Resolved hybrid settings contain common search/objective values and fully resolved
`iga`/`iba` dictionaries. Phase settings must match all common values. Conditional
schema-v1 validation checks phase order, cycle numbers, per-phase evaluation increments,
allocation totals, and initialization provenance without importing optimizers.

The hybrid configuration names the paper-specific operator choices. Standalone
IGA/IBA defaults and seeded numerical trajectories remain unchanged. `paper_arctan`
uses configured max_generations as its Eq. (2) denominator; normalized `arctan_decay`
uses the number of reachable bat sweeps, including IGA's budget share in the hybrid.
