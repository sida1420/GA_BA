# Simple GA with Shared Results Visualization Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. Use subagents only if the user subsequently chooses delegated execution.

**Goal:** Implement a reproducible, simple genetic algorithm for gene-expression biclustering, with shared result files and visualizations that future optimizers can reuse.

**Architecture:** Keep the existing `src/iga_iba/` package. GA searches binary gene/condition masks using a shared minimizing objective. A separate experiment runner saves a common result contract; `plots.py` consumes that contract to produce per-run and comparative figures plus a portable HTML report.

**Tech Stack:** Python 3.11+, NumPy, pandas, Matplotlib, seaborn, TOML, JSON/CSV/NPZ, pytest. Use existing dependencies; no optimization framework or dashboard server is needed.

**Spec:** [Implementation overview](implementation_overview.md), especially Sections 3-4, 5.1, and 8-12, narrowed by the request to implement a **simple GA** with **shared results visualization**. The concrete choices below are proposed project defaults, not claims of exact paper reproduction.

## Global Constraints

- Preserve `src/`, `docs/`, `data/`, and `results/`; do not reorganize the repository.
- Keep the public entry point `GA(config).optimize(data, seed=...) -> OptimizationResult`.
- Use fixed GA probabilities, uniform initialization, tournament selection, one-point crossover, bit-flip mutation, and one elite. Adaptive GA, BA, hybrid search, and KEGG are later milestones.
- One chromosome has `G_total + C_total` Boolean entries. Return one best bicluster; use Cartesian submatrix indexing.
- Minimize `F = 1 - mean_pairwise_Pearson + std_pairwise_Pearson + M1/g + M2/c`.
- Resolve the overview's dispersion ambiguity for this baseline as population standard deviation (`ddof=0`). Record `objective.name="pearson_size_v1"`; changing this interpretation requires a new objective identity and fresh comparisons.
- Start with `M1=1.0`, `M2=10.0`, at least two genes and two conditions, and selected-profile variance greater than `1e-12`. These are explicit baseline choices, not tuned scientific findings.
- Use a local `numpy.random.Generator` for all stochastic search/repair. Dataset seed and optimizer seed are separate.
- Count every objective call, including invalid and duplicate candidates. Reuse elite/parent scores without reevaluation; do not add a cache in this milestone.
- Every successful run must have saved results and shared visualizations. Plotting may also be rerun from disk without executing GA.
- Compare costs only when dataset fingerprint and objective settings match. Report unavailable metrics with status/reason rather than zero.
- This is a plan deliverable. Execution, dependency installation, algorithm changes, and experiment results are future work.

## Review Focus

1. Missing, nonnumeric, non-finite, duplicate-ID, or misoriented CSV input must fail with a useful message rather than silently changing the data. Covered in Task 1.
2. Constant profiles and populations with no valid candidate must never produce a fake best score or JSON NaN/Infinity. Covered in Tasks 2-4.
3. Repeated seeds, odd offspring counts, and a budget exhausted mid-generation must preserve the best solution and stop within budget. Covered in Task 3.
4. Saved results paired with another dataset or objective must be rejected before comparisons or heatmaps are rendered. Covered in Tasks 4-6.
5. A single GA group, long labels, and headless execution must still produce readable figures and a self-contained report. Covered in Tasks 5-6.

## 1. Scope and selected design

Two practical starting approaches are a hand-written GA in the scaffold or a library-driven GA. Use a hand-written GA: the operators are small, evaluation accounting stays visible, and the assignment can explain every step. A notebook-only experiment would make shared plotting and repeatable command-line runs harder to reuse.

"Shared visualization" means algorithm-independent functions over `OptimizationResult`, common figure styles and axes, and an HTML report that can display several algorithms when their real results become available. The first executable runner supports GA only; plot tests can use clearly identified synthetic fixtures for another algorithm to prove reuse.

The baseline optimizes one coherent submatrix, not a full disjoint partition. It should generate useful figures without inventing FMI/ARI labels or treating one bicluster as a multi-cluster SC/DBI solution.

### GA loop

```text
initialize P independent Bernoulli(0.5) masks
repair minimum row/column cardinalities; evaluate P masks
initialize an independent best-so-far record if a valid candidate exists
repeat until max_generations or max_evaluations:
    copy one best population member and its cached score into the next population
    select parents by size-3 tournaments; lower valid cost wins
    apply one-point crossover with fixed probability 0.8
    flip each bit independently with fixed probability 1 / chromosome_length
    repair minimum cardinalities; evaluate children one at a time
    update best-so-far immediately after each evaluated child
    fill P slots; if budget ends early, fill remaining slots with scored parents
    append a convergence checkpoint, including after a partial final generation
return the copied best valid bicluster; raise a clear error if none was found
```

Sample tournaments without replacement. Break equal-cost tournament ties by the lowest population index. Invalid candidates rank below valid candidates. If all current candidates are invalid, tournaments still produce parents; continue searching until a limit is reached. The elite is the best-ranked current individual, valid if one exists. Choose the crossover cut uniformly from `1..D-1`. Crossover must return copies even when skipped; mutation and repair must not modify parents or the stored champion.

## 2. File map

All paths below are relative to the project root. Source and test paths are planned implementation targets, not files created by this plan.

| File | Change / responsibility |
| --- | --- |
| `src/iga_iba/types.py` | Keep existing contracts; add `ObjectiveScore` and document the shared history/metadata schema. |
| `src/iga_iba/data.py` | Validated CSV loading and a deterministic synthetic demonstration with known membership. |
| `src/iga_iba/encoding.py` | Encode, decode, and minimum-cardinality repair. |
| `src/iga_iba/objectives.py` | Signed Pearson cost with component-level output and explicit invalid reasons. |
| `src/iga_iba/algorithms/ga.py` | Simple GA and reusable fixed operators. |
| `src/iga_iba/experiments.py` | Config loading, GA dispatch, persistence, summaries, and CLI orchestration. |
| `src/iga_iba/metrics.py` | Cell-Jaccard to known synthetic membership; eligibility statuses for partition metrics. |
| `src/iga_iba/plots.py` | Shared heatmaps, convergence, quality/resource comparisons, and HTML rendering. |
| `src/iga_iba/__main__.py` | New thin CLI entry point delegating to `experiments.main`. |
| `config.toml` | Replace the undecided template with the focused baseline configuration below. |
| `tests/conftest.py`, `tests/test_data_encoding.py`, `tests/test_objectives.py`, `tests/test_ga.py`, `tests/test_experiments.py`, `tests/test_plots.py`, `tests/test_cli.py` | Focused domain, optimizer, artifact, visualization, and integration tests. |
| `README.md`, `docs/architecture.md` | Document actual commands, outputs, objective interpretation, and shared plotting contract when implemented. |

Do not modify the BA/IGA/IBA/hybrid implementations in this milestone. Future methods should return the same result schema.

## 3. Configuration to implement

Replace `config.toml` during execution with this runnable synthetic baseline. Resolve `mutation_probability="auto"` to `1 / D` once, before optimization, and save that numeric effective value.

```toml
[experiment]
name = "ga_baseline"
algorithms = ["ga"]
seeds = [0, 1, 2, 3, 4]
output_dir = "results/ga_baseline"

[data]
source = "synthetic"
path = ""
synthetic_seed = 42

[preprocessing]
normalization = "none"
missing_values = "reject"

[search]
encoding = "gene_condition_mask"
population_size = 50
max_generations = 200
max_evaluations = 10000
min_rows = 2
min_columns = 2

[ga]
selection = "tournament"
tournament_size = 3
crossover = "one_point"
crossover_probability = 0.8
mutation = "bit_flip"
mutation_probability = "auto"
elite_count = 1

[objective]
name = "pearson_size_v1"
direction = "minimize"
m1 = 1.0
m2 = 10.0
dispersion = "pairwise_std_ddof0"
variance_epsilon = 1e-12

[visualization]
formats = ["png", "svg"]
dpi = 150
```

Accept `data.source="csv"` with a nonempty path. CSV schema: first header `gene_id`, remaining headers unique condition IDs; one gene per row. Reject missing values and duplicate/empty IDs. Do not impute, normalize, or filter silently. The first baseline expects finite numeric input and records `normalization="none"`.

Validate `P>=2`, `2<=tournament_size<=P`, `elite_count=1`, positive integer generation limits, `max_evaluations>=P`, probabilities in `[0,1]`, positive finite objective weights, and a finite nonnegative variance tolerance. Require unique integer seeds and minimum dimensions between `2` and the actual matrix dimensions. Resolve relative dataset/output paths against the configuration file's directory; an explicit CLI `--output` resolves against the working directory. Reject unsupported algorithms and unknown active configuration keys to catch typos.

## 4. Common result and visualization contract

### 4.1 In-memory and saved run

Reuse `ExpressionData`, `Bicluster`, `ProgressRecord`, and `OptimizationResult`.
Schema v1 compares one best bicluster per successful run; future optimizers can reuse it directly for that comparison. Multi-module archives require a separately specified extension.
Add `ObjectiveScore` with fields:

```python
cost: float | None
mean_correlation: float | None
correlation_std: float | None
gene_penalty: float | None
condition_penalty: float | None
gene_count: int
condition_count: int
valid: bool
reason: str | None
```

Invalid costs/components are `None`, never NaN or Infinity. GA compares valid costs directly; tournament selection needs no fitness-to-utility transform.

Each history checkpoint records cumulative `evaluations`, `elapsed_seconds`, and `scores`. Required score key: `valid_count`. Add `best_cost`, `best_correlation`, `best_genes`, `best_conditions` only once a valid best exists; add `mean_cost` only when the current population has valid members. The mean excludes invalid members. Record initialization, completed generations, and a partial terminal generation. Do not append a duplicate checkpoint when no additional evaluations occurred.

Before persistence, the runner completes `result.metadata` with:

- `schema_version=1`, `run_id`, `algorithm`, `seed`, `dataset_id`, `dataset_fingerprint`, `dataset_shape`;
- `objective`: name, direction, weights, dispersion convention, and variance tolerance;
- effective GA/search settings, preprocessing settings, package versions, and platform;
- `evaluations`, `elapsed_seconds` for optimization only, and `stop_reason`;
- `best_score`: the final objective components; `metrics`: values with status/reason.

Use `run_id="ga_seed_<seed>"` within an experiment containing one fixed effective configuration. GA supplies algorithm/seed, objective components, evaluation counts, timing, and stop reason; the runner adds dataset/provenance fields before persistence. When both limits coincide, use `stop_reason="max_evaluations"`; otherwise use the reached limit's name. Metadata and indices must be validated on load. Timings may differ across repeated executions; masks, objective values, history evaluation positions, and stopping decisions must match for the same data/config/seed in the same environment.

### 4.2 Output layout

```text
results/ga_baseline/
├── effective_config.json
├── dataset.npz                 # Matrix and Unicode IDs; load without pickle
├── manifest.json               # Dataset fingerprint, optional planted truth, schema
├── runs/ga_seed_0/
│   ├── result.json             # Complete OptimizationResult
│   └── history.csv             # Same history in tabular form
├── runs/ga_seed_1/ ...
├── summary.csv                 # One row per run
├── figures/
│   ├── ga_seed_0_heatmap.png    # Also SVG; likewise for other successful runs
│   ├── convergence.png         # Across available runs/algorithms; also SVG
│   ├── quality.png             # Final cost, correlation, and dimensions; also SVG
│   └── resources.png           # Runtime and evaluation counts; also SVG
└── report.html                 # Embedded PNGs, summary, configuration, provenance
```

Create a fresh experiment output directory; refuse an existing directory rather than overwrite it. On a failed optimization, save `error.json` in that run directory with algorithm, seed, and reason; exclude the failed run from numerical summaries and list it in the report. If every run fails, still produce an explanatory report and return a nonzero CLI exit code.

Fingerprint the processed matrix and aligned IDs using SHA-256 of canonical shape/ID metadata and C-contiguous little-endian float64 bytes. Keep the same algorithm in saving and reloading. The manifest lists every algorithm/seed with status and its relative `result.json` or `error.json` path; missing listed artifacts are errors, not silently skipped runs. Match both dataset fingerprint and canonical objective settings before generating comparative figures.

### 4.3 Shared figures

| Figure | Required behavior |
| --- | --- |
| Heatmap | Show the selected expression submatrix with original gene/condition labels and counts. Use one dataset-wide color range for comparable runs. Preserve labels/ordering; for more than 40 labels on an axis, deterministically thin displayed ticks and retain complete IDs in results. |
| Convergence | X = objective evaluations; Y = best-so-far cost, labeled "lower is better". Show seed traces and algorithm-group median with 25th-75th percentile bands. Use previous-observation step alignment over the intersection of each group's observed ranges; no extrapolation beyond an ended run. If no common interval exists, show seed traces only. |
| Quality | Panels for final cost, mean correlation, and selected gene/condition counts. Show individual seed observations and distribution summaries. A single GA group is valid input. |
| Resources | Separate runtime and objective-call panels; show per-seed observations and summaries, with units. Do not imply equal work from generation counts alone. |
| HTML report | Embed the generated PNGs as data URIs, including per-run heatmaps and aggregate figures. Include dataset/objective identity, effective settings, run summaries, failed-run reasons, and metric eligibility. Escape displayed text. The report must open offline as a single shareable file. |

All figures use one shared style and are saved as PNG and SVG at configured resolution. Use fixed colors: GA `#2563eb`, BA `#ea580c`, IGA `#16a34a`, IBA `#9333ea`, hybrid `#dc2626`; assign unknown names deterministically from their SHA-256 digest and a fixed fallback palette. Sort legends by algorithm name and traces by seed. Colors and legend order must not change when the input run list is reordered. Use Matplotlib's headless Agg backend and close every figure after saving. Plotting functions consume results, not GA instances or GA-private state.

## 5. Implementation tasks

Run the following commands from the project root after installing the package with `python -m pip install -e ".[dev]"` in the chosen environment. Use `python -m pytest` consistently. Each task follows a failing-test/minimal-implementation/passing-test cycle. This workspace currently has no Git repository; if Git is initialized for execution, commit each completed, verified task with the suggested message.

### Task 1: Validated input and mask representation

**Files:** modify `src/iga_iba/data.py`, `src/iga_iba/encoding.py`; create `tests/conftest.py`, `tests/test_data_encoding.py`.

**Interfaces:**

- `validate_expression(data: ExpressionData) -> None`.
- `load_expression(path: Path) -> ExpressionData` for the CSV schema above.
- `make_synthetic(*, seed: int = 42) -> tuple[ExpressionData, Bicluster]`.
- `encode(bicluster: Bicluster, *, n_genes: int, n_conditions: int) -> NDArray[np.bool_]`.
- `decode(mask: NDArray[np.bool_], *, n_genes: int, n_conditions: int) -> Bicluster`.
- `repair(mask: NDArray[np.bool_], *, n_genes: int, n_conditions: int, min_rows: int, min_columns: int, rng: np.random.Generator) -> NDArray[np.bool_]`.

The synthetic demonstration is a 40-by-12 standard-normal background. Then draw eight scales uniformly from `[0.5,2.0)`, eight standard-normal offsets, and an 8-by-6 Gaussian noise matrix of SD `0.05`, in that order. Overwrite genes `0..7` and conditions `0..5` with `scale * linspace(-1,1,6) + offset + noise`. Use one local generator, preserve the planted membership, and give IDs `g0..g39`, `c0..c11`. This is a reproducible demonstration, not a benchmark claim.

- [ ] Write failing tests for CSV orientation/IDs, duplicate and empty IDs, nonnumeric/NaN/Infinity cells, identifier-length mismatch, and too-small matrices. Add `expression_data` in `conftest.py`: rows `[1,2,3,4]` and `[2,4,6,8]`, IDs `g0,g1` and `c0..c3`.
- [ ] Add encode/decode tests asserting a 4-by-4 mask `0101|0101` decodes to rows `(1,3)`, columns `(1,3)`, and extracts a 2-by-2 Cartesian matrix. Test out-of-bounds indices, malformed masks, deterministic repair, no parent mutation, and already-feasible repair preserving the selection.
- [ ] Run `python -m pytest tests/test_data_encoding.py -q`; confirm the new behavior is missing before implementation.
- [ ] Implement the listed functions. Repair adds randomly chosen unselected indices only until each minimum is met. Never repair constant profiles by silently changing the scientific objective. Verify same-seed synthetic matrices/truth agree.
- [ ] Rerun the task tests and record the passing output. Review/commit checkpoint: `feat: add validated expression data and binary masks`.

Representative assertion (imports from the declared modules are omitted):

```python
def test_decode_gene_condition_segments():
    mask = np.array([0, 1, 0, 1, 0, 1, 0, 1], dtype=bool)
    assert decode(mask, n_genes=4, n_conditions=4) == Bicluster((1, 3), (1, 3))
```

### Task 2: Shared objective and result semantics

**Files:** modify `src/iga_iba/types.py`, `src/iga_iba/objectives.py`; create `tests/test_objectives.py`.

**Consumes:** `ExpressionData`, `Bicluster`, and Task 1's validation/indexing rules.

**Produces:** `ObjectiveScore` and `score_bicluster(data: ExpressionData, bicluster: Bicluster, *, m1: float, m2: float, variance_epsilon: float = 1e-12) -> ObjectiveScore`.

- [ ] Write `test_perfect_correlation_cost` using `expression_data`. Assert cost `5.5` for rows `(0,1)`/columns `(0,1)` and `3.0` for all four columns, with weights `1,10`; assert mean correlation `1`, dispersion `0`, and correct sizes/penalties.
- [ ] Add anti-correlation, mixed-correlation, constant selected profiles, infeasible dimensions, invalid weights, and non-finite intermediate-result cases. Assert invalid results have `valid=False`, `cost=None`, a stable reason code, and no non-finite component. Include a mixed three-gene case that distinguishes population SD from sample SD.
- [ ] Run `python -m pytest tests/test_objectives.py -q`; confirm failure before implementation.
- [ ] Implement signed Pearson correlations over the selected conditions, using the upper triangle without the diagonal. Reject selected row variance `<=variance_epsilon`; clamp only finite roundoff beyond `[-1,1]`. Use `ddof=0`, return separate penalties, and reject undefined calculations instead of suppressing them into a score.
- [ ] Rerun objective and Task 1 tests. Review/commit checkpoint: `feat: define shared Pearson biclustering objective`.

```python
def test_perfect_correlation_cost(expression_data):
    score = score_bicluster(
        expression_data, Bicluster((0, 1), (0, 1)), m1=1.0, m2=10.0
    )
    assert score.valid
    assert score.cost == pytest.approx(5.5)
    assert score.correlation_std == pytest.approx(0.0)
```

### Task 3: Simple fixed-operator GA

**Files:** modify `src/iga_iba/algorithms/ga.py`, `tests/conftest.py`; create `tests/test_ga.py`. Preserve the existing base-class/public imports.

**Consumes:** Task 1 masks/repair and Task 2 `score_bicluster`.

**Produces:** implemented `GA.optimize`; module helpers:

- `tournament_select(costs: Sequence[float | None], rng: np.random.Generator, *, size: int) -> int`.
- `one_point_crossover(a: NDArray[np.bool_], b: NDArray[np.bool_], rng: np.random.Generator, *, probability: float) -> tuple[NDArray[np.bool_], NDArray[np.bool_]]`.
- `bit_flip_mutation(mask: NDArray[np.bool_], rng: np.random.Generator, *, probability: float) -> NDArray[np.bool_]`.

`GA` receives one resolved flat settings dictionary containing search settings, GA settings, and `m1`, `m2`, `variance_epsilon`. Add a `ga_config` test fixture with `P=6`, tournament size `3`, one elite, five generations, `max_evaluations=25`, crossover `0.8`, mutation `0.1`, minima `2,2`, and weights/tolerance from Task 2.

- [ ] Write operator tests: minimizing tournament preference, invalid-candidate ordering, deterministic ties, crossover preserving length/bits without aliasing, skipped crossover returning independent copies, mutation rate `0` retaining bits and rate `1` flipping every bit.
- [ ] Write optimizer tests: same-seed masks/cost histories/evaluation positions match; returned indices are feasible; stored best cost is non-increasing; input data is unchanged; exactly one best bicluster is returned; no-valid-candidate runs raise `ValueError` with a clear reason.
- [ ] Add a budget-boundary case with `max_evaluations=P+1`, an odd number of offspring slots, and all-equal costs. Assert evaluations never exceed the cap, the final evaluated candidate is considered, history ends at the final count, and scores contain no NaN/Infinity. Test champion-copy isolation against later mutation.
- [ ] Test invalid flat settings through direct `GA.optimize` calls as well as through the runner; enforce the same bounds for callers that do not use TOML.
- [ ] Run `python -m pytest tests/test_ga.py -q`; confirm the stub/operator failures. Implement the loop in Section 1, counting every scoring call. On a partially filled generation, reuse ranked parent copies/scores to fill the remaining slots; do not reevaluate them. A final record uses the updated population and global champion.
- [ ] Run `python -m pytest tests/test_data_encoding.py tests/test_objectives.py tests/test_ga.py -q`. Review/commit checkpoint: `feat: implement reproducible simple GA biclustering`.

```python
def test_partial_generation_respects_budget(expression_data, ga_config):
    settings = {**ga_config, "max_evaluations": ga_config["population_size"] + 1}
    result = GA(settings).optimize(expression_data, seed=0)
    assert result.history[-1].evaluations == settings["max_evaluations"]
    assert len(result.biclusters) == 1
    costs = [p.scores["best_cost"] for p in result.history if "best_cost" in p.scores]
    assert all(b <= a for a, b in zip(costs, costs[1:]))
```

### Task 4: Experiment runner and reusable saved artifacts

**Files:** modify `src/iga_iba/experiments.py`, `src/iga_iba/metrics.py`, `config.toml`; create `src/iga_iba/__main__.py`, `tests/test_experiments.py`.

**Consumes:** `GA.optimize`, `ExpressionData`, `OptimizationResult`, planted truth when available.

**Produces:**

- `load_config(path: Path) -> dict[str, object]` validates schema/types and resolves paths; data-dependent checks and numeric mutation resolution occur in `run_experiment` after loading the matrix.
- `dataset_fingerprint(data: ExpressionData) -> str` implements the canonical hash in Section 4.2.
- `write_result(result: OptimizationResult, directory: Path) -> None` and `read_result(path: Path) -> OptimizationResult`.
- `load_results(directory: Path) -> list[OptimizationResult]`, scanning successful run artifacts and retaining failed-run information in the manifest/report input.
- `load_experiment(directory: Path) -> tuple[ExpressionData, list[OptimizationResult], dict[str, object]]` validates the manifest, listed artifacts, actual data fingerprint, and per-run dataset/objective identity; its last value is the manifest including failure records.
- `cell_jaccard(predicted: Bicluster, reference: Bicluster) -> float` in `metrics.py`.
- `run_experiment(config_path: Path, *, output_dir: Path | None = None) -> Path`.
- `main(argv: Sequence[str] | None = None) -> int`; `__main__.py` calls it via `raise SystemExit(main())`.

- [ ] Write failing configuration tests covering the exact sample TOML, resolved mutation `1/D`, bad probabilities/budgets, unknown active keys, non-GA dispatch, duplicate seeds, and relative paths. Add strict JSON round-trip tests preserving indices/history/metadata and refusing malformed indices or non-finite numeric values.
- [ ] Write integration tests using a small temporary config and CSV/synthetic data. Assert output manifests, matrix/IDs, per-seed results/history, summary rows, fingerprints, and fail-without-overwrite behavior. Corrupt `dataset.npz` and assert the loader detects the fingerprint mismatch before use.
- [ ] Add `cell_jaccard` tests for identical (`1`), disjoint (`0`), and partial cell overlap. In run summaries, mark FMI/ARI as unavailable without a reference partition and SC/DBI as unavailable without a defined partition evaluation. Synthetic membership is used for cell-Jaccard, not invented gene-class labels.
- [ ] Run `python -m pytest tests/test_experiments.py -q`; confirm failure. Implement the runner using registry `{"ga": GA}`, store complete effective provenance, strict JSON (`allow_nan=False`), and the output layout. Persist failed seeds separately; continue other seeds.
- [ ] Rerun Tasks 1-4 tests. The `run` subcommand can produce numeric artifacts at this checkpoint; Task 6 completes the required automatic visualization. Review/commit checkpoint: `feat: persist GA experiments with a shared result schema`.

```python
def test_cell_jaccard_partial_overlap():
    left = Bicluster((0, 1), (0, 1))
    right = Bicluster((1, 2), (1, 2))
    assert cell_jaccard(left, right) == pytest.approx(1 / 7)
```

### Task 5: Algorithm-independent visualizations

**Files:** modify `src/iga_iba/plots.py`, `tests/conftest.py`; create `tests/test_plots.py`.

**Consumes:** successful `OptimizationResult` records with Section 4 metadata, matching `ExpressionData`, configured formats/DPI.

**Produces:**

- `plot_heatmap(data: ExpressionData, result: OptimizationResult, output_dir: Path, *, formats: Sequence[str] = ("png", "svg"), dpi: int = 150) -> list[Path]`.
- `plot_convergence(results: Sequence[OptimizationResult], output_dir: Path, *, formats: Sequence[str] = ("png", "svg"), dpi: int = 150) -> list[Path]`.
- `plot_comparison(results: Sequence[OptimizationResult], output_dir: Path, *, formats: Sequence[str] = ("png", "svg"), dpi: int = 150) -> list[Path]`, producing both quality and resource figures.

- [ ] Write failing tests using complete manually constructed result fixtures labeled `ga` and `ba`; clearly keep these as test data. Confirm all three plot APIs accept both labels without branching into optimizer-specific implementations. Also test a single GA run/group.
- [ ] Assert heatmap values/labels and displayed dimensions match the selected Cartesian submatrix; axes/legends include units and objective direction; color assignments remain stable when fixture order is reversed. Test long-label tick thinning without modifying stored IDs.
- [ ] Test irregular/short histories, missing pre-feasible `best_cost`, ended runs, and empty comparisons. Reject different dataset fingerprints or objective weights/definitions. Assert no aggregate extrapolation after the shortest run's final observation and no fabricated points before its first valid observation.
- [ ] Run `python -m pytest tests/test_plots.py -q`; confirm failure. Implement Section 4.3 with shared palette/layout helpers, Agg rendering, previous-observation alignment, and figure closing. If there are no successful runs, return no numerical figures; the next task renders the explanatory report.
- [ ] Rerun plot tests. Check PNGs are readable and SVGs parse; inspect a generated heatmap and aggregate figures for clipping/legibility. Use content/axes assertions, not exact image-byte snapshots or file-size thresholds. Review/commit checkpoint: `feat: add shared biclustering result visualizations`.

Define `shared_results` in `conftest.py`: complete schema-v1 fixtures for two GA seeds and one BA seed, all referencing `expression_data` and the same objective. Treat them only as plot fixtures, never experiment outputs. Each has an initial and final finite best cost and its own evaluation positions/timing.

```python
def test_convergence_reuses_shared_results(shared_results, tmp_path):
    paths = plot_convergence(shared_results, tmp_path)
    assert {path.suffix for path in paths} == {".png", ".svg"}
    assert all(path.is_file() for path in paths)
```

### Task 6: Portable shared report and full command workflow

**Files:** modify `src/iga_iba/plots.py`, `src/iga_iba/experiments.py`, `README.md`, `docs/architecture.md`; create `tests/test_cli.py` and extend `tests/test_plots.py`.

**Consumes:** Task 4 artifacts/loaders and Task 5 plot functions.

**Produces:** `render_report(experiment_dir: Path) -> Path` in `plots.py`, plus `run` and `visualize` CLI subcommands. Keep persistence readers in `experiments.py` independent of `plots.py`; CLI orchestration uses a local import of `render_report`, and reporting uses `load_experiment`. Exit `0` when at least one run succeeds and the report is generated, `1` when all runs failed but an explanatory report is generated, and `2` for invalid configuration/artifacts. Do not create an import cycle.

- [ ] Write a failing end-to-end test invoking `python -m iga_iba run --config <temp-config> --output <new-temp-directory>`. Use two seeds, `P=6`, two generations, and budget `20`. Assert numeric artifacts, every successful run's PNG/SVG heatmap, aggregate figures, and `report.html` exist with matching dataset/provenance.
- [ ] Add a test for `python -m iga_iba visualize --results <experiment-directory>` in a fresh process that cannot call `GA.optimize`. Assert it regenerates figures/report from saved data only. Test failed seeds, an all-failed experiment, HTML-special labels, corrupted data, incompatible objectives, and a missing result file referenced by the manifest.
- [ ] Run `python -m pytest tests/test_cli.py tests/test_plots.py -q`; confirm failure. Implement report generation with embedded PNG data URIs, escaped labels/settings, summary/status tables, and the documented common palette. `run` automatically renders the report; `visualize` returns nonzero on invalid artifacts and handles all-failed runs with an explanatory report.
- [ ] Verify the HTML contains embedded `data:image/png;base64,` images and no remote assets or relative image dependencies. Open it locally and inspect the heatmap, median/IQR convergence, quality, resources, long labels, and unavailable-metric explanations. Document the actual CLI commands and objective interpretation.
- [ ] Run `python -m pytest -q` and `python -m compileall -q src`. Review/commit checkpoint: `feat: publish portable shared GA experiment reports`.

In the CLI tests, define `completed_experiment` as a fixture executing the small two-seed command above in a subprocess. Assert its exit code and artifacts before returning the output directory.

```python
def test_report_is_self_contained(completed_experiment):
    html = (completed_experiment / "report.html").read_text(encoding="utf-8")
    assert "data:image/png;base64," in html
    assert 'src="figures/' not in html
    assert 'src="http' not in html
```

## 6. Final demonstration and completion criteria

After implementation and passing the task tests, execute from the project root:

```powershell
python -m iga_iba run --config config.toml --output results/ga_demo
python -m iga_iba visualize --results results/ga_demo
```

The first command requires a new output directory. The second regenerates presentation artifacts without optimizing again. For real data, copy the config, set `data.source="csv"` and its path, and select a new output directory.

- [ ] Five configured GA seeds complete or have explicit failure records; successful runs contain one feasible best bicluster and finite, independently recomputable cost components.
- [ ] Same-seed numerical behavior is reproducible; evaluations stay within budget; a returned champion survives later population mutation.
- [ ] One shared schema drives heatmaps, convergence, quality/resource comparisons, and report generation. Tests prove a non-GA result label works without optimizer-specific plotting changes.
- [ ] `report.html` can be shared and opened offline by itself; PNG/SVG figures are separately usable in the assignment report.
- [ ] Dataset/objective identities are checked before plotting; unsupported FMI/SC/DBI/ARI values are explained rather than manufactured.
- [ ] Final report figures are visually inspected, and only actually executed tests/runs are reported as passing.

Do not require a particular paper score, exact planted-module recovery, or guaranteed improvement over every seed's initial population as a completion condition. The first milestone establishes a correct, measurable GA baseline and a reusable results/visualization path for later algorithms.
