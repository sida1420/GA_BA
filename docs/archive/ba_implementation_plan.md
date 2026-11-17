# Binary BA Baseline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [x]`) syntax for tracking. Delegate implementation only if the user chooses that execution approach.

**Goal:** Implement a reproducible binary Bat Algorithm baseline for the same biclustering problem as GA, and compare real GA/BA runs through the existing shared reports.

**Architecture:** Implement `BA.optimize` using shared masks, repair, objective scores, history, and `OptimizationResult`. Extend configuration and experiment dispatch for GA-only, BA-only, and mixed runs. Reuse artifact readers, plots, and HTML generation without duplicating a BA-specific visualization pipeline.

**Tech Stack:** Python 3.11+, NumPy, existing TOML/JSON/CSV/NPZ persistence, Matplotlib/seaborn reports, pytest and Ruff. No additional dependencies.

**Spec:** [Implementation overview](implementation_overview.md), Sections 3-5.1 and 8-12; [current architecture](../architecture.md); and the baseline decisions specified below. This plan uses the November 12 module layout, not the older GA plan's combined `experiments.py`/`plots.py` layout.

**Status:** Implemented and verified. See [execution progress](ba_implementation_progress.md) for test evidence, the ten-run demonstration, final review, and follow-up code cleanup. The root GA-only configuration remains unchanged.

## Global Constraints

- Preserve `src/iga_iba/`, `docs/`, existing CLI commands, documented imports, and schema-v1 artifacts.
- Preserve `BA(config).optimize(data, seed=...) -> OptimizationResult` and the current GA behavior.
- Both methods use the same gene/condition Boolean masks, minimum dimensions, input data, and shared objective `pearson_size_v1` with its recorded weights and `ddof=0` interpretation.
- Return one best feasible bicluster. Do not equate population size with the number of discovered biological modules.
- Use uniform initialization for this baseline. No chaotic initialization, dynamic inertia, additional mutation stage, genetic operators, density clustering, or stagnation restart.
- Name the implemented variant `binary_v_atan_v1` in BA metadata. It is a documented project adaptation, not a claim of exact reproduction of a published BBA implementation.
- Use a local `numpy.random.Generator`; no global RNG, no dataset truth in fitness, and no dependency on which other algorithms ran first.
- Count initialization and every final candidate evaluation, including invalid/duplicate candidates. Do not introduce caching or hidden objective calls.
- Keep current `config.toml` as the GA-only default. Add a separate comparison config; existing results must not be overwritten.
- Shared plots compare only matching dataset fingerprints and objective settings. Unavailable FMI/ARI/SC/DBI remain explicitly unavailable under the single-bicluster protocol.

## Review Focus

1. Boolean subtraction, non-finite BA parameters, or invalid acoustic probabilities must not corrupt velocity or acceptance. Tasks 1-2.
2. Candidate rejection must leave the current mask/score and acoustic state consistent, while independently retaining the best feasible evaluated solution. Tasks 2-3.
3. All-invalid initialization, ties, zero velocity, and a mid-sweep budget boundary must terminate predictably without fabricated scores. Tasks 2-3.
4. BA-only and mixed configurations must resolve the correct settings without GA-only keys, and every run must have the correct algorithm identity. Tasks 1 and 4.
5. Older GA artifacts, mixed real GA/BA outputs, one failed algorithm, and replotting without optimization must work through the same report path. Tasks 4-5.

## 1. Baseline definition and source boundaries

The original continuous BA provides frequency/velocity updates, local proposals, and loudness/pulse controls. Its position arithmetic requires adaptation for binary decisions. See [Yang (2010), Sections 3.1-3.2](https://arxiv.org/pdf/1004.4170). For this assignment, combine that structure with an explicitly defined binary neighborhood.

Supporting local sources:

- [Al-Asadi and Al-Mamory (2023)](../related_works/An%20Improved%20BAT%20Algorithm%20Using%20Density-Based%20Clustering.pdf), PDF pp. 4-6: baseline BA description; its clustering/chaotic enhancements are excluded.
- [Wu et al. (2025)](../related_works/Gene%20expression%20data%20mining%20hybrid%20biclustering%20improved%20GA%20and%20BA.pdf), PDF p. 4, Eq. (3): V-shaped transfer. Use the same transfer family for a future IBA comparison, while excluding its dynamic inertia and extra mutation.
- [Mirjalili et al., Binary bat algorithm](https://doi.org/10.1007/s00521-013-1525-5) is a reference for the binary-BA family; this plan does not assert that the project-specific rules below exactly reproduce it.

Two possible implementations were considered: continuous latent positions followed by binary thresholding, or Boolean positions with velocity-controlled bit flips. **Recommend the latter** because it preserves the GA representation and matches the overview's proposed shared transfer mechanism for BA/IBA. The choices below define that proposed baseline completely so they can be reviewed before execution.

### 1.1 State and initialization

For `P` bats and chromosome length `D = genes + conditions`, maintain:

| State | Shape / initial value | Meaning |
| --- | --- | --- |
| `positions` | Boolean `(P,D)`, independent probability `0.5` bits, then shared repair | Current accepted bicluster masks. |
| `scores` | `P` shared `ObjectiveScore` values | Costs of current accepted masks. |
| `velocities` | Float64 `(P,D)`, all zeros | Search state controlling flip probabilities. |
| `loudness` | Float64 `(P,)`, all `loudness_initial` | Probability gate for accepting a better candidate. |
| `pulse_rates` | Float64 `(P,)`, all zero | Controls whether the local proposal replaces the global proposal. |
| `best_mask`, `best_score` | Copies of the best feasible evaluated candidate | Independent archive; not aliased to a bat. |

Initialize and evaluate bats in index order using the same Bernoulli draws and repair routine as GA. With equal `P`, data, minima, and seed, their initial masks should match. Later random draws differ because the algorithms differ.

If initialization has no valid score, keep searching: use a copy of bat 0 as temporary guidance until the first feasible candidate is found. Do not give that fallback a valid best cost. If no feasible candidate is found before stopping, raise `ValueError("no valid bicluster found within the evaluation budget")` for the runner's failed-run path.

### 1.2 Frequency, velocity, and global binary proposal

For each bat, draw one scalar `u ~ Uniform(0,1)` and calculate:

$$
f_i=f_{min}+(f_{max}-f_{min})u,
$$

$$
v'_i=\operatorname{clip}\left(v_i+
  (\operatorname{float}(x_i)-\operatorname{float}(b))f_i,
  -v_{limit},v_{limit}\right).
$$

Here `b` is the best evaluated mask available before this bat's proposal, or the temporary fallback. Cast masks before subtraction: NumPy Boolean subtraction is invalid. Fixed symmetric velocity clipping is a declared numerical/representation choice; the inertia multiplier is exactly `1`, with no schedule.

Convert each velocity coordinate into a flip probability:

$$
V(v)=\left|\frac{2}{\pi}\arctan\left(\frac{\pi v}{2}\right)\right|,
\qquad y_{ij}=x_{ij}\ \operatorname{XOR}\ [u_{ij}<V(v'_{ij})].
$$

Draw `D` independent uniforms for the flip decisions. Implement the equivalent `2/pi * abs(arctan2(v, 2/pi))` if useful to avoid an overflowing intermediate product for large finite helper inputs. `V(0)=0`; larger speed magnitude increases the chance of flipping. This is not continuous movement toward the best bit string, and does not guarantee a smaller Hamming distance.

Retain `v'_i` as the next velocity even if the final candidate is rejected. Positions and their scores remain accepted-state values. Record the update convention as part of the variant definition.

### 1.3 Local binary proposal

At the start of each sweep, calculate the current mean loudness `A_mean`. After generating the global proposal, draw `u_local`:

- If `u_local > pulse_rates[i]`, replace the proposal with a copied best/fallback mask whose bits flip independently with probability `q = A_mean / D`.
- Otherwise keep the global proposal.

This defines a sparse binary neighborhood, with expected flip count `A_mean`, in place of a continuous random walk. It is a **project adaptation**. It is not the extra mutation stage reserved for IBA. Do not force a flip when none occurs; unchanged masks are valid proposals and still consume an evaluation.

Repair the final proposed mask once, then evaluate it once. The replaced global proposal is not scored. Thus each processed bat consumes exactly one objective evaluation per sweep.

### 1.4 Best archive, acceptance, and acoustic updates

Draw one acceptance uniform for every evaluated candidate, including invalid candidates. Use strict improvement, with no stochastic acceptance of worse/equal-cost masks:

```text
candidate is feasible
AND (current score is invalid OR candidate.cost < current.cost)
AND acceptance_draw < current loudness
```

If accepted, replace that bat's mask/score with copies of the candidate and update:

$$
A'_i=\alpha A_i,\qquad
r'_i=r_{max}\left(1-e^{-\gamma t}\right),
$$

where `t` is the one-based sweep index. Acoustic state changes only on acceptance. `r_max` is the schedule's ceiling; the initial pulse rate is zero. Use stable exponential evaluation, saturating to the limit for very large positive `gamma*t`.

**Before the acceptance decision**, update the independent best archive whenever a feasible candidate strictly improves the best evaluated cost. Therefore a candidate can be returned as the best result even if its loudness gate prevents it from becoming a current bat position. This archive semantics matches the project's best-evaluated-solution history; record it explicitly rather than confusing it with current-swarm acceptance. Ties retain the earlier best.

Updates are sequential: the next bat can use a newly improved archive. Freeze only `A_mean` at sweep start, not the best archive. On rejection, keep the current mask/score and `A_i/r_i` unchanged; keep the updated velocity as specified above.

### 1.5 Budget and stopping

```text
validate input/settings/seed
initialize and score P bats; record initialization history
for t in 1..max_generations:
    stop before another bat if max_evaluations has been reached
    snapshot mean loudness
    for bat in index order while budget remains:
        frequency -> updated velocity -> global proposal
        optional replacement by local proposal
        repair -> evaluate once -> update best archive
        accept/reject current position; update acoustics only if accepted
    record history if at least one additional candidate was evaluated
return one best feasible bicluster, or fail explicitly if none exists
```

Use the current history keys (`valid_count`, `mean_cost` when defined, and best-cost/correlation/dimension keys once a valid archive exists). Population statistics describe accepted positions; best fields describe the independent archive. Reuse GA's overflow-safe mean convention. Include a partial final sweep; do not append duplicate evaluation counts.

For fair comparisons, make the evaluation budget the binding limit: `P=50`, `max_evaluations=10000`, `max_generations=500`. GA currently uses 49 evaluations per complete generation after initialization; BA will use 50 per complete sweep. Equal generation limits alone do not imply equal search work. Do not alter GA's loop to make these counts artificially equal.

## 2. Configuration and compatibility

Create `configs/ga_ba_baseline.toml` during implementation by copying the current root config, making these changes:

- `[experiment] name="ga_ba_baseline"`, `algorithms=["ga","ba"]`, `output_dir="../results/ga_ba_baseline"`.
- `[search] max_generations=500`; retain `population_size=50`, `max_evaluations=10000`, and the current minima.
- Keep the same synthetic seed `42`, search seeds `0..4`, objective, preprocessing, and visualization settings.
- Retain `[ga]` unchanged and add:

```toml
[ba]
transfer = "v_atan"
local_search = "best_sparse_flip"
frequency_min = 0.0
frequency_max = 2.0
velocity_limit = 6.0
loudness_initial = 0.9
pulse_rate_max = 0.5
alpha = 0.9
gamma = 0.9
```

These are starting project settings, not tuned optima. Validate finite numeric values, `0 <= frequency_min < frequency_max`, `velocity_limit > 0`, `0 < loudness_initial <= 1`, `0 < pulse_rate_max <= 1`, `0 < alpha <= 1`, and `gamma > 0`. Reject Boolean numerics, unsupported operator names, non-finite intermediate velocity, and malformed direct optimizer settings with contextual `ValueError`.

The resolver provides a flat dictionary containing the eight common keys (`population_size`, `max_generations`, `max_evaluations`, `min_rows`, `min_columns`, `m1`, `m2`, `variance_epsilon`) plus the BA numeric parameters and the two operator names. It must not include GA crossover/tournament/elite keys.

Configuration sections `experiment`, `data`, `preprocessing`, `search`, `objective`, and `visualization` remain required. Require `[ga]` only when GA is enabled and `[ba]` only when BA is enabled. Validate any supplied recognized algorithm section, even if inactive; continue rejecting unknown keys. Algorithm names must be a nonempty, unique list drawn from `ga/ba`. BA-only files can omit `[ga]` entirely.

Extend `resolved_settings(config, shape=None, *, algorithm="ga")` without breaking existing positional callers. It returns that algorithm's validated flat settings. `load_config` validates each supplied section rather than always resolving GA. Data-dependent dimension checks and `1/D` GA mutation resolution still happen after loading the shared matrix.

## 3. File map

| File | Planned work |
| --- | --- |
| `src/iga_iba/algorithms/ba.py` | Implement movement/local/acceptance helpers and `BA.optimize`. Keep bat arrays local to this module. |
| `src/iga_iba/config.py` | Common search validation, BA validation, algorithm-aware resolution and optional sections. Preserve GA outputs. |
| `src/iga_iba/experiments.py` | Dispatch from a small `{"ga": GA, "ba": BA}` registry and persist each algorithm/seed run. |
| `src/iga_iba/cli.py` | Update GA-only help wording; preserve command syntax and exit codes. |
| `configs/ga_ba_baseline.toml` | New reproducible mixed comparison configuration. |
| `tests/test_ba.py` | New numerical/state/budget/reproducibility tests. |
| Existing `tests/test_config.py`, `test_results.py`, `test_experiments.py`, `test_plots.py`, `test_cli.py`, `conftest.py` | Extend with real BA and mixed-result coverage; preserve GA/legacy tests. |
| `README.md`, `docs/architecture.md` | Document the variant, commands, parameters, source boundaries, and output comparison. |

No new optimizer framework, shared state package, or BA report module. `types.py`, `data.py`, `encoding.py`, `objectives.py`, `metrics.py`, and the result schema should remain unchanged. `results.py`, `plots.py`, and `report.py` already support the intended contract; change them only if a failing integration test demonstrates an actual requirement gap.

## 4. Implementation tasks

Use the project environment (`.venv\\Scripts\\python.exe` on this workspace), write tests before implementation, and check failure causes before fixing them. Run the whole suite after each task. This workspace has no Git repository; record task evidence without initializing Git. If execution takes place in a Git checkout later, make one verified commit per task.

### Task 1: Algorithm-aware configuration with GA compatibility

**Files:** modify `src/iga_iba/config.py`, `tests/test_config.py`, `tests/conftest.py`; create `configs/ga_ba_baseline.toml`.

**Interfaces:**

- Preserve `validate_ga_settings(config: Mapping[str, object], shape: tuple[int,int] | None = None) -> dict[str,object]`.
- Add `validate_ba_settings` with the same signature for the flat BA keys above.
- Add `validate_search_settings(config: Mapping[str, object], shape: tuple[int,int] | None = None) -> dict[str,object]` for exactly the eight common keys; both algorithm validators add their own key/probability checks.
- Extend `resolved_settings(config: dict, shape: tuple[int,int] | None = None, *, algorithm: str = "ga") -> dict`.

- [x] Add failing tests for unchanged GA-only files, BA-only files without `[ga]`, and mixed files. Assert GA mutation resolves to `1/52` for shape `(40,12)`, while BA settings contain `frequency_max=2.0` and no `tournament_size` or `mutation_probability`.
- [x] Add invalid-parameter/section tests: unsupported/duplicate/empty algorithm names, missing active sections, unknown inactive keys, non-finite bounds, `alpha=0`, `pulse_rate_max>1`, reversed frequency bounds, and infeasible dimensions. Existing rejection of `ba` without a required `[ba]` section remains valid; add a separate supported-BA case.
- [x] Run `python -m pytest tests/test_config.py -q`; expect the new cases to fail before implementation.
- [x] Implement the validators/resolver and comparison config. Add `ba_config` in `conftest.py`: `P=6`, five sweeps, budget `25`, current common weights/minima/tolerance, and the `[ba]` values above. Preserve GA validator semantics and default config behavior.
- [x] Run `python -m pytest -q`; expect all tests to pass. Checkpoint: `feat: configure binary BA and mixed baseline runs`.

### Task 2: Testable binary movement and acoustic rules

**Files:** modify `src/iga_iba/algorithms/ba.py`; create `tests/test_ba.py`.

**Interfaces:**

- `transfer_probability(velocity: NDArray[np.float64]) -> NDArray[np.float64]`.
- `propose_global(mask, velocity, best, rng, *, frequency: float, velocity_limit: float) -> tuple[NDArray[np.bool_], NDArray[np.float64]]`.
- `propose_local(best: NDArray[np.bool_], rng: np.random.Generator, *, mean_loudness: float) -> NDArray[np.bool_]`.
- `accept_candidate(current: ObjectiveScore, candidate: ObjectiveScore, *, loudness: float, draw: float) -> bool`.
- `update_acoustics(loudness: float, *, alpha: float, pulse_rate_max: float, gamma: float, generation: int) -> tuple[float,float]`.

- [x] Write hand-derived transfer tests: `V(0)=0`, `V(2/pi)=0.5`, symmetry, finite outputs in `[0,1]`, monotonicity in magnitude, and no overflow on large finite input. Test invalid/non-finite helper inputs explicitly.
- [x] With all-zero velocity, frequency zero, and equal `mask/best`, assert the global proposal preserves bits without aliasing. For `mask=[1,0]`, `best=[0,1]`, old velocity `[0,0]`, frequency `2`, assert updated velocity `[2,-2]` before any tighter clipping. Test Boolean dtype preservation and unchanged input arrays.
- [x] Test local proposals with `mean_loudness=0` returning an independent copy; same RNG seed reproduces flips. Test acceptance boundaries: lower cost plus draw `0.2`/loudness `0.9` accepts; draw `0.95` rejects; ties/worse/invalid candidates reject; a valid candidate can replace an invalid current score.
- [x] Test acoustics with loudness `1`, alpha `0.5`, ceiling `0.5`, gamma `log(2)`, generation `1`: expect `(0.5,0.25)`. Test positive monotonic pulse schedules and saturation without non-finite output.
- [x] Run `python -m pytest tests/test_ba.py -q` to observe the missing helpers, implement the defined rules, then run the full suite. Checkpoint: `feat: add binary bat movement and acceptance operators`.

### Task 3: Complete the counted BA optimizer

**Files:** modify `src/iga_iba/algorithms/ba.py`, `tests/test_ba.py`.

**Consumes:** Tasks 1-2, shared `validate_expression`, `repair`, `decode`, `score_bicluster`, `objective_settings`, and common result dataclasses.

**Produces:** working `BA.optimize(data: ExpressionData, *, seed: int) -> OptimizationResult`.

- [x] Add failing optimizer tests: same-seed masks/components/history positions match; input matrix unchanged; one feasible result; independent best cost non-increasing; direct settings/seed validation; no-valid-candidate error after the permitted search.
- [x] Test budgets `P`, `P+1`, and `P+7` with `P=6`: exact final counts `6`, `7`, and `13`, no duplicate history positions, and no lost final candidate. Add a generation-limit case: `P=6`, two sweeps, budget `100` gives `18` evaluations and `stop_reason="max_generations"`.
- [x] Test state separation with deterministic proposal/acceptance seams: a rejected improved candidate updates the archive but does not replace the current mask/score or change acoustics; later proposals cannot mutate the archive. Test all-invalid initialization can recover when a later proposal is feasible.
- [x] Run `python -m pytest tests/test_ba.py -q`; confirm the optimizer cases fail against the stub. Implement Sections 1.1-1.5, using independent copies and explicitly ordered RNG draws: frequency scalar, global `D` uniforms, local gate, local `D` uniforms only if selected, repair draws, then acceptance scalar. Evaluate only the final repaired proposal.
- [x] Populate metadata: `algorithm="ba"`, `variant="binary_v_atan_v1"`, seed, objective, flat settings, best components, evaluations, optimization time, and stop reason. When both limits coincide, choose `max_evaluations`. Keep acoustic/velocity state internal; history uses the shared keys and finite-only statistics.
- [x] Run the full suite, including a large-finite-objective test analogous to GA's mean-overflow regression. Compare a budget-`P` GA/BA run on the same data/seed and assert identical initial best masks/components. Checkpoint: `feat: implement reproducible binary BA biclustering`.

Representative budget assertion (imports omitted):

```python
def test_ba_stops_mid_sweep(expression_data, ba_config):
    settings = {**ba_config, "max_evaluations": 7}
    result = BA(settings).optimize(expression_data, seed=0)
    assert result.metadata["algorithm"] == "ba"
    assert result.metadata["evaluations"] == 7
    assert [p.evaluations for p in result.history] == [6, 7]
    assert len(result.biclusters) == 1
```

### Task 4: Mixed runner, identities, and persisted results

**Files:** modify `src/iga_iba/experiments.py`, `tests/test_experiments.py`, `tests/test_results.py`, and `tests/conftest.py`.

**Consumes:** algorithm-specific resolved dictionaries and `GA/BA.optimize` through the same interface.

**Produces:** existing `run_experiment(config_path: Path, *, output_dir: Path | None = None) -> Path`, generalized to configured algorithms.

- [x] Add failing BA-only and mixed-run integration tests. With algorithms `["ga","ba"]` and seeds `[0,1]`, expect exactly four unique run IDs/directories and summary rows: `ga_seed_0`, `ga_seed_1`, `ba_seed_0`, `ba_seed_1`. Use one dataset fingerprint and objective definition throughout.
- [x] Assert BA metadata/settings survive `write_result`/`read_result` and `load_experiment` without invented GA fields. Verify the effective config contains the numeric GA mutation value and separate BA settings, rather than overwriting one with the other.
- [x] Run `python -m pytest tests/test_experiments.py tests/test_results.py -q`; observe failures. Replace hardcoded GA identifiers/dispatch with the small registry and nested algorithm/seed loop. Resolve each algorithm once after loading the dataset once. Keep separate local RNG instances per run and preserve unchanged GA-only output conventions.
- [x] Test changing algorithm order leaves each algorithm/seed's numerical result unchanged. Test a BA run failure is recorded under `ba_seed_<seed>/error.json` while other runs continue; constant-data experiments still produce explicit all-failed artifacts. Persistence/config errors must not be silently mislabeled as an optimizer failure.
- [x] Run the whole suite. Old GA results must still load through `results.py` and legacy `experiments` imports. Checkpoint: `feat: run GA and BA through shared experiment artifacts`.

### Task 5: Real shared visual comparisons and final demonstration

**Files:** extend `tests/test_plots.py`, `tests/test_cli.py`; update `src/iga_iba/cli.py`, `README.md`, and `docs/architecture.md`. Reuse `report.py`/`plots.py` implementations.

**Interfaces:** unchanged `plot_heatmap`, `plot_convergence`, `plot_comparison`, `render_report`, `cli.main`; no BA-specific renderer.

- [x] Add failing CLI/integration tests executing the small mixed config with real GA and BA. Assert four successful records, four per-run heatmaps, the three aggregate PNG/SVG figures, complete selected-ID tables, and one self-contained HTML report.
- [x] Add actual-run plot checks for both labels, matching objective-evaluation axes, current stable GA/BA colors, median/IQR behavior, and valid BA-only reports. Mark existing manually constructed BA plotting fixtures as fixtures; do not present them as measured BA performance.
- [x] Test `visualize` in a fresh process with both `GA.optimize` and `BA.optimize` disabled; it must regenerate the report from disk. Test partial failure returns exit `0`, all failed returns `1`, invalid config/artifacts returns `2`, and mixed dataset/objective identities are rejected.
- [x] Update CLI help from GA-only wording to configured optimizers. Document the binary adaptation, acceptance/archive distinction, source references, comparison config path resolution, and the continuing objective-versus-recovery limitation. Run the tests, Ruff, and source compilation.
- [x] Execute the full comparison commands below using a new output directory. Inspect heatmaps, aggregate figures, and the HTML offline; verify no broken images, algorithm labels, clipped IDs, external assets, or plotting-triggered optimization. Recompute both methods' saved best costs and summarize actual per-seed costs, cell-Jaccard, evaluation counts, and runtime without claiming either method must win.

```powershell
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m ruff check src tests
.\.venv\Scripts\python.exe -m compileall -q src
.\.venv\Scripts\python.exe -m iga_iba run --config configs/ga_ba_baseline.toml --output results/ga_ba_demo
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/ga_ba_demo
```

Checkpoint: `feat: compare GA and binary BA in shared visual reports`.

## 5. Completion criteria and limits

- [x] GA-only, BA-only, and mixed configurations work; the current default and existing public imports remain compatible.
- [x] Binary transfer, local search, acceptance, velocity persistence, acoustics, and archive policies match the documented variant and have meaningful tests.
- [x] Identical data/config/seed reproduce numerical results within the same environment. Algorithm execution order does not affect per-run RNG state.
- [x] Every run respects its evaluation cap, records feasible best-score components or an explicit failure, and saves strict finite JSON.
- [x] Both algorithms finish the full comparison at 10,000 evaluations under the proposed 500-generation ceiling, unless a real failure is recorded. Costs are compared under the same objective, with recovery measured separately.
- [x] One shared report presents real GA/BA results and can be regenerated and shared offline. The original GA experiment directories remain untouched.
- [x] Existing tests and new tests pass; a final code review checks state/acceptance/budget and cross-algorithm artifact handling before completion is claimed.

The current synthetic generator and objective remain unchanged in this milestone so the BA addition has a controlled comparison. A richer synthetic benchmark, alternative objective weights, multiple-bicluster extraction, and IBA mechanisms require separate experiments. No published accuracy target or guaranteed planted-block recovery is an acceptance condition.
