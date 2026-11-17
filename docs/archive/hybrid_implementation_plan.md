# Hybrid IGA–IBA Implementation Plan

> **For agentic workers** Use superpowers:executing-plans to implement the tasks and record their verification. The current workspace uses an execution ledger for checkpoints.

**Goal** Implement a hybrid that alternates IBA and IGA updates of one population under one evaluation budget, then compare it against the standalone algorithms.

**Architecture** Extract shared population and evaluation state, then expose a single genetic generation and a single bat sweep. The hybrid owns the phase schedule and reconciles bat state after each genetic generation. Existing operators, parameter validators, artifacts, and visualization remain the building blocks.

**Tech stack** Python 3.11+, NumPy, TOML, pytest, Ruff, and the existing report stack.

**Spec** The [implementation overview, §6](implementation_overview.md#6-hybrid-orchestration-and-population-handoff) describes population handoff and the open bat-state policy. The choices below define the project variant `alternating_iba_iga_v1`. IBA-to-IGA flow and Logistic initialization draw on the published method. The paper contains conflicting descriptions of phase direction, so the project records its chosen schedule explicitly. [Wu, Wang, and Wang (2025), Eq. (12) and Figs. 7–8](https://www.nature.com/articles/s41598-025-18326-x)

**Status** Implemented; final verification recorded in the execution ledger; see [execution record](hybrid_implementation_progress.md).

**Execution amendments (latest user requirement: stay close to the paper):** The
primary configuration uses Logistic initialization, printed `paper_arctan` inertia,
Eq. (4) best-guided mutation, inverse-cost roulette, two-point crossover, zero-floor
adaptive probabilities, and swap/insertion mutation. Its genetic elite count is zero and `retain_slots` keeps bat dynamics across genetic replacement.
Uniform initialization and the established standalone operators remain selectable
for ablations and seeded parity checks. The original defaults and worked budget
example below describe the earlier design; these amendments supersede them. Paper
coefficients and state-handoff ambiguities are recorded explicitly in the ledger.

## Global constraints

- Use one local RNG, one repaired-mask evaluator, one best-evaluated archive, and one evaluation counter per run.
- Use the existing gene/condition mask, minimum dimensions, `pearson_size_v1` objective, and metric eligibility rules.
- Preserve the seeded numerical behavior and public entry points of GA, BA, IGA, and IBA during the extraction.
- Use the same data, phase parameters, population size, and evaluation cap when comparing the hybrid and standalone methods.
- Count every evaluated child and bat proposal, including invalid or duplicate masks. Retained scores travel with their masks.

## Review focus

1. A phase disabled in a uniform-initialization hybrid must reproduce the enabled standalone method's masks, costs, and common history fields for the same seed and settings (Tasks 1–3).
2. A budget ending during either phase must stop before another scoring call, preserve a complete population, and retain the best candidate even after rejection or replacement (Tasks 1–3).
3. Genetic reordering and partial-generation fill must carry each retained individual's own velocity and acoustics. Fresh offspring must get fresh state even if their mask equals a parent's (Tasks 2–3).
4. The inertia horizon must count reachable IBA sweeps after accounting for IGA's budget share, including a partial last cycle (Task 3).
5. Hybrid-only configs, degenerate Logistic sequences, saved phase histories, and visualization with optimizers disabled must have explicit behavior (Tasks 3–5).

## Scheduling and state

### One shared population

The initial comparison uses population 72 and uniform initialization. For each individual, draw a Bernoulli mask, repair it, and evaluate it before drawing the next mask. This preserves the existing seeded initialization order.

Each outer cycle performs the following:

```text
IBA updates the current population in bat-index order
record the IBA checkpoint
IGA generates the next population from those updated masks and saved scores
reconcile bat state using genetic survivor provenance
record the IGA checkpoint
```

Each phase checks remaining evaluations before processing another candidate. IGA freezes its selection probabilities and parent-based rates from the population passed into that phase. IBA retains its sequential archive updates and mean loudness frozen at the start of its sweep. Phase functions return their updated population state directly.

### Bat state after IGA

Genetic output carries a `source_indices` tuple. An elite or partial-generation survivor contains its index in the input population. Every newly evaluated offspring has `None`, including an offspring whose repaired mask happens to equal an existing mask.

| Output individual | Velocity | Loudness | Pulse rate | Score |
| --- | --- | --- | --- | --- |
| Retained input member | Copy from its source index | Copy from its source index | Copy from its source index | Retain its saved score |
| Evaluated offspring | Zeros | Configured IBA initial loudness | Zero | Its newly evaluated score |

Use independent array storage after reconciliation. Keep the best-evaluated mask and score in the evaluator so the archive survives population replacement. Allocate bat state when the IBA phase is enabled. Acoustic updates use the run's one-based IBA sweep index.

### Budget and inertia horizon

Let `P` be population size and `E` the IGA elite count. A complete enabled IBA phase spends `P` evaluations and a complete enabled IGA phase spends `P-E`.

```text
cycle_cost = (P if iba_enabled else 0) + (P-E if iga_enabled else 0)
remaining_after_initialization = max_evaluations - P
reachable_cycles = min(max_generations,
                       ceil(remaining_after_initialization / cycle_cost))
```

Use integer arithmetic for the ceiling. When IBA is enabled, `reachable_cycles` is its inertia horizon because IBA runs first in every started cycle. With IGA disabled this becomes the existing standalone IBA horizon. Both phases disabled is a validation error.

For the proposed `P=72, E=2, B=10_000`, full cycles cost 142. After initialization, 69 full cycles reach 9,870 evaluations. The final IBA sweep reaches 9,942 and the partial IGA generation finishes at 10,000. There are 70 IBA sweeps, and its final sweep uses the configured minimum inertia. Phase counts are 72 initialization, 5,040 IBA, and 4,888 IGA evaluations.

Initialization-only runs record one checkpoint. Record another checkpoint only after a phase consumes evaluations. Keep `ProgressRecord` and schema v1. Hybrid history adds numeric `phase` codes 0 for initialization, 1 for IBA, and 2 for IGA, plus numeric `cycle`. Store the code mapping and total initialization/IBA/IGA evaluation counts in metadata. Common best fields describe the archive, while mean cost and valid count describe the accepted/current population.

## Starting configuration

Create `configs/hybrid_comparison.toml` using the existing common data, objective, preprocessing, and visualization settings. Set `algorithms = ["iga", "iba", "hybrid"]`, population 72, generation ceiling 500, evaluation cap 10,000, dataset seed 42, optimizer seeds 0–4, and default output `../results/hybrid_comparison`.

- Copy the `[iga]` coefficients from `configs/iga_tuned.toml`, with tournament size 7, two-point crossover at 1, two elites, and adaptive mutation with base probability `3/52` and floor/at-mean ratios 0.75.
- Copy the `[iba]` coefficients from `configs/iba_tuned.toml`, including frequency 0.1–1, velocity limit 10, loudness 0.7, pulse maximum 0.35, alpha 0.8, gamma 0.5, inertia 1–0.25, and mutation `2/52`.
- Each standalone comparison uses the same population 72 and phase coefficients as the hybrid. These are starting coefficients taken from the individual tuning studies.

```toml
[hybrid]
schedule = "iba_then_iga"
initialization = "uniform"       # alternative: "logistic"
state_policy = "retain_survivors_reset_new"
iba_enabled = true
iga_enabled = true
```

A hybrid-only experiment has `algorithms = ["hybrid"]` and supplies `[iga]`, `[iba]`, and `[hybrid]`. Phase sections also supply the standalone parameter definitions. Validate all supplied sections, including disabled phases. Require actual Boolean switches and the stated schedule and state policy.

`resolved_settings(..., algorithm="hybrid")` returns common search/objective values at the top level, the hybrid controls, and fully resolved `iga` and `iba` dictionaries built from those same common values. Result metadata therefore still exposes top-level population size and evaluation cap. Effective config and metadata record both phase parameter sets and numeric mutation rates.

## Logistic initialization

Implement Logistic initialization as a separate switch and compare it with the uniform hybrid after the shared-population loop works.

Draw one coordinate seed per bit using the run RNG, requiring `0 < x < 1` and `x != 0.5`. The first mask thresholds these seeds at `x >= 0.5`. Subsequent masks update each coordinate using `x = 4*x*(1-x)` before thresholding. Use zero burn-in.

For each coordinate, detect a repeated floating-point value or a value in `{0, 0.5, 1}`. Resample that coordinate and start its observed-value set again. Bound resampling at 32 attempts per requested coordinate value and raise a contextual `ValueError` if attempts are exhausted. Repair and evaluate each yielded mask using the shared evaluator before advancing to the next mask.

Accept duplicate binary masks and count each evaluation. Record the initialization method, run seed, and number of distinct repaired initial masks. A known coordinate example is `0.2 -> 0.64 -> 0.9216`, giving bits `0,1,1`. Uniform initialization stays the primary comparison so the phase experiments have matching initial populations.

## File map and interfaces

| File | Additions |
| --- | --- |
| `src/iga_iba/algorithms/base.py` | Internal `Population` and `SearchContext`, counted evaluation and copied best archive |
| `src/iga_iba/algorithms/ga.py` | One-generation `genetic_step` and survivor provenance |
| `src/iga_iba/algorithms/ba.py` | `BatState`, initial bat-state construction, and one-sweep `bat_step` |
| `src/iga_iba/algorithms/iba.py` | Reusable `_operator_callbacks` binding existing inertia and mutation |
| `src/iga_iba/algorithms/hybrid.py` | Alternation, bat-state reconciliation, Logistic masks, and hybrid result |
| `src/iga_iba/config.py`, `experiments.py` | Hybrid validation, resolution, registration, and effective settings |
| `tests/test_search_state.py`, `tests/test_hybrid.py`, existing optimizer/config/CLI tests | Evaluator, handoff, compatibility, budget, and artifact checks |
| `configs/hybrid_comparison.toml`, `README.md`, `docs/architecture.md`, `docs/archive/hybrid_implementation_progress.md` | Runnable comparison, usage, and evidence |

Define these internal contracts before extracting the loops:

- Define `Mask = NDArray[np.bool_]` in `base.py` and import it in `ga.py`, retaining its existing import location for callers. `Population` has `masks: list[Mask]` and `scores: list[ObjectiveScore]` at matching indices.
- `SearchContext(data, cfg, rng)` owns the input, shared settings, local RNG, start time, evaluation count, copied best mask and score, and history. Its `evaluate(mask) -> tuple[Mask, ObjectiveScore]` repairs and scores once. `remaining` reports unused evaluations. `checkpoint(population, *, phase: int | None = None, cycle: int | None = None) -> None` records the existing summary plus requested hybrid fields.
- `GeneticStepResult` has `population: Population` and `source_indices: tuple[int | None, ...]`.
- `genetic_step(population, context, *, elite_count: int, prepare_mating: PrepareMating) -> GeneticStepResult` lives in `ga.py` and reuses the current mating factory contract.
- `BatState` in `ba.py` contains velocity `(P,D)`, loudness `(P,)`, and pulse-rate `(P,)` arrays. `make_bat_state(P, D, *, loudness_initial: float) -> BatState` initializes them.
- `bat_step(population, bat_state, context, *, cfg, sweep: int, total_sweeps: int, inertia_for_sweep=None, mutate_proposal=None) -> None` updates the supplied population and bat state. Callback signatures stay as in the existing BA loop.
- `_operator_callbacks(cfg)` in `iba.py` returns the existing inertia/mutation callbacks for both standalone IBA and the hybrid.
- `reconcile_bat_state(previous: BatState, source_indices: tuple[int | None, ...], *, loudness_initial: float) -> BatState` and `logistic_masks(P: int, D: int, rng) -> Iterator[Mask]` live in `hybrid.py`.

## Implementation tasks

### Task 1. Share population, evaluation, and archive state

- [x] Capture pre-change GA/BA/IGA/IBA runs at population 8, budget 19, and optimizer seeds 0–2, omitting timing. Include tuned IGA with its tournament size 7 and two elites. Save masks, histories, score components, and explicit all-invalid failures.
- [x] Add failing `test_search_state.py` cases for exactly one scoring call per evaluation, counting duplicates and invalid candidates, repair without input mutation, a copied archive, and refusal to score when the budget is exhausted.
- [x] Implement the two internal state types in `base.py` and replace the duplicated local evaluator/archive/checkpoint closures in the genetic and bat loops. Move scoring/repair instrumentation in existing tests to this shared evaluation module. Run the state and existing optimizer suites, then require exact numerical agreement with every captured case.

### Task 2. Extract generation and sweep operations

- [x] Add failing phase tests showing a genetic generation consumes at most `P-E` scores and a bat sweep at most `P`. Assert the genetic result's source indices for elites, new children, and partial-generation fill. Keep existing stable tie order and partial-fill behavior.
- [x] Implement `genetic_step`, `BatState`, `make_bat_state`, `bat_step`, and IBA's `_operator_callbacks`. Update the standalone loops to call them. Each phase checks the shared remaining budget and processes its admitted candidates in the existing order.
- [x] Run the full optimizer suites and the Task 1 snapshots. Require exact masks, costs, numerical histories, and failure behavior. Existing metadata and standalone checkpoint fields must still validate through the saved-result reader.

### Task 3. Implement uniform hybrid and state handoff

- [x] Add failing tests for hybrid settings, including a hybrid-only config, missing phase sections, invalid inactive settings, non-Boolean switches, and both phases disabled. Add controlled handoff tests with distinguishable bat arrays and source indices `(2,None,0,None)`, requiring the correct retained state, reset rows, saved scores, and independent arrays.
- [x] Test the actual orchestration with `P=6, E=2`. Budgets `6,7,12,13,16,17` must give checkpoints `[6]`, `[6,7]`, `[6,12]`, `[6,12,13]`, `[6,12,16]`, and `[6,12,16,17]`. At budget 17 the IBA schedule sees `(1,2)` and `(2,2)`. Assert IGA receives the post-IBA population and the next IBA phase receives the genetic result and reconciled state.
- [x] Implement `validate_hybrid_settings`, nested resolution, the state policy, and `HybridIGAIBA.optimize(data, seed=...) -> OptimizationResult`. Save algorithm `hybrid`, variant `alternating_iba_iga_v1`, schedule, resolved phase settings, inertia horizon, and phase evaluation totals. Keep the archive after rejected bat proposals and genetic replacement.
- [x] Verify a uniform hybrid with only IBA enabled matches standalone IBA. Repeat with only IGA enabled and standalone IGA. Compare selected masks, score components, evaluation checkpoints, and common numerical history fields, excluding the hybrid's phase/cycle annotations. Test deterministic reruns, input immutability, invalid-population recovery, permanent invalidity, and generation-limited termination.

### Task 4. Connect artifacts and shared reports

- [x] Add failing runner/CLI tests for hybrid-only and `["iga","iba","hybrid"]` with two seeds. Require six unique run IDs, one dataset/objective identity, complete nested settings, correct phase counters summing to evaluations, per-run failure isolation, and numerical independence from algorithm execution order.
- [x] Register hybrid, create the comparison TOML, and save resolved phase settings in effective config. Existing schema-v1 readers support nested metadata and numeric history fields. Add a round-trip test for phase annotations and enforce phase totals for the new hybrid variant while keeping existing artifact requirements. Add `src/iga_iba/results.py` and `tests/test_results.py` to this task's files for that conditional validation.
- [x] Run `python -m pytest -q`, `python -m ruff check src tests scripts`, and `python -m compileall -q src`. Execute the comparison commands below. Require 15 successes at 10,000 evaluations each, 15 heatmaps and three aggregate figures, and a self-contained HTML report. Regenerate it with all three optimizers disabled and inspect it offline.

### Task 5. Add Logistic initialization and compare mechanisms

- [x] Write failing tests for the known Logistic sequence, reproducible seeds, valid coordinate resampling, a repeating coordinate, exhausted resampling attempts, and accepted duplicate binary masks. Implement `logistic_masks`, connect the initialization switch, and retain the evaluator's repair/evaluation order.
- [x] Rerun the full tests and uniform snapshots. Execute the Logistic hybrid on the same data and seeds as its uniform counterpart, using a separate output directory and saved config.
- [x] Record per-seed cost, cell-Jaccard, convergence at common evaluation counts, and runtime for standalone IGA, standalone IBA, uniform hybrid, and Logistic hybrid. Use dataset seeds 42 and 123 with optimizer seeds 0–4 and 10,000 evaluations per run. Record initialization uniqueness and actual IBA/IGA evaluation allocations. Use an absolute cost tolerance of `1e-12` for paired win/tie/loss counts.
- [x] If a large gap appears, measure duplicate candidate evaluations and progress by phase on selected seed pairs. Attribute initialization and scheduling changes using their paired comparisons. Document results in the execution ledger and run one final independent code review.

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_comparison.toml --output results/hybrid_demo
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/hybrid_demo
```
