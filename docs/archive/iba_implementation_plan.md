# Improved Bat Algorithm Implementation Plan

> **For agentic workers** Use superpowers:executing-plans to implement each task and record its checks. Use the execution ledger for checkpoints in the current workspace.

**Goal** Implement standalone IBA and measure the separate and combined effects of decreasing inertia and extra bit mutation against the existing binary BA.

**Architecture** Share BA's counted search loop, feasibility checks, acceptance, and best-evaluated archive. Give IBA two independent controls for inertia and extra mutation. Register it in the existing experiment runner and reuse the shared result schema and report.

**Tech stack** Python 3.11+, NumPy, TOML, pytest, Ruff, and the existing report stack.

**Spec** The decisions below build on the [implementation overview, §5.3](implementation_overview.md#53-improved-ba) and the [BA baseline plan](ba_implementation_plan.md). Dynamic inertia and extra mutation come from the method described by Wu, Wang, and Wang. The bounded schedule, proposal order, and mutation rate below define the project variant `binary_v_atan_iba_v1`. Logistic initialization belongs to the later hybrid experiment. [Wu et al., Eqs. (1)–(4) and (12)](https://www.nature.com/articles/s41598-025-18326-x)

**Status** Implemented and verified. See the [execution ledger](iba_implementation_progress.md) for test results, matched comparisons, and review.

## Global constraints

- Use the same Bernoulli initialization, Boolean gene/condition mask, minimum-size repair, `pearson_size_v1` objective, and local RNG as BA.
- Return the best feasible evaluated mask. Use a single objective call for each repaired initial candidate and each final proposal, including duplicates and invalid masks.
- Keep the BA baseline, existing configs and artifacts, and schema-v1 readers compatible. With both IBA changes off, BA and IBA must agree exactly on the masks, numerical histories, and evaluation counts for the same seed.
- Compare algorithms with the same data, objective settings, seeds, population size, and evaluation cap. The shared report compares convergence by objective evaluations. Record cell-Jaccard separately from objective cost.

## Review focus

1. Fixed inertia and zero mutation must preserve the random draw order, including partial sweeps and invalid initialization (Tasks 1 and 3).
2. The schedule must reach its configured bounds over the sweeps that can actually run, including a partial last sweep and a one-sweep run (Task 2).
3. Mutation must apply to the selected proposal before repair and must preserve one evaluation per bat update. Disabled mutation must consume zero random draws (Task 3).
4. Rejection must preserve accepted position, score, and acoustics. Updated velocity and the best-evaluated archive can still change (Tasks 1 and 3).
5. IBA-only and mixed configs must validate and render real artifacts. Replotting must work with both optimizers disabled (Tasks 2 and 4).

## Algorithm decisions

### Decreasing inertia

Let `P` be population size, `B` the evaluation cap, and `T` the number of sweeps the run can start. Initialization spends `P` evaluations, so `T = min(max_generations, ceil((B - P) / P))`. Compute the ceiling using integer arithmetic. Count a partial final sweep in `T`. Sweep index `s` is one-based.

For `T >= 2`, set `u = (s - 1) / (T - 1)` and use:

```text
weight = inertia_max - (inertia_max - inertia_min) * atan(4 * u) / atan(4)
new_velocity = clip(weight * old_velocity + (float(mask) - float(best)) * frequency,
                    -velocity_limit, velocity_limit)
```

Use the configured endpoints exactly on the first and last sweep. A single sweep uses `inertia_max`. An initialization-only run has no inertia call. The divisor `atan(4)` makes the schedule reach the named minimum. The same weight applies to all bats in a sweep. In `fixed` mode the weight is exactly 1, which is the BA update. The BA V-shaped transfer still turns velocity magnitude into per-bit flip probabilities.

For `inertia_max = 0.9` and `inertia_min = 0.4`, a three-sweep run uses 0.9, approximately 0.4824, and 0.4. The frequency term uses the same sign and order as BA. For one coordinate with old velocity 2, weight 0.4, current bit 1, best bit 0, and frequency 0.5, the unclipped update is 1.3.

### Extra bit mutation

In each bat update, compute and save the global velocity and candidate. Apply BA's pulse gate to decide whether a sparse flip around the archive replaces that candidate, using the mean loudness frozen at the start of the sweep. Apply extra mutation to the resulting proposal, then repair and score it exactly once. Mutation toggles each bit independently with probability `mutation_probability`. Both gene and condition bits can change. At the starting rate `1/D`, where `D` is mask length, the expected number of extra flips is one before repair. Probability zero skips the mutation call and its random draws.

The archive considers every feasible scored proposal. The bat adopts the proposal only if it passes BA's improvement and loudness gate. The updated velocity persists on rejection, while the bat keeps its previous mask, score, loudness, and pulse rate. Local replacement and mutation do not recalculate velocity. The next bat can use an archive update from a rejected proposal, as in BA.

### Configuration

Add `configs/ba_iba_comparison.toml` based on `configs/ga_ba_baseline.toml`. Set `algorithms = ["ba", "iba"]`, remove `[ga]`, and use `../results/ba_iba_comparison` as the output. Keep the same BA section, dataset seed 42, optimizer seeds 0–4, population 50, generation ceiling 500, and evaluation cap 10,000. The `[iba]` section contains its own copy of the nine BA settings plus:

```toml
inertia_schedule = "arctan_decay"  # "fixed" uses BA's weight of 1
inertia_max = 0.9
inertia_min = 0.4
mutation_probability = "auto"   # 1 / (genes + conditions), or a number in [0, 1]
```

Require these keys whenever an `[iba]` section is supplied. Validate it even when IBA is disabled. Require finite numeric bounds with `0 <= inertia_min <= inertia_max <= 1`. Reject Boolean numerics, invalid probabilities and unknown schedules. Resolve `"auto"` to `1/D` with a dataset shape and use the existing shape-free probability placeholder `0.5` during TOML validation. Store the numeric probability and inertia settings in effective configuration and result metadata. An IBA-only run requires only `[iba]` among algorithm sections.

## File map

| Files | Responsibility |
| --- | --- |
| `src/iga_iba/algorithms/ba.py` | Shared bat search, existing proposal and acceptance functions |
| `src/iga_iba/algorithms/iba.py` | Inertia schedule and IBA policy for mutation and the shared loop |
| `src/iga_iba/config.py`, `configs/ba_iba_comparison.toml` | Validate and resolve IBA options, provide a matched comparison |
| `src/iga_iba/experiments.py`, `src/iga_iba/algorithms/__init__.py` | Register IBA and document the working optimizer |
| `tests/test_ba.py`, `tests/test_iba.py`, `tests/test_config.py`, `tests/test_experiments.py`, `tests/test_cli.py` | Compatibility, operator, budget, config, and report checks |
| `README.md`, `docs/architecture.md`, `docs/archive/iba_implementation_progress.md` | Usage, architecture, and execution evidence |

## Implementation tasks

### Task 1. Extract the shared bat search

**Produces** `_run_bat_search(data: ExpressionData, *, seed: int, cfg: Mapping[str, object], algorithm: str, variant: str, inertia_for_sweep: Callable[[int, int], float] | None = None, mutate_proposal: Callable[[NDArray[np.bool_], np.random.Generator], NDArray[np.bool_]] | None = None) -> OptimizationResult` in `algorithms/ba.py`. Callbacks receive a one-based sweep and its horizon, or a selected proposal and the run RNG, respectively.

- [x] Capture existing BA output for synthetic dataset seed 42 and optimizer seeds 0–2 with `P=6`, `max_generations=5`, and `B=13`. Save selected masks, best objective components, `(evaluations, scores)` history, and stop reason. Checkpoints must be `[6,12,13]`.
- [x] Extract the BA loop into the shared function. Leave BA's public `optimize` entry point as its validator and caller. Compute weight once per sweep and pass the scaled previous velocity to the existing `propose_global` helper. Use the existing velocity directly when weight is 1. Invoke mutation only when the callback is present. Keep the existing BA metadata and checkpoint fields.
- [x] Run `python -m pytest tests/test_ba.py -q` and regenerate the three snapshots. Require exact numerical agreement, including the final partial sweep. Record the results in the execution ledger.

### Task 2. Add schedule and settings validation

**Produces** `inertia_weight(sweep: int, total_sweeps: int, *, inertia_max: float, inertia_min: float) -> float` in `algorithms/iba.py`, and `validate_iba_settings(config: Mapping[str, object], shape: tuple[int, int] | None = None) -> dict[str, object]` in `config.py`. Existing `resolved_settings` gains `algorithm="iba"`.

- [x] Write failing tests for the three-sweep example, exact endpoints, a single sweep, equal bounds, and rejection of invalid sweep indices or bounds. Add config tests for mixed BA/IBA, IBA-only, `"auto" == 1/52` on shape `(40,12)`, and invalid inactive IBA sections. Reject Boolean or nonfinite numeric values and reversed bounds.
- [x] Run `python -m pytest tests/test_config.py tests/test_iba.py -q` and verify the new behavior fails. Implement the schedule and validation, reusing shared BA parameter checks. Create the comparison TOML. Rerun the same tests and require a pass.

### Task 3. Wire IBA and prove operator isolation

**Consumes** The shared loop and settings from Tasks 1–2. **Produces** `IBA(config).optimize(data, seed=...)` with algorithm `iba` and variant `binary_v_atan_iba_v1`.

- [x] Write failing tests for full BA parity with fixed inertia and zero mutation, initialization-only parity at `B=P`, and a partial sweep with `P=6, B=13`. Test that the inertia callback sees `(1,2)` and `(2,2)` with this budget even when `max_generations=500`. Use controlled proposals to check the worked velocity update and verify that probability-1 mutation complements the retained global or replacement local proposal before repair. Assert exact scoring counts and zero extra mutation calls at probability 0.
- [x] Add a controlled rejection case in which a mutated candidate updates the archive without replacing the bat. Verify that the next bat sees the new archive, the previous bat retains its accepted mask and acoustics, and velocity persists. Exercise all-invalid initialization using the BA recovery fixture and a permanently invalid matrix.
- [x] Run `python -m pytest tests/test_ba.py tests/test_iba.py -q` against the stub. Implement IBA by binding the inertia schedule callback and reusing `bit_flip_mutation` from `algorithms/ga.py` when the resolved probability is positive. Rerun the tests and compare the fixed/zero mode to Task 1 snapshots.

### Task 4. Integrate and compare matched runs

**Consumes** Both optimizers, resolved settings, and existing schema-v1 readers and renderer. **Produces** Configured BA/IBA runs and the shared report.

- [x] Write failing runner tests for IBA-only and a two-seed mixed run. Require four distinct run IDs, matching objective and dataset fingerprint, IBA variant and numeric mutation rate after reload, and the same seeded result after reversing algorithm order. Check a failed IBA run still writes its error record and allows other runs to finish.
- [x] Register IBA in the runner and persist its effective settings. Add a CLI check for the mixed report and regenerate it with BA and IBA optimization disabled. The existing palette already defines IBA's color. Run `python -m pytest -q`, `python -m ruff check src tests`, and `python -m compileall -q src`.
- [x] Run the default BA/IBA comparison below and require 10 successful runs at 10,000 evaluations each. Verify the two curves and selected masks in the offline report. Reload the artifacts to validate their objective components.
- [x] Measure the two changes separately on dataset seeds 42 and 123 using optimizer seeds 0–4. For each matrix run BA and the three IBA modes below in separate output directories. Keep all other settings identical. Use the demo's existing rows for seed 42 where applicable. Save the exact TOML used for each mode and compare paired final cost, convergence at the same evaluation counts, and cell-Jaccard. Record the per-seed values and win/tie/loss counts in the execution ledger, with absolute cost differences at or below `1e-12` treated as ties.

| Mode | Inertia | Extra mutation |
| --- | --- | --- |
| BA control | Fixed at 1 | 0 |
| IBA inertia only | `arctan_decay` | 0 |
| IBA mutation only | `fixed` | `"auto"` |
| IBA both | `arctan_decay` | `"auto"` |

If a mode shows a large performance gap, use a separate diagnostic run to count distinct repaired masks evaluated, local replacements, and bits flipped by extra mutation before repair. Use these counts to check whether either operator changed how much of the search space was explored. If the results motivate tuning, use separate data and optimizer seeds for selection and validation. The implementation passes when the operator checks, parity, budgets, and report all pass. Final cost is an experimental outcome.

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/ba_iba_comparison.toml --output results/ba_iba_demo
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/ba_iba_demo
```
