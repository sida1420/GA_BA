# Improved Genetic Algorithm Implementation Plan

> **For agentic workers:** Use superpowers:executing-plans to implement this plan task by task. Record verification at each checkpoint. The current workspace has no Git history; use the execution ledger for checkpoints unless a Git repository is available at execution time.

**Goal:** Add a standalone IGA that shows what adaptive crossover and mutation change relative to the existing GA, with the same objective, evaluation budget, and shared visual report.

**Architecture:** Share the current GA search loop and keep IGA's operator choices in `algorithms/iga.py`. First enable adaptive rates with the existing tournament selection and one-point crossover; then expose roulette selection and two-point crossover as independent options. The experiment runner and report use the existing result format.

**Tech stack:** Python 3.11+, NumPy, TOML, pytest, Ruff, and the existing artifact/plot/report modules. No new dependencies.

**Spec:** [Implementation overview, §5.4](implementation_overview.md#54-improved-ga), [architecture](../architecture.md), and the project decisions below. [Wu, Wang, and Wang (2025), Eqs. (10)–(11) and Fig. 7](https://www.nature.com/articles/s41598-025-18326-x) motivate fitness-dependent rates and the optional operators. Normalized utility, positive rate floors at the default settings, parent-based mutation rates, and roulette weights below are project choices. Name the variant `adaptive_ga_v1`; do not present it as an exact reproduction.

**Status:** Implemented and verified. See the [execution ledger](iga_implementation_progress.md) for test evidence, the five-seed comparison, and review.

## Global constraints

- Preserve the existing GA/BA commands, settings, seeded numerical results, `src/` and `docs/` layout, public optimizer interface, and schema-v1 artifacts. Keep the root GA-only and current GA/BA configs intact.
- Share the Boolean gene/condition mask, uniform Bernoulli initialization, minimum-size repair, `pearson_size_v1` objective, one elite, and one returned best feasible bicluster. No target optimum, planted truth, or new objective term in the optimizer.
- Use the existing local NumPy RNG and count exactly one score per repaired initial mask and per admitted child, including duplicates and invalid candidates. Parents, retained members, and elites reuse saved scores.
- Keep IBA, hybrid handoff, and changes to initialization, objectives, and datasets outside this plan.

## Decisions before coding

### Adaptive rates

At the beginning of each generation, compute utilities from the **current** population's saved costs. Lower cost is better, but higher utility is better. Among valid costs, let `best = min(costs)` and `worst = max(costs)`. For each valid candidate use `u = (worst - cost) / (worst - best)`. Exact ties across all valid candidates get `u = 1`; invalid candidates (`cost is None`) get no utility. Compute `u_mean` over valid candidates only, or use `None` if all are invalid. Keep these values fixed until the next generation. This normalization keeps even very large finite costs out of the mean calculation.

Use these endpoints, derived from the configured GA-style base rates. `D` is the number of genes plus conditions; `auto` gives `1/D`.

| Rate | Best utility `u=1` | At mean | Below mean, invalid, or no spread |
| --- | ---: | ---: | ---: |
| Crossover (`base=0.8` by default) | `0.5 × base` = `0.4` | `k1 = 0.875 × base` = `0.7` | `k2 = base` = `0.8` |
| Per-bit mutation (`base=1/D` by default) | `0.25 × base` | `k3 = 0.75 × base` | `k4 = base` |

For a valid utility at or above the mean and `u_mean < 1`, interpolate `floor + (at_mean - floor) * (1 - u) / (1 - u_mean)`. Clamp the interpolation fraction to `[0,1]` for rounding. Use the base rate if the utility is below the mean or absent, or if the mean is absent or equals `1`. For each disabled adaptive switch, use the corresponding fixed base rate. The floors and knee ratios are part of the named variant; changing them later calls for recording a new variant or explicit effective settings.

For crossover, use the **better valid parent** of the pair; if both are invalid, use the base rate. For mutation, use the first parent's utility for the first child and the second parent's utility for the second child, even if they crossed. This is a deliberate proxy: scoring the crossed child first would add an objective call and change the comparison budget. Mutation itself remains independent bit flips over both segments, followed by the same repair as GA.

Example: saved costs `[2, 4, 6, None]` give utilities `[1, 0.5, 0, None]` and mean `0.5`. Parents with costs `2` and `4` cross at `0.4`; their children mutate at `0.25/D` and `0.75/D` per bit. If all valid costs are equal, the fixed base rates apply.

### Optional operators

- `selection = "roulette"`: draw one parent index per call from weights `1 + u` for valid entries and `0` for invalid entries. Normalize by total weight. A worst valid candidate still has a chance; equal valid costs select uniformly among valid entries. If all entries are invalid, draw uniformly from the entire population so search can recover. Draw twice independently; self-mating is allowed, as with two independent tournament calls.
- `crossover = "two_point"`: after passing the crossover probability gate, sample two distinct cuts uniformly without replacement from `1..D-1`, sort them, and exchange the slice `[left:right]` at identical offsets in copies of the parents. This preserves gene/condition positions even when the slice crosses the boundary. When the gate fails return untouched copies. The optimizer's `D >= 4`; reject direct helper inputs with `D < 3` or mismatched, non-Boolean, or non-vector masks.

### Configuration and comparison

Add `configs/ga_iga_comparison.toml` by copying the common settings from `configs/ga_ba_baseline.toml`. Use `name = "ga_iga_comparison"`, `algorithms = ["ga", "iga"]`, output `"../results/ga_iga_comparison"`, and omit `[ba]`. Preserve the `[ga]` section. Add:

```toml
[iga]
selection = "tournament"          # alternative: "roulette"
tournament_size = 3
crossover = "one_point"          # alternative: "two_point"
crossover_probability = 0.8      # fixed rate or adaptive upper rate
mutation = "bit_flip"
mutation_probability = "auto"    # fixed rate or adaptive upper rate
elite_count = 1
adaptive_crossover = true
adaptive_mutation = true
```

Only algorithms listed in `[experiment]` run. Each active optimizer needs its own section; IGA-only needs no `[ga]`. Validate provided sections even when inactive. In direct `IGA(config)` settings, use the same resolved common/GA numeric keys as `GA(config)`, plus `selection`, `crossover`, `adaptive_crossover`, and `adaptive_mutation`. Validate `mutation = "bit_flip"` at TOML load; it is not a resolved key, just as for GA. Require actual Boolean switches, valid operator names, one elite, and finite base rates in `[0,1]`; validate `tournament_size` even in roulette mode so switching back works without another change. Resolve `auto` as for GA and record numeric rates in the result settings and effective config, even for a supplied inactive section.

The full comparison uses dataset seed `42`, optimizer seeds `[0,1,2,3,4]`, population `50`, evaluation cap `10_000`, and generation ceiling `500`. Each method starts from the same masks for a matching seed and uses `49` new evaluations per full generation, so both reach the cap. Use one report for GA vs adaptive-only IGA. For the later operator ablations, run separate directories with identical settings except for one operator switch at a time, then optionally both; compare the same IGA seeds across their saved summaries. Keep the switches in provenance rather than giving one algorithm/seed multiple entries in the same manifest.

## File map

| Files | Responsibility |
| --- | --- |
| `src/iga_iba/algorithms/ga.py`, `src/iga_iba/algorithms/iga.py` | Shared search loop; existing GA mating and IGA utilities, rates, and operators |
| `src/iga_iba/config.py`, `configs/ga_iga_comparison.toml` | IGA validation, resolution, and runnable comparison |
| `src/iga_iba/experiments.py`, `src/iga_iba/algorithms/__init__.py` | Register `iga` and update optimizer package description; keep existing exports |
| `tests/test_ga.py`, `tests/test_iga.py`, `tests/test_config.py`, `tests/test_experiments.py`, `tests/test_cli.py` | Parity, operator, budget, config, and saved-report tests |
| `README.md`, `docs/architecture.md`, `docs/archive/iga_implementation_progress.md` | Document method, switches, reuse, and verification at execution time |

## Review focus

1. Fixed-mode IGA and the refactored GA must match pre-change GA for the same seed even when the last generation is partial (Task 1).
2. Ties, all-invalid costs, and large finite costs must produce bounded rates without warnings or hidden objective calls (Tasks 2 and 3).
3. An IGA-only config must work without a GA section; invalid inactive settings and non-Boolean switches must fail at validation (Task 2).
4. Roulette must be able to select from an all-invalid population, and crossing the gene/condition boundary must preserve bit positions and parent arrays (Task 4).
5. A mixed report must use real IGA artifacts, retain existing identities, and re-render from disk with optimizers disabled (Task 5).

## Implementation tasks

### Task 1: Extract the shared genetic search loop

**Files:** `algorithms/ga.py`, `tests/test_ga.py`.

**Produces:** In `ga.py`, private `_run_genetic_search(data: ExpressionData, *, seed: int, cfg: Mapping[str, object], algorithm: str, prepare_mating: PrepareMating, variant: str | None = None) -> OptimizationResult`. `Mask` is `NDArray[np.bool_]`. `PrepareMating` takes `(Sequence[Mask], Sequence[float | None], np.random.Generator)` and returns a no-argument callable yielding `((child_a, child_b), (mutation_rate_a, mutation_rate_b))` per call. The caller binds validated settings in the factory. The shared loop performs bit flips only for children it admits.

- [x] Before editing, capture a numerical snapshot from the existing GA on synthetic seed `42`, optimizer seeds `0..2`, population `6`, `max_generations=5`, `max_evaluations=13`. Save masks, best score components, `(evaluation count, scores)` history and stop reason, omitting times. Expect checkpoints `[6,11,13]`.
- [x] Extract the existing search loop around the mating factory. GA's factory performs the same two tournament draws followed by the same one-point crossover call and returns two fixed mutation rates. Preserve rank/tie order, elite, partial-generation carryover, repair, archive, and RNG call order. Keep existing GA metadata; add `variant` only when supplied. Leave BA untouched.
- [x] Run `python -m pytest tests/test_ga.py -q` and rerun the snapshot command; require exact numerical agreement for all three seeds. Record the checkpoint and retain the snapshot for Task 3.

### Task 2: Add IGA config and adaptive-rate helpers

**Files:** `config.py`, `algorithms/iga.py`, `configs/ga_iga_comparison.toml`, `tests/test_config.py`, `tests/test_iga.py`.

**Produces:** `validate_iga_settings(config: Mapping[str, object], shape: tuple[int, int] | None = None) -> dict[str, object]`; `resolved_settings(config, shape=None, *, algorithm="iga")` on an IGA call while the existing default remains `"ga"`; `population_utilities(costs: Sequence[float | None]) -> tuple[tuple[float | None, ...], float | None]`; `adaptive_rate(utility: float | None, *, mean_utility: float | None, floor: float, at_mean: float, below_mean: float) -> float`.

- [x] Add failing config tests for mixed GA/IGA and IGA-only with no `[ga]`; assert `auto == 1/52` for shape `(40,12)`, independent sections, and no BA-only keys. Reject missing or misspelled keys, unknown operator names, non-Boolean switches, and invalid inactive sections. Confirm existing GA/BA configs still load.
- [x] Add failing utility/rate tests: `[2,4,6,None]` yields `((1,0.5,0,None),0.5)`; `[1e308,1.7e308]` yields `((1,0),0.5)` without overflow; tied valid values produce mean `1`; all-invalid gives `None` mean. For crossover endpoints `0.4/0.7/0.8`, assert rates at `u=1,0.75,0.5,0,None` with mean `0.5` are approximately `[0.4,0.55,0.7,0.8,0.8]`; tied and all-invalid populations use `0.8`. Include the equivalent per-bit mutation example.
- [x] Run `python -m pytest tests/test_config.py tests/test_iga.py -q`; new IGA cases must fail before implementation. Add `[iga]` validation, helpers, and comparison config as specified above. Reuse common and GA-style numeric validation; do not silently coerce TOML strings or integers to switches. Run the same command and require a pass.

### Task 3: Make the adaptive-only IGA executable

**Files:** `algorithms/iga.py`, `tests/test_iga.py`.

**Consumes:** Task 1's shared loop and Task 2's resolved settings and rate helpers. **Produces:** `IGA(config).optimize(data: ExpressionData, *, seed: int) -> OptimizationResult`, metadata `algorithm="iga"`, `variant="adaptive_ga_v1"` and resolved settings.

- [x] Add tests before wiring the optimizer: both switches off with tournament/one-point must reproduce Task 1's GA masks, best components and history at checkpoints `[6,11,13]`. At cap `6`, GA and adaptive IGA must have identical initial checkpoints and best masks. Adaptive IGA must reproduce itself for a fixed seed, leave data unchanged, honor `max_generations` and a mid-generation cap, and give the existing explicit no-valid-bicluster error on all-constant profiles.
- [x] Add a controlled mating test with parent costs `2` and `4` in the worked population above. Check the crossover rate and the two distinct per-child mutation rates. With population `6` and cap `12`, instrument scoring and mutation during a run: require exactly `12` scoring calls and `6` mutation calls, including one child from the final pair. Test the two adaptive flags independently so disabling one rate leaves the other adaptive.
- [x] Run `python -m pytest tests/test_iga.py tests/test_ga.py -q`; optimizer tests must fail against the stub. Implement `IGA.optimize` using the mating factory, existing tournament/crossover calls, and per-generation utilities only when needed. For cap/generation behavior reuse the GA loop without a second evaluator. Run the same tests again; require pass and finite, nonincreasing best-cost history whenever a feasible archive exists.

### Task 4: Implement and isolate the optional operators

**Files:** `algorithms/iga.py`, `tests/test_iga.py`.

**Produces:** `roulette_select(utilities: Sequence[float | None], rng: np.random.Generator) -> int`; `two_point_crossover(a: Mask, b: Mask, rng: np.random.Generator, *, probability: float) -> tuple[Mask, Mask]`. Retain tournament and one-point as the runnable comparison defaults.

- [x] Write failing tests that capture the roulette weights for `[1,0.5,0,None]` and assert probabilities `[4/9,1/3,2/9,0]`; check uniform probabilities over valid ties and whole-population fallback when all are invalid. Reject an empty roulette input with `ValueError`. Use known cuts `(2,5)` on length-8 masks with a gene/condition boundary at `4` to check the exact exchanged slice, positions on either side, and independence of output copies. Check probability zero and reject the invalid masks described above.
- [x] Run `python -m pytest tests/test_iga.py -q`; confirm optional-operator tests fail first. Implement the helpers and dispatch inside IGA's mating factory. Exercise each switch alone and both together in seeded runs; verify exact budget and reproducibility. Rerun the tests and require a pass.

### Task 5: Run and visualize GA vs IGA

**Files:** `experiments.py`, `algorithms/__init__.py`, `tests/test_experiments.py`, `tests/test_cli.py`, `README.md`, `docs/architecture.md`, `docs/archive/iga_implementation_progress.md`. Existing `results.py`, `plots.py`, and `report.py` already accept `iga`; the shared plot palette assigns it green (`#16a34a`).

- [x] Add integration tests first. A two-seed GA/IGA run must save four unique run IDs (`ga_seed_0`, `ga_seed_1`, `iga_seed_0`, `iga_seed_1`), one fingerprint/objective, numeric effective IGA mutation rate, and the real IGA variant/settings after loading from disk. Verify IGA-only dispatch and that changing algorithm order leaves masks and numerical history unchanged. Require failures before registry support.
- [x] Register `"iga": IGA` and resolve effective IGA mutation rates the same way as GA. Keep the current artifact schema, per-run failure path, and output-directory protection.
- [x] In the same small mixed test fixture, assert the report has four run heatmaps, three aggregate charts, four selected-ID sections, both algorithms, and embedded images. Regenerate it in a fresh process with both optimizers' `optimize` methods disabled. Run `python -m pytest tests/test_experiments.py tests/test_cli.py -q`; require a pass. Verify pre-existing GA-only and GA/BA artifacts still load; update the usage and architecture docs.
- [x] Run the verification and demo commands below. Require 10 successful runs, exactly `10_000` evaluations per run, and compatible fingerprints/objective metadata. Inspect the offline report and record per-seed costs, cell-Jaccard, evaluation counts, and optimization times. Summarize paired seed differences and medians on the synthetic example. Keep FMI/ARI/SC/DBI unavailable under the existing single-bicluster protocol. Lower objective cost and higher planted-block recovery are separate outcomes; neither is a requirement for IGA to pass implementation checks.

```powershell
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m ruff check src tests
.\.venv\Scripts\python.exe -m compileall -q src
.\.venv\Scripts\python.exe -m iga_iba run --config configs/ga_iga_comparison.toml --output results/ga_iga_demo
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/ga_iga_demo
```

Use a fresh output directory if `results/ga_iga_demo` already exists. Record test evidence, parity, and the demo report path in the execution ledger before starting IBA.
