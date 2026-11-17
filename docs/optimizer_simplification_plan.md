# IBA, IGA, and Hybrid Simplification Plan

Simplify IBA, IGA, and the hybrid in place over **10 slices**. The code should have fewer moving parts, and a reviewer should be able to follow the usual search path in algorithm order.

## What simpler means

| Optimizer | What a reviewer should be able to follow |
| --- | --- |
| IBA | Which proposal is used, how inertia and mutation change it, when a bat accepts it, and when it improves the best evaluated mask. |
| IGA | How parents are selected, where crossover and mutation happen, which children are evaluated, and how elites survive. |
| Cooperative hybrid | When each population finishes warm-up, which state each block owns, what crosses between them, and when a round advances the stopping rule. |

- **Reduce what the code carries.** Look for unused settings, pass-through helpers, duplicate branches, redundant state, and overlapping modes. Check actual callers before removing them. Measure reduction in the functions, branches, options, or fields the slice touches.
- **Make retained behavior easier to trace.** Keep the operation order and state changes visible. A helper earns its place when it names an algorithm operation or maintains a shared rule, such as a bat sweep, genetic generation, or counted evaluation. Treat a smaller line count as supporting evidence.
- **Keep the system usable.** Preserve the objective, binary encoding, feasible masks, accurate counters, and normal entry points. Keep the shared GA and BA paths working, and keep the hybrid's independent streams, both exchange directions, and independent-search control. Carry changes to configs, callers, and saved-result readers with any retirement that affects them. Retain a way to read and visualize historical results.

## One slice per implementation turn

1. Pick the next numbered slice, read its files and callers, and run its focused checks before editing.
2. Account for every line with a compact review ledger. Each entry gives the original file and range, **keep**, **simplify**, **remove**, or **move**, the reason, and the check that supports it. Group adjacent lines with the same rationale. Record the destination for moved code and the final ranges of new code.
3. Make a cohesive change and run the focused checks again. Add a targeted test where existing checks miss a relevant behavior. Update any dependent callers in the same slice and record their companion changes under the slices that own those files.
4. Close the slice with a reviewable diff and one entry in `docs/optimizer_simplification_progress.md`. Record what was removed, how the remaining path reads, and the test and replay results. If a potential removal would lose useful behavior or obscure the algorithm, record the reason to keep it. The checkout must work at handoff. Begin the next slice in a separate turn.

## Baseline and line coverage

- **Review coverage.** Give every line in the inventory a disposition, including imports, comments, and fallback paths. Follow callers into tests, TOML, and scripts. Add every line of an extra file to the ledger if the project edits it. The scope is the optimizer package and its execution and study paths.
- **Execution coverage.** Track exercised lines and branches. Use entry-point checks or targeted tests for reachable gaps, and identify the invariant or validation that prevents each unreachable case. Report execution coverage separately from the line review. Slice 1 sets up development-only coverage tooling and records the command and any limitations.
- **Baseline snapshot.** Save the current source, including uncommitted optimizer work, with source and input fingerprints, resolved settings, dependencies, and commands under `results/optimizer_simplification/`. Preserve the prior confirmation runs and their archived source. Use a disposable copy when regenerating historical outputs.
- **Comparison set.** Use synthetic matrices 42 and 607, GSE4987, and CDC15 with optimizer seeds 0, 11, 29, 37, and 47. The four arms are standalone component IGA, standalone component IBA, cooperative 10/5, and independent 10/5. The full set contains 80 runs. Reuse saved endpoints only when optimizer source, matrix, and resolved settings match, and any driver changes are shown to preserve the run. Replay from the snapshot if they differ. Keep short replays for GA, BA, and supported legacy schedules. [Development trial manifest](../results/cooperative_hybrid/warmup/development/trials.json)

| Change | Evidence to close the slice |
| --- | --- |
| Equivalent cleanup | Replay matching seeds. Compare selected IDs, objective components, evaluation counts, stop reason, deterministic checkpoints, and exchanges where applicable. |
| Search behavior changes | Rerun affected arms under their own stopping rules and pair outcomes by matrix and seed. Compare final cost, planted cell-Jaccard, and invalid or safety-limited runs against both the preceding slice and the original baseline. Identify which datasets lost quality and which code or option disappeared. A small, explained loss can be accepted. Rework or revert broad regressions or new failures before closing the slice. |

The original independent confirmation applies to its frozen revision. If the simplified code changes the behavior behind that conclusion, rerun the relevant confirmation comparisons under a new source record before applying the claim to the new code.

## Source inventory

These are the original line ranges in the current workspace. Slice 1 records their starting hashes. Each file has one owner, even if another slice needs a small companion edit to keep the checkout working. Record those edits in the ledger. The inventory covers all 23 package modules and the active cooperative study driver.

| Source | Original lines | Slice |
| --- | ---: | ---: |
| `src/iga_iba/kegg.py` | 1–6 | 1 |
| `src/iga_iba/types.py` | 1–63 | 2 |
| `src/iga_iba/data.py` | 1–60 | 2 |
| `src/iga_iba/encoding.py` | 1–73 | 2 |
| `src/iga_iba/objectives.py` | 1–74 | 2 |
| `src/iga_iba/metrics.py` | 1–34 | 2 |
| `src/iga_iba/algorithms/base.py` | 1–212 | 2 |
| `src/iga_iba/algorithms/ba.py` | 1–296 | 3 |
| `src/iga_iba/algorithms/iba.py` | 1–87 | 3 |
| `src/iga_iba/algorithms/ga.py` | 1–174 | 4 |
| `src/iga_iba/algorithms/iga.py` | 1–316 | 4 |
| `src/iga_iba/hybrid_schedule.py` | 1–159 | 5 |
| `src/iga_iba/algorithms/hybrid.py` | 1–174 | 5 |
| `src/iga_iba/algorithms/cooperative.py` | 1–283 | 6 |
| `src/iga_iba/algorithms/__init__.py` | 1–9 | 7 |
| `src/iga_iba/__init__.py` | 1–5 | 7 |
| `src/iga_iba/__main__.py` | 1–6 | 7 |
| `src/iga_iba/config.py` | 1–634 | 7 |
| `src/iga_iba/cli.py` | 1–41 | 7 |
| `src/iga_iba/experiments.py` | 1–192 | 7 |
| `src/iga_iba/results.py` | 1–542 | 8 |
| `src/iga_iba/plots.py` | 1–272 | 8 |
| `src/iga_iba/report.py` | 1–148 | 8 |
| `scripts/study_cooperative_hybrid.py` | 1–700 | 9 |

## Implementation slices

Commands use the project environment. On Windows, `python` is `.venv\Scripts\python.exe`. Each slice includes the applicable seeded replays and review-ledger update described above.

### 1. Freeze the starting point

- [x] Snapshot the current source, input fingerprints, and resolved settings. Build the four-arm baseline index and short replays for GA, BA, original and tuned IGA/IBA, paper-oriented configs, and shipped legacy hybrid schedules.
- [x] Verify the inventory and catalogue actual callers, including historical experiment scripts. Account for the six-line inactive KEGG scaffold because it contributes to the source fingerprint. Establish how to verify archived study results using their original source.
- [x] Run `python -m pytest -q` and capture initial line and branch coverage. Start the ledger with baseline hashes and check commands.

### 2. Shared search fundamentals

- [x] Trace data and IDs through mask encoding, minimum-support repair, objective scoring, and recovery. Remove duplicate conversions or checks where input contracts and invalid-score behavior stay clear.
- [x] Simplify the shared search context, RNG setup, population initialization, archive update, counters, and checkpoints. The counted path should read as repair, decode, score, count, and update best. Keep complete-step stagnation and protective evaluation caps visible.
- [x] Run `python -m pytest tests/test_data.py tests/test_encoding.py tests/test_objectives.py tests/test_metrics.py tests/test_search_state.py tests/test_stagnation.py -q`. Verify seeded draw order, copied archives, counts for duplicate and invalid masks, cap restoration, and accumulated small improvements.

### 3. IBA and the shared bat sweep

- [x] Read the bat loop from global or local proposal through inertia, mutation, scoring, acceptance, and acoustic update. Keep the current position and best evaluated mask distinct. Remove callback layers, fields, or repeated decisions that lack an independent consumer.
- [x] Check fixed, bounded, and paper inertia and both mutation paths against their actual configs and callers. Where a mode is removable, change its supported callers in this slice and retain the historical replay path. End with a direct standalone IBA loop and a sweep the hybrid can reuse.
- [x] Run `python -m pytest tests/test_ba.py tests/test_iba.py tests/test_bounded_inertia_horizon.py tests/test_original_iba_parity.py tests/test_hybrid.py tests/test_cooperative.py -q`. Replay BA and the IBA variants. Check pre-evaluation guide, rejection that still improves the archive, partial sweep, and the fixed sweep horizon.

### 4. IGA and the shared genetic generation

- [x] Read the genetic loop from fitness and rates through parent selection, crossover, mutation, evaluation, and elite survival. Review tournament/roulette, ordinary/archive mating, and bit flip/support edit/swap-insertion against callers and seeded results. Prune overlapping paths and make the remaining rules legible where used.
- [x] Review generation return values, wrappers, and provenance. Keep the information a real caller needs, including the legacy hybrid's surviving-parent state where applicable.
- [x] Run `python -m pytest tests/test_ga.py tests/test_iga.py tests/test_search_state.py tests/test_stagnation.py tests/test_hybrid.py tests/test_cooperative.py -q`. Replay GA and the IGA variants. Check tied or invalid fitness, parent-specific mutation rates, no archive donor, feasible mutation, elitism, and the last partial generation.

### 5. Legacy hybrid schedules and handoff

- [x] Review the earlier fixed and stagnation-driven hybrid schedules, phase limits, and bat-state handoff together. Use the caller inventory to decide which modes still need live code. Simplify retained paths and retire only modes with coordinated config, caller, and historical replay handling.
- [x] Run `python -m pytest tests/test_hybrid.py tests/test_hybrid_ablation.py tests/test_hybrid_mutation_scaling.py tests/test_original_iba_parity.py -q`. Verify phase-only parity, partial terminal phases, reserve and cooldown rules, surviving bat slots, and the ability to load earlier results.

### 6. Cooperative hybrid

- [x] Flatten the main path around two named search states, independent warm-up, the bat block, the genetic block, and the exchange points. Reduce repeated completion and evaluation accounting. Keep the separate RNG streams and the meaning of a complete round explicit.
- [x] Follow both exchange directions through strict acceptance, population insertion, and next-block guidance. Remove redundant wrappers or records while keeping archive, population, and guide changes observable. Trace the final mask and checkpoints back to the state that owns them.
- [x] Run `python -m pytest tests/test_cooperative.py tests/test_stagnation.py tests/test_search_state.py tests/test_results.py tests/test_cooperative_study.py -q`. Verify warm-up and first exchange, no extra objective calls or mask aliasing, independent archives with exchange disabled, and correct endpoints when either block is interrupted.

### 7. Configuration, CLI, and experiment routing

- [x] Trace TOML through validated settings, component resolution, and dispatch to each optimizer. Remove settings whose code and callers have been retired, and simplify duplicated defaults, validation, or pass-through wrappers. Keep effective settings visible and maintain ordinary invocation for baseline and current methods.
- [x] Run `python -m pytest tests/test_config.py tests/test_cli.py tests/test_experiments.py tests/test_module_interfaces.py tests/test_cooperative.py -q`. Load shipped configs and verify shape-dependent probabilities and component settings. Run IGA, IBA, and the cooperative hybrid with `python -m iga_iba run --config CONFIG --output OUTPUT` using small smoke configs.

### 8. Saved results and shared visualizations

- [x] Review result construction, validation, file loading, and visualization as one producer-to-reader path. Remove duplicate interpretations of counters, history, and exchange records. Keep support for the old bat-block format and meaningful corruption checks. Retain real endpoints, heatmaps, and transfer evidence.
- [x] Run `python -m pytest tests/test_results.py tests/test_plots.py tests/test_experiments.py tests/test_hybrid.py tests/test_cooperative.py -q`. Load historical and current artifacts, reject tampered data, and verify `python -m iga_iba visualize --results OUTPUT` with optimization blocked in a test.

### 9. Cooperative experiment reproducibility

- [x] Audit the study driver end to end. Simplify dataset/config setup, frozen trial creation, resume, validation, calculations, and exports where they duplicate work or carry unused data. Keep package fingerprints, matrix-level weighting, the three declared comparisons, and the independent control intact.
- [x] Run `python -m pytest tests/test_cooperative_study.py tests/test_plots.py -q`. Check interrupted-trial recovery, source mismatch, exact coverage, and numeric exports. Verify historical regeneration with archived source and a disposable copy.

### 10. Final line audit and quality check

- [x] Reconcile the original and final source ranges, check that every line in scope has a disposition, and account for unexercised lines. Compare active functions, options, branches, and code size. Walk through each optimizer from configuration to saved result.
- [x] Run `python -m pytest -q`, `python -m ruff check src tests scripts`, `git diff --check`, and the line/branch coverage run. Check the CLI and archived saved artifacts.
- [x] Compare the final IBA, IGA, hybrid, and independent control against the starting baseline. Record any measured quality trade-off and its readability gain. Hand off the runnable configurations, slice ledger, and validation outputs.
