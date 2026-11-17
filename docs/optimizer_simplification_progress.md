# Optimizer simplification progress

[Implementation plan](optimizer_simplification_plan.md)

## Slice 1 — Freeze the starting point · complete

The baseline captures the working checkout, including the uncommitted cooperative hybrid. The source archive contains 91 package, config, script, test, and build metadata files. The line inventory assigns all 4,560 original lines across the 23 package modules and active study driver to a slice. [Source snapshot](../results/optimizer_simplification/source_snapshot.zip) · [Source hashes](../results/optimizer_simplification/source_files.json) · [Line inventory](../results/optimizer_simplification/line_inventory.json) · [Environment](../results/optimizer_simplification/environment.json)

| Original range | Disposition | Reason and check |
| --- | --- | --- |
| `src/iga_iba/kegg.py:1–6` | Keep | Inactive scaffold outside optimizer behavior. These bytes are part of the study source fingerprint. The snapshotted hash matches the frozen confirmation. |

### Baseline runs

- Verified all 80 development outcomes by trial identity, matrix fingerprint, resolved settings, and persisted result. There are 20 each for IGA, IBA, the cooperative hybrid, and the independent control. All ended on stagnation.
- Reused the recorded outcomes after verifying that all optimizer package hashes match. The development driver hash differs. Exact seed-0 replays on synthetic 42 matched all four saved results after removing elapsed time, including the selected masks, objective values, counts, checkpoints, and exchanges.
- Saved 13 short cases on synthetic 42, optimizer seed 11, with a 1,200-evaluation cap. They cover baseline GA/BA, original/tuned/paper-oriented IGA and IBA, and five legacy hybrid configurations. The derived stagnation case uses the original paper inertia with an explicit horizon of 500 sweeps to satisfy the schedule validation. These runs provide reproducible behavior checks for later slices.

[80-run comparison index](../results/optimizer_simplification/comparison_index.json) · [Short replay index](../results/optimizer_simplification/short_replay_index.json)

### Callers to check when pruning

The caller index records 1,233 imports and option references across 87 package, script, config, and test files. It provides locations to inspect, including experimental paths invoked by scripts. [Caller index](../results/optimizer_simplification/caller_index.csv)

| Area | Starting review point |
| --- | --- |
| Shared evaluation and archives | Strict best-update and copying logic appears in `SearchContext.evaluate` and `offer_to_archive`. Consider one clear rule while keeping objective calls and incoming transfers distinct. |
| IBA operators | `_operator_callbacks` supplies three callbacks used across standalone and hybrid sweeps. Check callable overrides and published reference configs before collapsing or dropping a mode. |
| IGA generation | `genetic_operators` creates mating and mutation callbacks. The legacy hybrid also consumes surviving slots from the generation result. Assess which layers can disappear once their actual consumers are traced. |
| Legacy and cooperative hybrid | `tune_optimizer_variants.py` builds stagnation schedules dynamically. Cooperative allocation and checkpoint code repeatedly reads per-component evaluation totals. Start reductions at those ownership boundaries. |
| Results and settings | Experiment readers are also used by historical diagnostics and the active study. Check old result payloads and replay fixtures before removing redundant fields or settings. |

### Verification

All 479 tests passed in the regular run and again with coverage monitoring enabled. The instrumented run exercised 3,007 of 3,490 executable lines (86.16%) and 1,569 of 2,258 conditional bytecode outcomes (69.49%). Coverage.py was unavailable, so the measurement uses CPython 3.12 monitoring in the pytest process. It records bytecode branch outcomes and excludes child processes. The per-file report lists the lines and outcomes to revisit in the owning slices. [Test log](../results/optimizer_simplification/pytest_baseline.log) · [Coverage report](../results/optimizer_simplification/coverage_baseline.json) · [Instrumented test log](../results/optimizer_simplification/coverage_run.log)

The archived source regenerated the confirmation analysis byte for byte and produced all 30 figures with optimization blocked. The original manifest, trial list, analysis, and report retained their hashes. [Archived-source check log](../results/optimizer_simplification/archive_check.log)

### Repeatable checks

Run the commands from the repository root with the project environment.

```powershell
.\.venv\Scripts\python.exe results/optimizer_simplification/capture_baseline.py
.\.venv\Scripts\python.exe results/optimizer_simplification/index_callers.py
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe results/optimizer_simplification/measure_coverage.py
.\.venv\Scripts\python.exe results/optimizer_simplification/verify_archived_confirmation.py
```

The capture command checks the live source against its snapshot. Later slices can replay individual `case.toml` files from the short replay index with `run_experiment()` into new output directories and compare the deterministic result hashes. For historic confirmation, the verification command extracts the frozen source and invokes its study driver with optimization blocked. It writes into a disposable output directory and reads the original trial artifacts by their recorded paths.

## Slice 2 — Shared search fundamentals · complete

The evaluator reads as repair, decode, score, count, and offer the result to the best archive. Repair checks mask shape and support without decoding a discarded bicluster. Scoring validates the selected indices without building a disposable full-size mask. `SearchContext.offer_best` owns the strict improvement and copy rule for evaluations and transfers. CSV loading names and reuses the header and data rows. The objective formula, RNG order, counting, and stopping behavior replay exactly. [Slice diff](../results/optimizer_simplification/slice_2.patch)

### Line review

Ranges refer to the Slice 1 snapshot and cover all 516 lines assigned to Slice 2.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `types.py` 1–63 | Keep | Shared data, mask membership, result and score contracts remain explicit. Data, scoring, and optimizer tests use them. |
| `data.py` 1–27, 46–60 | Keep | Preserve ID and finite-value validation and the reproducible synthetic generator. |
| `data.py` 28–45 | Simplify | Separate the header and records once. CSV tests and the ragged-row check exercise the loader. |
| `encoding.py` 1–14 | Keep and clarify | Name the shared dimension guard explicitly. Test invalid dimensions and preserve the existing checks. |
| `encoding.py` 15–36 | Split validation from conversion | Validation lives at 17–27 and encoding at 30–37. Both retain dimension and index checks. Round trips and invalid-index cases verify the boundary. |
| `encoding.py` 37–49 | Move the shared guard | Mask validation lives at 40–48 and decoding at 51–56. Decode still returns ascending Cartesian membership. |
| `encoding.py` 50–73 | Simplify | Repair at 57–80 uses the mask guard directly. Minimum support, RNG order and independent copies are verified. |
| `objectives.py` 1–64 | Simplify index checking | Use the shared validator at 42–44 and keep the numerical checks and arithmetic. Invalid-index tests and seeded replays verify scores and reasons. |
| `objectives.py` 65–74 | Keep | Preserve public objective settings and metadata. |
| `metrics.py` 1–34 | Keep | Retain cell-Jaccard and explicit unavailable states. Check overlap and empty union. |
| `algorithms/base.py` 1–71 | Keep | Logistic draws, population state and complete-step stagnation are required by the replayed modes. |
| `algorithms/base.py` 72–100 | Clarify initialization | Spell out shared state and dimensions at 75–85. Keep the temporary evaluation cap and verify restoration after errors. |
| `algorithms/base.py` 101–120 | Simplify | Evaluate at 105–124 and update the archive at 126–131. Tests verify strict improvement, copied masks, and counts for duplicate and invalid candidates. |
| `algorithms/base.py` 121–212 | Keep | Initialization order, checkpoints, results, seed rules and overflow-safe summaries serve the existing optimizers. |

Slice 6 companion edit replaces `cooperative.py` 35–43, 49, and 143. Its callers now use the shared archive update at `base.py` 126–131. The remaining cooperative lines keep their Slice 6 review owner. In the companion tests, `test_cooperative.py` 43 and 59 follow the shared method and the other original lines remain. The original `test_objectives.py` 1–56 and `test_search_state.py` 1–67 remain. New checks in `test_objectives.py` 53–61 and `test_search_state.py` 51–63 cover invalid indices and cap restoration.

### Verification

The original focused tests passed before editing (59 cases). After editing, 257 focused and boundary checks passed and Ruff and the whitespace check passed. All 29 seeded replays matched after excluding elapsed time. They include seed 0 for all four arms on each development matrix and the 13 short variant replays. [Test log](../results/optimizer_simplification/slice_2_final.log) · [Replay results](../results/optimizer_simplification/slice_2_replays/summary.json)

The six owned files exercised 397 of 401 executable lines and 189 of 216 conditional bytecode outcomes. The four remaining lines are two static typing imports, the base class's abstract-method fallback, and the final overflow guard when scored with finite float64 weights. The last guard remains defensive for wider NumPy scalar types on other platforms. The in-process report includes the branch outcomes still unexercised. [Coverage report](../results/optimizer_simplification/slice_2_coverage.json) · [Boundary checks](../results/optimizer_simplification/slice_2_edges.py)

## Slice 3 — IBA and the shared bat sweep · complete

One sweep now reads inertia and mutation directly from resolved settings. This removes the callback factory, two mutation callback types, and three callback arguments from the sweep and its callers. The standalone IBA entry validates and uses the same search loop as BA. Both hybrids use the same sweep, with the legacy hybrid applying its mutation override once. The global proposal validates the incoming velocity without calculating an unused transfer probability. The runtime code is 23 lines shorter across the four algorithm modules. [Slice diff](../results/optimizer_simplification/slice_3.patch)

The fixed, bounded arctangent, and paper inertia modes each have shipped or historical callers. The unguided and guide-based mutations retain their separate draw behavior, including a zero-rate guided draw. The guide and acceptance policies and all eight `BatDecision` fields remain in use by historical diagnostics. Operator formula imports remain available from `iba.py`.

### Line review

Original ranges cover all 383 lines assigned to Slice 3.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `ba.py` 1–27 | Simplify imports | Remove callback type aliases. Import the bit-flip operation for the shared sweep. |
| `ba.py` 28–42 | Separate velocity validation | Move the guard to 36–42. The V-shaped transfer at 45–48 keeps the robust formula. |
| `ba.py` 43–80 | Simplify global proposal | Remove the unused transfer calculation at the input. Preserve the clipped recurrence, local walk, and RNG order. Test shape errors and overflow. |
| `ba.py` 81–108 | Keep | Acceptance and acoustic updates hold their validation and numerical rules at 88–113. Tests cover strict improvement and extreme generation counts. |
| `ba.py` 109–179 | Simplify the standalone loop | BA and IBA pass resolved settings to the loop at 180–229. Preserve partial sweeps, fixed horizons and stagnation. |
| `ba.py` 180–206 | Keep | Velocity, loudness, pulse rates and all diagnostic fields have consumers. The definitions and initialization live at 231–256. |
| `ba.py` 207–296 | Simplify sweep | At 259–346, read the operators in search order and update acoustic state inside the successful gated branch. Verify the pre-evaluation guide, rejected archive improvements, and exact diagnostics. |
| `iba.py` 1–16 | Simplify imports | Keep the established formula imports available and remove imports used solely for binding callbacks. |
| `iba.py` 17–47 | Move formulas | Share sweep-range validation and place the inertia formulas and guide-based mutation in `ba.py` 116–164. Keep the equations and fixed-horizon rules. |
| `iba.py` 48–70 | Remove callback factory | Select the inertia at `ba.py` 144–156 and the proposal mutation at 302–305. No operator binding remains between caller and sweep. |
| `iba.py` 71–87 | Simplify the entry point | At 13–25, validate data and settings and call the shared runner. Historical and current standalone cases replay exactly. |

The companion edits in `hybrid.py` and `cooperative.py` migrate the shared sweep callers. Their other lines keep their Slice 5 and Slice 6 owners. In `scripts/study_hybrid_mutation_scaling.py` 1–407, lines 71 and 96 switch the observer to the shared sweep module. The observer itself and the remaining config, artifact, comparison, and CLI code stay unchanged. Its guided mutation counts and run digest matched the frozen version. The four companion test files keep their cases and now patch the executing module or supply settings through the sweep. The slice diff records each of those exact ranges and the architecture note updated to match.

### Verification

The 197 pre-edit focused tests passed. The final run passed 236 tests, including five targeted boundary and diagnostic checks. Ruff and the whitespace check passed. The tests exercised all 275 executable lines in the two owned modules and 113 of 134 conditional outcomes. [Test log](../results/optimizer_simplification/slice_3_final.log) · [Coverage report](../results/optimizer_simplification/slice_3_coverage.json) · [Boundary checks](../results/optimizer_simplification/slice_3_edges.py)

All 29 seeded replays matched the baseline apart from elapsed time. Both historical diagnostic runs also matched the frozen baseline, including acceptance and archive counts and the observed mutation draws. [Replay results](../results/optimizer_simplification/slice_3_replays/summary.json) · [Diagnostic comparison](../results/optimizer_simplification/slice_3_diagnostics/current.json)

## Slice 4 — IGA and the shared genetic generation · complete

The shared generation reads selection, crossover, mutation, and support-edit settings directly. This removes `genetic_operators`, `mixed_mutation`, the baseline GA's nested mating factory, two callback types, and callback arguments between the generation and its callers. It computes the number of children that fit the remaining evaluation allowance before mating. Parent-specific mutation rates, odd final pairs, copied elites, and survivor slot indices retain their seeded behavior.

The common operations and generation now live together in `iga.py`; `ga.py` keeps the baseline entry and its established public operator imports. Both hybrid callers pass effective genetic settings. Tournament/roulette selection, both crossover modes, archive donors, and the mutation variants each have current or historical callers and remain usable. Across the five affected runtime modules this slice removes 90 lines. Across GA and IGA it reduces function definitions, including nested functions, from 22 to 18 and conditional/loop/comprehension nodes from 72 to 67. [Slice diff](../results/optimizer_simplification/slice_4.patch)

### Line review

Original ranges cover all 490 lines assigned to Slice 4.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `ga.py` 1–27 | Simplify | Retain baseline imports and re-export its three public operators. Remove the preparation and mutation callback types. |
| `ga.py` 28–54 | Move | Selection, one-point crossover, and bit flips live at `iga.py` 27–49. Direct operator tests and GA replays verify behavior. |
| `ga.py` 55–82 | Simplify | Baseline entry at 13–19 calls the common runner using fixed GA defaults. Remove its extra nested mating factory. |
| `ga.py` 83–132 | Move and simplify | The common runner at `iga.py` 352–390 uses settings directly and keeps complete-generation stagnation. |
| `ga.py` 133–137 | Move | The generation result at `iga.py` 299–302 retains survivor provenance used by bat-state handoff and diagnostics. |
| `ga.py` 138–174 | Move and simplify | The generation at `iga.py` 305–349 admits children within the evaluation allowance, applies mutation, and retains copied survivor slots. |
| `iga.py` 1–25 | Simplify | Remove callback-binding imports, move shared types to the owning module, and use the shared base state directly. |
| `iga.py` 26–48 | Simplify | Utilities at 52–73 share their final average calculation. Linear ties and reciprocal fitness preserve their saved values. |
| `iga.py` 49–97 | Keep | Adaptive rates, roulette, and two-point crossover live at 76–122. Both fitness directions and crossover modes have tested callers. |
| `iga.py` 98–182 | Simplify | Mating at 125–205 reads the configured mapping, removes repeated roulette dispatch, and supplies fixed defaults for baseline GA. Preserve rates from the selected parents. |
| `iga.py` 183–250 | Keep and move | Archive mating and support editing live at 208–275. Distinct donors, the endpoint fallback, and minimum support have callers and targeted checks. |
| `iga.py` 251–268 | Remove wrapper | The support-edit decision is visible in the generation at 334–340 before the configured mutation. The real-generation test verifies a support edit with zero mutation rate. |
| `iga.py` 269–289 | Keep and move | Permutation mutation lives at 278–296. Keep the single child-level gate and seeded swap/insertion choice. |
| `iga.py` 290–296 | Remove factory | Settings reach the generation directly. Neither the standalone entry nor hybrid prepares bound operators. |
| `iga.py` 297–316 | Simplify | The IGA entry at 393–405 validates settings and calls the shared runner. It retains its algorithm and variant metadata. |

The companion hybrid edits remove operator setup and send effective settings to the generation. They keep their Slice 5 and Slice 6 review owners. The bat module's bit-flip import now comes from the operation's executing module. The updated four test files keep their original assertions, with the partial-generation and support-edit cases exercising the current generation interface. The exact companion ranges are recorded in the slice diff.

In `scripts/diagnose_hybrid.py` 1–288, two observer references move from the hybrid wrapper to IGA's mutation operation. In `scripts/reproduce_iga_diagnosis.py` 1–169, the observer now targets `base.repair` and IGA's bit flips. The former repair hook targeted `ga.repair`, which had already moved into the evaluator. The comparison against the previous slice repairs this same observation hook in memory, then runs the older algorithm. All other lines in these two scripts keep their previous behavior. The architecture note identifies the generation's new ownership.

### Verification

The 142 focused tests passed before editing and after the interface migration. The wider final run passed 240 tests, including operator boundaries and the population-mating observer. Ruff over `src`, `tests`, and `scripts` passed. Tests exercised all 318 executable lines in GA and IGA and 172 of 196 conditional outcomes. [Test log](../results/optimizer_simplification/slice_4_final_coverage.log) · [Coverage report](../results/optimizer_simplification/slice_4_coverage.json) · [Boundary checks](../results/optimizer_simplification/slice_4_edges.py)

All 29 seeded replays matched the original baseline apart from elapsed time. The standalone fixed/adaptive diagnostics and the hybrid genetic-phase diagnostics also matched the preceding slice, including selected results, mutation rates, duplicate and unique masks, offspring counts, and archive gains. [Replay results](../results/optimizer_simplification/slice_4_verified_replays/summary.json) · [Previous diagnostic results](../results/optimizer_simplification/slice_4_diagnostics_previous.json) · [Current diagnostic results](../results/optimizer_simplification/slice_4_diagnostics_current.json)

## Slice 5 — Legacy hybrid schedules and handoff · complete

The fixed schedule advances cycles until its terminal evaluation count and carries one fewer derived field. The handoff function contains survivor-state restoration directly, removing `reconcile_bat_state`. The archive-mating observer is set up once and the genetic phase checks for an available archive in one condition. These changes remove one helper and one stored field, with eight fewer runtime lines across the two modules. [Slice diff](../results/optimizer_simplification/slice_5.patch)

### Retained modes and callers

| Mode | Caller that requires its behavior |
| --- | --- |
| Fixed phases and bat ratios 1, 3, 7 | Shipped legacy hybrid configs and `benchmark_optimizer_variants.allocation_templates`. |
| Stagnation, cooldown, and genetic reservation | `tune_optimizer_variants.configurations` and `study_original_iba_refinement.configurations`. Saved history validation also reconstructs these events. |
| Retain bat slots | The comparison, tuned, and Wu-reference hybrid configs. |
| Retain survivor state and reset new bats | The refinement study and retuning families. |
| Retain the bat population | The benchmark's handoff controls and handoff diagnosis. |

### Line review

Original ranges cover all 333 lines assigned to Slice 5.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `hybrid_schedule.py` 1–16 | Keep | Shared variant IDs and event fields are used by search, saved histories, validation, and diagnostics. |
| `hybrid_schedule.py` 17–36 | Simplify | Remove the stored cycle total. The fixed generator at 26–36 advances from its current evaluation count to the terminal count. Initialization-only and partial phases match the previous generator. |
| `hybrid_schedule.py` 37–72 | Simplify construction | Remove the extra derived cycle argument. Keep bat-work and inertia-horizon calculations at 39–71. |
| `hybrid_schedule.py` 73–124 | Keep | Stagnation events, cooldown, reservation, and the maximum genetic share have distinct callers and retain their event ordering. |
| `hybrid_schedule.py` 125–159 | Keep | Both schedule families validate their required search limits and inertia clock. |
| `algorithms/hybrid.py` 1–21 | Keep current imports | Shared operations use the direct settings paths established in Slices 3 and 4. The module still owns legacy scheduling and handoff. |
| `algorithms/hybrid.py` 22–36 | Inline | Move survivor-state restoration into `apply_genetic_handoff` at 19–42. Each policy's state changes are visible there. |
| `algorithms/hybrid.py` 37–53 | Simplify | The same handoff function chooses the surviving population, copies survivor state when required, and initializes new bat state. |
| `algorithms/hybrid.py` 54–76 | Keep | Preserve cooperative dispatch, data validation, initialization order, and initial checkpoint. |
| `algorithms/hybrid.py` 77–100 | Keep current settings path | Earlier slices replaced bound operators with effective phase settings. Configure the archive observer once alongside those settings. |
| `algorithms/hybrid.py` 101–125 | Keep | Phase limits and actual sweep counts still follow the shared schedule. |
| `algorithms/hybrid.py` 126–145 | Simplify | Combine archive availability checks and reuse the observer. Generation still receives the same archive and settings. |
| `algorithms/hybrid.py` 146–174 | Keep | Preserve population choice, truthful phase counters, schedule consistency checks, and the saved metadata. |

The companion edit in `test_hybrid.py` migrates the two restoration-helper calls to the policy-owning handoff. Original lines 1–767 remain covered by their existing tests and assertions. New lines verify the returned population and provide the full handoff inputs. The isolated diff records the changed ranges.

### Verification

The 112 pre-edit tests passed. The wider suite passed 160 tests, with two additional guard checks passing separately. Ruff and the whitespace check passed. Across these runs all 246 executable lines in the two owned modules were exercised, along with 104 of 114 conditional outcomes. [Suite log](../results/optimizer_simplification/slice_5_after.log) · [Guard log](../results/optimizer_simplification/slice_5_guards.log) · [Combined coverage](../results/optimizer_simplification/slice_5_coverage_combined.json)

The schedule comparison matched 2,646 event traces under constant, improving, and post-genetic improvement patterns, plus the same 198 rejected inputs. All 29 seeded replays matched the original baseline apart from elapsed time. Six additional complete runs covered both schedules and all three handoff policies. Their results, first handoff, following bat sweep, and RNG-state fingerprints matched the preceding slice. The replay also validated historical result loading. [Schedule checks](../results/optimizer_simplification/slice_5_schedule_checks.json) · [Seeded replays](../results/optimizer_simplification/slice_5_replays/summary.json) · [Handoff checks](../results/optimizer_simplification/slice_5_handoff/current.json)

## Slice 6 — Cooperative hybrid · complete

Pending warm-up trackers now determine readiness. A component leaves that map when it has finished warm-up, and the round reads its cooperation status once at the start. Final phase totals come directly from each evaluator's count minus its initialization size. The separate readiness and allocation maps and the persistent cooperation flag are removed. Shared limits are expressed as the total limit minus the other component's work.

The genetic insertion rule uses the first tied maximum directly, removing the extra negative-index tie key. Separate tests cover tied valid and invalid recipients and archive acceptance without population insertion. The duplicate-checkpoint guard was redundant because initialization creates the first point and each later checkpoint follows a nonempty sweep or generation invoked with evaluations remaining.

Conditional, loop, and comprehension nodes fall from 50 to 41. The file grows from 261 to 265 lines because the warm-up guards and final metadata are written out explicitly. Existing per-phase counters, transfer facts, private archives, independent streams, and both directions of exchange retain their recorded meaning. [Slice diff](../results/optimizer_simplification/slice_6.patch)

### Line review

Original ranges cover all 283 lines assigned to Slice 6.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `cooperative.py` 1–30 | Keep current imports | The controller uses the shared bat sweep and genetic generation. Lazy config validation retains the existing import path. |
| `cooperative.py` 31–43 | Keep fingerprint and shared best rule | Fingerprinting lives at 29–30. Slice 2 moved archive acceptance into `SearchContext.offer_best`; both evaluator and transfers use that rule. |
| `cooperative.py` 44–61 | Simplify insertion | At 33–49, preserve strict acceptance, duplicate rejection and mask copying. Use the first tied worst member without a second sort key. |
| `cooperative.py` 62–94 | Clarify sizes | Preserve component initialization, streams, and bat state. Name the fixed bat size, genetic size, and admitted generation size once. Earlier slices removed operator binding. |
| `cooperative.py` 95–103 | Remove duplicate totals | Keep history, exchanges, blocks, best result and complete-step counters. Derive final allocation from the component evaluators. |
| `cooperative.py` 104–128 | Simplify checkpoint | Add the two named evaluation counts directly. Keep the copied combined best and winner. Remove the duplicate-evaluation guard whose condition cannot occur with the actual sweep and generation. |
| `cooperative.py` 129–131 | Simplify remaining work | Subtract the two evaluator counts directly from the total limit. |
| `cooperative.py` 132–156 | Keep exchange facts | Preserve the donor fingerprint, candidate score, receiver before/after, and separate archive and population acceptance flags. |
| `cooperative.py` 157–170 | Simplify warm-up state | Keep pending trackers and the round-level stagnation tracker. Remove the parallel readiness map and persistent started flag. |
| `cooperative.py` 171–211 | Simplify bat accounting | Freeze cooperation status at round start, use a component limit excluding genetic work, and remove a tracker only after a complete sweep finishes warm-up. Preserve bat-block endpoints and guide snapshots. |
| `cooperative.py` 212–241 | Simplify genetic accounting | Use the fixed generation size and evaluator count. Finish warm-up only after a complete generation. Preserve both exchange points. |
| `cooperative.py` 242–256 | Simplify transition | The pending trackers determine when the next round can cooperate. Complete-round stagnation and interrupted-round handling preserve their endpoint behavior. |
| `cooperative.py` 257–283 | Derive totals on return | Keep the selected mask, settings, winner and trace metadata. Compute population capacity and phase totals from validated component sizes and actual evaluator counts. |

The test file retains its original 219 lines and adds a two-case regression for replacement of the first tied worst member. The slice modifies only the owned controller and this test file.

### Verification

The 49 pre-edit focused checks passed. The wider suite passed 190 checks. After removing the redundant checkpoint guard, the final focused and boundary run passed 53 checks and exercised all 210 executable lines and 103 of 116 conditional outcomes in the controller. Ruff and the whitespace check passed. [Wider test log](../results/optimizer_simplification/slice_6_after.log) · [Final test log](../results/optimizer_simplification/slice_6_final.log) · [Final coverage](../results/optimizer_simplification/slice_6_coverage_final.json)

All 29 baseline replays matched after excluding elapsed time. The eight cooperative and independent-control cases were repeated after the final guard removal and matched again. A separate grid of 160 cases matched the previous slice across omitted/zero/delayed warm-up, enabled/disabled exchange, invalid and recoverable inputs, initialization-only limits, and partial steps. [Baseline replays](../results/optimizer_simplification/slice_6_replays/summary.json) · [Final cooperative replays](../results/optimizer_simplification/slice_6_final_replays/summary.json) · [Boundary comparison](../results/optimizer_simplification/slice_6_boundaries_current.json) · [Transfer and initialization checks](../results/optimizer_simplification/slice_6_edges.py)

## Slice 7 — Configuration, CLI, and routing · complete

The public algorithm validators check their complete key sets and then use one private normalizer for common fields. This removes repeated projections and the extra common-key validation after each full key check. The former `validate_search_settings` helper had only internal callers and is now `_search_settings`. The algorithm validators keep their existing public interfaces and strict key checks.

The experiment runner resolves each present algorithm section once for the actual matrix shape and reuses those settings for execution and effective-config exports, including inactive sections. Cooperative resolution copies the search and bat sections it edits. The returned component settings remain independent of the input config. These changes remove 19 runtime lines. CLI entry points and compatibility exports have active callers and retain their current structure. The package descriptions now cover the existing optimizer families. [Slice diff](../results/optimizer_simplification/slice_7.patch)

### Line review

Original ranges cover all 887 lines assigned to Slice 7.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `config.py` 1–94 | Keep | Shipped configs and historical studies still use the schema fields, supported choices, and defaults. |
| `config.py` 95–145 | Keep | Strict scalar and full-key validation preserve explicit errors and safe numeric normalization. |
| `config.py` 146–170 | Simplify | The common-field normalizer at 146–166 projects and validates common values after the owning validator has checked keys. Remove the repeated inner key check. |
| `config.py` 171–211 | Simplify | Genetic validators reuse the common normalization directly and preserve elite, tournament, and rate checks. |
| `config.py` 212–250 | Simplify | BA normalizes common fields without rebuilding an intermediate projection and merging it again. Policies and acoustic limits retain their checks. |
| `config.py` 251–339 | Keep | IBA bounds, optional choices, and IGA adaptation retain distinct contracts and current callers. |
| `config.py` 340–421 | Simplify common extraction | Legacy hybrid resolution shares the common normalizer. Inheritance, explicit overrides, schedule choices and phase agreement remain visible. |
| `config.py` 422–470 | Keep | Algorithm dispatch and automatic probability resolution preserve the exact resolved settings. |
| `config.py` 471–521 | Simplify common extraction | Cooperative validation uses the same common normalizer and retains independent sizes, shared objective checks, and horizon checks. |
| `config.py` 522–544 | Simplify copies | Copy the search section and the adjusted bat section. Remove whole-config deep copies. The regression checks input immutability and result independence across shapes. |
| `config.py` 545–634 | Keep | Loading still validates present and enabled sections, resolves paths, and checks seeds, objective, preprocessing, and visualization settings. |
| `experiments.py` 1–52 | Keep | Optimizer selection, compatibility exports and artifact dependencies have current callers. |
| `experiments.py` 53–89 | Simplify | Resolve present algorithm sections once and reuse their results for normalization. Preserve enabled execution order and inactive-section exports. |
| `experiments.py` 90–192 | Keep | Data snapshots, per-run failure handling, saved metadata, summary exports, and the legacy CLI wrapper remain usable. |
| `cli.py` 1–41 | Keep | The existing run and saved-visualization commands already form a direct entry path. Preserve status codes and lazy visualization loading. |
| `__main__.py` 1–6 | Keep | Standard module entry guard supports CLI execution and ordinary import. Both paths were exercised directly. |
| `__init__.py` 1–5 | Clarify description | Preserve the public optimizer aliases and update the package description. |
| `algorithms/__init__.py` 1–9 | Clarify description | Preserve the optimizer imports and describe the full hybrid family. |

The original 239 lines of `test_config.py` remain. The added regression resolves the cooperative config with and without a concrete shape, checks automatic rates and component sizes, and verifies that edits to returned settings do not affect the input.

### Verification

The 109 pre-edit checks passed. The final full suite passed all 486 tests, and 25 additional malformed-setting and in-process CLI checks passed. Together these exercised all 632 executable lines and 357 of 394 conditional outcomes across the six owned modules. Ruff and the whitespace check passed. [Full test log](../results/optimizer_simplification/slice_7_final.log) · [Boundary test log](../results/optimizer_simplification/slice_7_guards.log) · [Combined coverage](../results/optimizer_simplification/slice_7_coverage_combined.json)

All 704 config-loading and resolution outcomes matched the preceding slice across shipped templates, individual algorithm selection, inactive sections, optional stopping, matrix shapes, and rejected inputs. All 29 seeded replays matched the original baseline apart from elapsed time. IGA, IBA, and the cooperative hybrid each ran through the module CLI, reloaded successfully, and regenerated saved visualizations. [Configuration comparison](../results/optimizer_simplification/slice_7_configs_current.json) · [Seeded replays](../results/optimizer_simplification/slice_7_replays/summary.json) · [CLI check log](../results/optimizer_simplification/slice_7_cli.log)

## Slice 8 — Saved results and shared visualizations · complete

Result validation checks bicluster indices directly, removing the discarded binary-mask allocation. Dictionary equality already checks objective keys and values, so it needs one normalization comparison. Cooperative history validation shares one round-step definition and constructs the two supported bat-block field sets once. Saved-score comparison uses the numeric types established by schema validation.

Two cooperative guards follow from retained checks: component totals equal initialization sizes plus phase totals, and initialization equals capacity, so summing components must equal the validated overall count. Completed rounds equal the number of complete recorded cycles, and every cycle is bounded by the configured generation limit. Removing the duplicate sum and bound preserves both restrictions.

Plotting reuses the canonical objective identity, validates a single heatmap result directly, and retains one legend handle for disjoint seed histories. Distributions sort seeds once. The offline viewer sorts results once and builds cooperation rows alongside the other result tables. Cooperation rows now use the same algorithm/seed ordering. Counters, identifiers, failure notices, and embedded figures remain available. These changes remove 13 runtime lines: the three owned modules total 949 lines, down from 962. [Slice diff](../results/optimizer_simplification/slice_8.patch)

### Line review

Original ranges cover all 962 lines assigned to Slice 8.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `results.py` 1–64 | Keep serialization and fingerprints | Preserve JSON conversion, dataset identity, result writing, and integer/numeric predicates. Update the encoding import to its validation operation. |
| `results.py` 65–137 | Keep identity and metric checks | Schema, settings, resource and metric contracts still reject malformed saved records. |
| `results.py` 138–155 | Simplify | One objective dictionary comparison and direct index validation at current 140–154 replace duplicate checks and an unused mask. |
| `results.py` 156–227 | Keep score/history validation | Preserve feasible scores, finite values, monotone checkpoints, terminal counts, and dispatch to the appropriate schedule validator. |
| `results.py` 228–254 | Remove implied checks | Current 227–248 retains exact component identities and phase totals. Their equations imply the removed sum; validated cycles and complete-round reconstruction imply the removed upper bound. |
| `results.py` 255–311 | Simplify round shape | Current 250–303 shares `round_steps`. Phase order, partial terminal steps, sweep/generation counts, totals and complete-cycle checks remain independently enforced. |
| `results.py` 312–343 | Simplify field definitions | Current 304–335 defines original and extended block keys once. Keep guide provenance, endpoint checks, and stop-reason constraints. |
| `results.py` 344–372 | Keep transfer validation | Retain exchange direction, round, archive acceptance, population insertion, and before/after score consistency. |
| `results.py` 373–437 | Keep legacy reconstruction | Fixed and stagnation schedules still have saved artifacts and active callers. Their histories retain schedule-specific checks. |
| `results.py` 438–481 | Keep file loading and paths | Preserve result decoding, manifests, dataset identity, safe relative paths and duplicate-run rejection. |
| `results.py` 482–540 | Simplify score comparison | Current 519–528 compares re-evaluated components after schema validation, with the same tolerances. Keep success/failure identities and actual-data feasibility checks. |
| `results.py` 541–542 | Keep compatibility entry | `load_results` remains a small public caller-facing projection of the validated experiment loader. |
| `plots.py` 1–45 | Simplify objective identity | Reuse `canonical_json`; preserve stable colors and cross-result compatibility. |
| `plots.py` 46–78 | Keep export and scaling | Supported formats, figure closure, labels, and extreme-score scaling have boundary checks. |
| `plots.py` 79–127 | Simplify single-result validation | Current 78–126 checks the result directly, then preserves data identity, selected IDs, actual matrix values, and exports. |
| `plots.py` 128–204 | Simplify legend state | Current 127–200 retains actual seed endpoints and overlap-only aggregates while removing the list of seed handles. |
| `plots.py` 205–234 | Simplify repeated sorting | Current 201–231 sorts seeds once for all algorithm distributions; preserve scaling and deterministic jitter. |
| `plots.py` 235–272 | Keep comparison exports | Quality/resource panels and the compatibility wrapper retain active callers. |
| `report.py` 1–35 | Simplify setup | Sort loaded results once and reuse `read_json`. Preserve escaped captions and offline image embedding. |
| `report.py` 36–72 | Simplify table construction | Current 36–85 builds summary, identifier, metric, and cooperative records together. |
| `report.py` 73–116 | Remove repeated result pass | Failure/provenance handling and the cooperation section remain at current 86–115. Cooperation rows come from the existing result loop. |
| `report.py` 117–148 | Keep offline viewer | Preserve the HTML structure, effective settings, identifiers, and written output. |

The original 189 lines of `test_plots.py` remain, with 18 new lines covering disjoint seed observation ranges and the single legend entry. The original 253 lines of `test_cooperative.py` remain, with seven new lines covering the old four-field bat-block format and an excessive completed-round count. The isolated diff contains all five changed source/test files.

### Verification

The 107 pre-edit focused tests passed; the updated focused run passed 108 tests. The wider suite passed 152 tests. An additional 41 malformed-artifact, history, file-loading, and visualization boundary checks passed. Together these exercised all 728 executable lines and 506 of 624 conditional bytecode outcomes in the three owned modules. This branch figure measures exercised outcomes; it does not claim exhaustive combinations of corruption. Ruff over `src`, `tests`, and `scripts` and the whitespace check passed. [Suite log](../results/optimizer_simplification/slice_8_final.log) · [Boundary log](../results/optimizer_simplification/slice_8_guards.log) · [Combined coverage](../results/optimizer_simplification/slice_8_coverage_combined.json)

The preceding and current readers produced identical dataset, manifest, and decoded-result hashes across 32 saved artifact directories. They also agreed on all 464 valid/corrupt record outcomes, including original four-field blocks. These checks reload existing runs; optimizer code is unchanged in this slice. [Previous outcomes](../results/optimizer_simplification/slice_8_artifacts_previous.json) · [Current outcomes](../results/optimizer_simplification/slice_8_artifacts_current.json)

IGA, IBA, and cooperative-hybrid saved views regenerated with all six optimizer entry points and CLI experiment execution blocked. All saved JSON, CSV, and NPZ hashes were preserved, all 12 embedded PNGs decoded successfully, and all 12 regenerated PNGs were pixel-identical to their preceding versions. [Saved-only checks](../results/optimizer_simplification/slice_8_views/summary.json) · [Image comparison](../results/optimizer_simplification/slice_8_image_checks.json)

## Slice 9 — Cooperative experiment reproducibility · complete

The study driver normalizes each candidate once and carries its rows alongside the selected analysis. An explicit two-name mapping replaces the nested renaming conditions and the second normalization pass. Coverage validation builds identity sets directly and still rejects duplicate trials, duplicate outcomes, and missing identities. Safety-limited outcomes are counted without retaining a separate list. Submitted futures no longer carry unused trial values.

Resume delegates completion-marker validation to `read_trial`, which already checks every returned result. Interrupted directories are preserved before retry, and completion is still recorded only after a valid experiment loads. Frozen JSON uses the common reader. The driver drops from 700 to 680 lines, and conditional/loop/comprehension nodes drop from 145 to 141. Its 22 functions retain their existing responsibilities. [Slice diff](../results/optimizer_simplification/slice_9.patch)

Two correctness fixes accompany this cleanup:

- The eligible-pilot package check compares the complete saved and current filename/hash dictionaries. The former check visited only saved entries and missed a newly added package file. The new three-case regression failed for an added file before the fix and now also checks removal and modification.
- Study heatmaps use `figures/<dataset>/` because run IDs repeat across matrices. The former shared directory overwrote an earlier heatmap when two median runs shared a seed; HTML embedding happened after the overwrite. The new two-matrix regression reproduced one saved heatmap where two were required. Separate directories preserve both images without adding a filename policy to the shared plotter.

### Line review

Original ranges cover all 700 driver lines assigned to Slice 9.

| Original file and lines | Disposition | Reason and check |
| --- | --- | --- |
| `study_cooperative_hybrid.py` 1–28 | Simplify imports | Current 1–34 imports the shared JSON reader and preserves CLI, hashing, data, and plotting dependencies. |
| `study_cooperative_hybrid.py` 29–39 | Simplify frozen JSON reading | Current 35–45 retains canonical equality and temporary-file replacement. Changed inputs still fail before writing. |
| `study_cooperative_hybrid.py` 40–66 | Keep synthetic generation | Current 46–72 retains planted patterns, separate truth, RNG ordering, dimensions and noise checks. All generated confirmation cases match. |
| `study_cooperative_hybrid.py` 67–92 | Keep CSV and TOML export | Current 73–98 preserves round-trip precision, frozen matrix bytes, and TOML reconstruction checks. |
| `study_cooperative_hybrid.py` 93–108 | Keep source records | Current 99–114 preserves the ordered aggregate byte fingerprint and per-file hashes. Their distinct persisted representations have existing consumers. |
| `study_cooperative_hybrid.py` 109–143 | Keep dataset preparation | Current 115–149 retains development/confirmation separation, three independent real matrices, size checks, and fingerprints obtained from actual CSV reloads. |
| `study_cooperative_hybrid.py` 144–194 | Simplify confirmation reading | Current 151–198 reuses the JSON reader. Keep reference configs, explicit independent controls, frozen candidate source and stage-specific stopping settings. |
| `study_cooperative_hybrid.py` 195–218 | Keep trial construction | Current 199–222 preserves copied configs, dataset/arm/seed identities, planted truth, output paths, and source stamps. |
| `study_cooperative_hybrid.py` 219–252 | Remove duplicate marker validation | Current 223–250 preserves source checks, numbered interruption recovery, parent-directory protection, execution, and successful completion markers. Every return passes through the retained reader. |
| `study_cooperative_hybrid.py` 253–286 | Keep trial reading | Current 251–284 checks markers, valid result count, matrix identity, resolved settings and seed, then exports actual terminal outcomes. |
| `study_cooperative_hybrid.py` 287–299 | Simplify identity collections | Current 285–297 creates each identity set once and compares its size against the original sequence, preserving duplicate rejection. |
| `study_cooperative_hybrid.py` 300–350 | Keep quality mathematics | Current 298–347 preserves per-matrix means, equal matrix weighting, paired seed coverage, three declared comparisons, seeded bootstrap, thresholds, and recovery margin. |
| `study_cooperative_hybrid.py` 351–368 | Remove retained capped rows | Current 348–365 counts safety-limited primary outcomes directly. The exported count and success decision match. |
| `study_cooperative_hybrid.py` 369–384 | Keep reference ranking | Current 366–381 preserves average ranks, normalized costs, and deterministic name tie-breaking. |
| `study_cooperative_hybrid.py` 385–402 | Keep pilot rule and CSV export | Current 382–399 retains the distinction between development eligibility and confirmation success, plus explicit CSV field order. |
| `study_cooperative_hybrid.py` 403–464 | Keep study figures and contributions | Current 400–461 preserves the median representative, actual trajectory endpoints, summary values, and accepted guide/migrant counts. Representative data and per-seed contributions retain their validated loading paths. |
| `study_cooperative_hybrid.py` 465–483 | Fix dataset heatmap destinations | Current 462–480 adds the dataset directory. Preserve labels, quality panels, image closure and numeric export destinations. |
| `study_cooperative_hybrid.py` 484–540 | Keep offline presentation | Current 481–537 retains escaped values, unavailable/boolean/numeric formatting, embedded images, provenance and contribution interpretation. |
| `study_cooperative_hybrid.py` 541–573 | Simplify candidate normalization | Current 538–564 uses an explicit arm mapping and carries normalized rows with each analysis. Preserve eligibility and worst-comparison-gain ordering. |
| `study_cooperative_hybrid.py` 574–585 | Remove second normalization | The selected triple already supplies the exact rows used to calculate its analysis. |
| `study_cooperative_hybrid.py` 586–613 | Strengthen package identity | Current 565–593 retains chosen configs and source records, checks the complete package map, and exports analyses without their transient rows. |
| `study_cooperative_hybrid.py` 614–638 | Keep final analysis | Current 594–618 retains confirmation calculations, saved analysis, shared views, and the concise terminal outcome. |
| `study_cooperative_hybrid.py` 639–677 | Simplify saved-input reading | Current 619–657 preserves argument handling, thread limits, frozen source checks, stage setup and input freezing. Reuse the JSON reader for saved inputs. |
| `study_cooperative_hybrid.py` 678–700 | Remove unused future values | Current 658–680 submits a list of futures, preserves incremental sorted summaries, validates complete coverage, and retains the script entry guard. |

The original 141 lines of `test_cooperative_study.py` remain. The file adds 67 lines: the shared pytest import, the three package-change cases, and the two-matrix same-seed heatmap regression. Both regressions exercise real filesystem behavior; the heatmap case executes actual small cooperative searches. The isolated diff contains only the driver and this test file.

### Verification

The 17 pre-edit focused tests passed. The initial package-identity regression failed for the added-file case and passed after comparing complete maps. The heatmap regression then reproduced the separate filename collision and passed after adding dataset directories. The final full suite passed all 491 tests. Another 20 explicit study checks passed, covering frozen inputs, valid and failed searches, numbered recovery, Windows junction protection, exact trial coverage, saved-only analysis, and shared views. Together the final runs exercised all 548 executable driver lines and 350 of 370 conditional bytecode outcomes. Remaining outcomes include compound guard subclauses, exceptional context-manager exits, and paths constrained by consistent dataset truth and PNG-first export order; the coverage report enumerates them. Ruff and the whitespace check passed. [Final suite log](../results/optimizer_simplification/slice_9_suite.log) · [Additional checks](../results/optimizer_simplification/slice_9_guards_final.log) · [Combined coverage](../results/optimizer_simplification/slice_9_coverage_combined.json) · [Package regression before fix](../results/optimizer_simplification/slice_9_red.log) · [Heatmap regression before fix](../results/optimizer_simplification/slice_9_heatmap_red.log)

Both driver implementations, given the same source context and inputs, produced identical definitions for four development matrices, 15 confirmation matrices, 240 development trials, and 1,200 confirmation trials. Generated matrix bytes and fingerprints matched. Both loaded the same 80 saved component/hybrid/control outcomes. Selection from all 160 recorded pilot rows preserved the chosen configuration, primary references, candidate comparisons, normalized rows and analysis exports byte for byte. This compares driver behavior under a common source context; it does not authorize resuming an old frozen study with changed source. Every optimizer package byte is unchanged in this slice. [Equivalence results](../results/optimizer_simplification/slice_9_equivalence.json) · [Source hashes before](../results/optimizer_simplification/slice_9_source_before.json) · [Source hashes after](../results/optimizer_simplification/slice_9_source_after.json)

The saved pilot's comparison and contribution CSVs are unchanged, as are all four quality PNGs. All four dataset-specific heatmaps match isolated exports of their actual selected matrices and runs. All eight embedded PNGs decode successfully, and the viewer's text is unchanged. One heatmap now survives instead of being replaced by a later matrix with the same seed. The original archived source also regenerated the historical confirmation analysis byte for byte and all 30 figures in a disposable output directory, with experiment execution blocked and the original tracked artifacts unchanged. [Current view checks](../results/optimizer_simplification/slice_9_views.json) · [Archived-source log](../results/optimizer_simplification/slice_9_archive.log)

A separate real process-pool CLI smoke run completed eight trial arms. Resume and report-only both succeeded, retaining all 58 saved JSON, CSV and NPZ hashes. The in-process orchestration checks additionally blocked experiment execution during resume and saved-only analysis. These deliberately small runs verify the execution path; the unchanged research outcomes are checked using the saved pilot above. [CLI log](../results/optimizer_simplification/slice_9_cli.log) · [CLI checks](../results/optimizer_simplification/slice_9_cli_checks.json)

## Slice 10 — Final audit and handoff · complete

All ten slices are complete. The final audit reconciles every original line in the 24-file inventory with its earlier disposition and maps every final line back to an unchanged, replaced, inserted or removed range. It also reconciles all 14 changed companion source/test files from the frozen snapshot. The active architecture table and README navigation now name the executing modules and describe the cooperative controller. No optimizer implementation changed in this closing slice. [Line reconciliation](../results/optimizer_simplification/slice_10_line_audit.json) · [Companion audit](../results/optimizer_simplification/slice_10_companion_audit.json) · [Complete project diff](../results/optimizer_simplification/slice_10_project.patch) · [Handoff prose diff](../results/optimizer_simplification/slice_10_handoff.patch)

### Measured simplification

These counts cover the original 23 package modules and active study driver, including retained compatibility and visualization paths.

| Measure | Original | Final | Change |
| --- | ---: | ---: | ---: |
| Source lines | 4,560 | 4,403 | −157 |
| Named functions and methods | 147 | 146 | −1 |
| Lambdas | 18 | 16 | −2 |
| Classes | 20 | 20 | 0 |
| Conditional, loop and comprehension nodes | 723 | 693 | −30 |
| Configuration contract constants | 24 | 24 | Identical |

The reduction is modest: 3.4% fewer lines and 4.1% fewer control constructs. The main gain is the removal of operator-binding layers, duplicate archive rules, redundant readiness/accounting state, repeated validation and repeated study normalization. Supported operator choices and legacy handoff modes remain because their configs, diagnostics and historical artifacts have active consumers. This project makes those retained operations easier to trace; it does not eliminate their scientific choices.

### Final execution paths

| Path | Where to follow it |
| --- | --- |
| Shared input and evaluation | `config.resolved_settings` and the public optimizer validator → `SearchContext.initialize` → `evaluate`: repair, decode, score, count, `offer_best`. The archive copies strictly improving masks. |
| IGA and GA | Thin validated entries → `iga._run_genetic_search` → `genetic_step`: retained elites, mating and parent rates, mutation, admitted child evaluation, survivor provenance, checkpoint and complete-generation stopping. |
| IBA and BA | Thin validated entries → `ba._run_bat_search` → `bat_step`: inertia and guide snapshot, proposal, optional local move, mutation, evaluation, acceptance and acoustics. Accepted positions remain separate from the best evaluated archive. |
| Legacy hybrid | `hybrid.HybridIGAIBA.optimize` → shared schedule, bat sweep and genetic generation → `apply_genetic_handoff`. Required survivor-state policies remain visible in one function. |
| Cooperative hybrid | Hybrid dispatch → separate bat/genetic contexts and streams → component warm-up → bat block, bat-to-genetic transfer, genetic block, genetic-to-bat guide → complete-round stopping and component-derived counters. |
| Saved output | `experiments.run_experiment` → schema-v1 results and manifest → validated numeric loader → shared figures and offline viewer. Study figures separate datasets even when run IDs repeat. |

### Final verification

The regular full suite passed **491 tests**. A separate full run with coverage monitoring also passed **491 tests**, and the consolidated supplementary run passed **103 checks** across all prior slices. Ruff over `src`, `tests` and `scripts` and `git diff --check` passed. These runs exercised **3,354 of 3,359 executable lines** and **1,900 of 2,164 conditional bytecode outcomes**. Monitoring excludes child processes; successful process-pool execution is verified separately by the replay and CLI checks. [Regular suite](../results/optimizer_simplification/slice_10_pytest.log) · [Instrumented suite](../results/optimizer_simplification/slice_10_suite.log) · [Supplementary checks](../results/optimizer_simplification/slice_10_guards.log) · [Combined coverage](../results/optimizer_simplification/slice_10_coverage_combined.json)

All five unexercised lines have explicit dispositions: the abstract optimizer method's failure body, the inactive KEGG module docstring, two imports under `TYPE_CHECKING`, and the defensive non-finite-cost return. On the current float64 path, finite positive weights and minimum dimensions of two bound each size penalty by half the maximum float; clipped correlation and finite dispersion cannot overflow that sum. Maximum-weight examples with both correlation signs remained finite. The guard stays for numeric portability and future changes. The remaining 264 unexercised conditional outcomes are enumerated rather than claimed unreachable; they include short-circuit combinations, exceptional context-manager paths and untested legal options. [Unexercised-line account](../results/optimizer_simplification/slice_10_unexercised_lines.json)

Fresh module-CLI runs for IGA, IBA and the cooperative hybrid succeeded, reloaded and regenerated their views. A disposable saved-only check blocked all six optimizer entry points and CLI execution, verified all 12 embedded images and retained saved-data hashes. Archived-source regeneration again reproduced the historical confirmation analysis and all 30 figures while preserving the original tracked artifacts. [CLI log](../results/optimizer_simplification/slice_10_cli.log) · [Blocked-optimizer view check](../results/optimizer_simplification/slice_10_views.log) · [Archived-source check](../results/optimizer_simplification/slice_10_archive.log)

### Quality against the original baseline

The final source reran **all 80** declared development cases: four matrices × four arms × five seeds. It also reran all **13** short GA, BA, original/tuned/paper-oriented component and legacy-hybrid cases. All **93 deterministic result hashes matched** the original frozen baseline. Comparison removes only run and checkpoint elapsed-time fields; selected indices, objective components, resolved settings, evaluations, stop reasons, deterministic histories, exchange facts and block provenance match.

All 80 primary outcomes retain their cost and planted recovery exactly, and all stop on stagnation with no failed or safety-limited runs. There is **no measured search-quality loss on the declared comparison set**. This demonstrates the intended equivalent cleanup on those cases, without establishing equivalence for every possible input or a new independent confirmation claim. The original confirmation remains tied to its archived source. [All replay results](../results/optimizer_simplification/slice_10_replays/summary.json) · [Replay log](../results/optimizer_simplification/slice_10_replays.log) · [Quality summary](../results/optimizer_simplification/slice_10_quality.json) · [Per-matrix/arm comparison](../results/optimizer_simplification/slice_10_quality.csv)

### Independent review and runnable handoff

A fresh-context reviewer examined the entire frozen-baseline diff, all 24 owned files, changed callers/tests, current navigation and evidence. It independently reproduced the counts, source hashes and line mappings and found no Critical, Important or Minor issues. Its declined-to-judge list is empty. [Independent review](../results/optimizer_simplification/slice_10_independent_review.md)

The normal entry points remain `python -m iga_iba run --config CONFIG --output OUTPUT` and `python -m iga_iba visualize --results OUTPUT`. Use `configs/hybrid_cooperative.toml` for the cooperative hybrid; standalone and legacy configurations remain under `configs/`. README and the active architecture document identify where to read each shared algorithm operation. Source, configs, environment and hashes are frozen alongside the final evidence; the existing checkout and previous research artifacts are preserved. [Final source snapshot](../results/optimizer_simplification/final_source_snapshot.zip) · [Final source manifest](../results/optimizer_simplification/final_source_files.json) · [Environment](../results/optimizer_simplification/final_environment.json)
