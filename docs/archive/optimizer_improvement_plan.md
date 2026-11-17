# IGA, IBA, and Hybrid Improvement Project Plan

> Use Superpowers `executing-plans` for the implementation stages. Record each completed task, decision, and verification command in `docs/archive/optimizer_improvement_progress.md` when implementation starts.

**Goal** Build closer-to-paper IGA and IBA reference variants, then develop an IGA–IBA hybrid that earns its evaluation budget against the strongest available standalone searches.

**Architecture** Keep the existing Python layout, optimizer interfaces, CLI, and saved-result readers. Add named configurations for published rules and test one change at a time against the existing implementations. Use the same evaluator and phase functions across reference, standalone, and hybrid arms so differences can be attributed to explicit settings.

**Tech stack** Python 3.11+, NumPy, TOML, pytest, Ruff, and the existing offline report and plotting modules.

**Specification** The [fidelity audit](../algorithm_fidelity_audit.md) defines the source gaps. The [implementation overview](implementation_overview.md) records the mathematical and data conventions. The [matched-work diagnosis](../../results/hybrid_combination_diagnosis/diagnosis.md) supplies the starting evidence. This plan defines how to test, accept, or retain divergences.

## Global constraints

- Preserve the existing GA, BA, IGA, IBA, and hybrid configurations as runnable references. Previously saved artifacts must still load, and seeded masks, scores, checkpoints, and evaluation counts must match. Timing is excluded from numerical parity.
- Use one shared binary gene/condition representation and `pearson_size_v1` with signed Pearson, `ddof=0`, `m1=1`, `m2=10`, and the current minimum submatrix sizes in the primary comparisons. A change to the scoring rule is a separate scientific experiment. For a crossover or mutation to change the objective used for parent guidance, the experiment must still score its final masks with the common evaluation objective.
- Count initialization, repaired and invalid candidates, repeated candidates, local search, genetic offspring, and restarts. Retained candidates can reuse their stored scores. Charge any intermediate objective call made to decide whether to mutate, accept, or rerank a candidate.
- Freeze datasets, seeds, objective, outcomes, and promotion rules before screening. Keep development, candidate selection, and final evaluation separate. Existing synthetic cases and the CDC15 pilot have already been used for diagnosis and therefore belong to development or regression checks.
- Keep a runnable reference for clear and consequential paper rules even if they score poorly. A slower or weaker rule can stay out of the recommended configuration after a fair comparison. Report the decision and the actual source difference. Missing definitions remain open until we have a defensible interpretation or the authors’ materials.
- The recommended hybrid must run both phases. A schedule that effectively disables one phase belongs among the standalone controls. Until a version passes the promotion criteria, the current hybrid stays the comparison reference and the strongest standalone methods take precedence for performance claims.
- Keep results on the same dataset and objective separate from comparisons across datasets. Release shared convergence, component costs, selected-gene heatmaps, and machine-readable artifacts. Enrichment, external algorithms, and author data availability cannot block the core plan.

## Review focus

1. A paper setting actually reaches the intended code path on a standalone run as well as in a hybrid. A setting in a shared TOML section alone is insufficient.
2. The global-best gate compares with the guide **before** scoring the proposal. Archive policy, guide timing, and bat-position acceptance are independently testable.
3. Any schedule reaches the stated budget exactly or records an explicit, comparable stop reason. A change in evaluation split must not silently change the inertia reference horizon.
4. Bat state follows the intended identity or survivor provenance through handoff. Keep checks for cloning, rejected children, tied scores, partial generations, and archive independence.
5. An apparent hybrid improvement must survive equal total work, per-phase matched-work controls, the stronger standalone on each dataset, and fresh cases. Published results and our benchmark stay separately identified.

## Routes and priority

| Route | What it answers | Decision |
| --- | --- | --- |
| Run the printed Wu rules | Which differences come from our implementation choices? | Mandatory reference. Reproduce clear rules and name the interpretation of ambiguous ones. |
| Improve the same alternating hybrid | Can two components complement each other under the same objective and budget? | Main development route. Approximately 60% of screening and refinement runs go to hybrid allocation, handoff, and refinement. |
| Add ideas from the other papers | Does a specific mechanism help after the main gaps are addressed? | Separate probes, added one at a time. Keep each paper’s full algorithm distinct from a transferred mechanism. |

The synthetic diagnosis found lower mean cost for IBA-only even at the hybrid’s matched bat work. On yeast, most of the gap came from the bat evaluations the hybrid gave up. Stronger standalone IGA operators helped IGA on synthetic cases, yet adding IBA to them hurt at both tested population sizes. Raising adaptive floors, replacing duplicate candidates, and keeping the bat population individually failed to close the original gap. Use these results to prioritize the intervention that changes **when and where** IGA is used. Repeating broad tuning around the original 50/50 design is a lower priority.

## Source decisions to test

| Source mechanism | Reference variant | Candidate improvement and how to decide |
| --- | --- | --- |
| Wu Fig. 7, bat acceptance | Improvement over the global guide before evaluation and `draw < loudness`. | Compare with improvement over the current bat. Hold the archive policy constant in this contrast. Test separately on the same synthetic cases and yeast. |
| Wu Fig. 8, bat sweep | Freeze the guide used to generate proposals through the sweep and publish the best from evaluated candidates at its end. Use an explicit `figure8_position_update` arm for ungated valid position replacement, since Fig. 8 omits an acoustic acceptance branch. | Test immediate guide updates and the Fig. 7 local branch as independent toggles. Report each arm as an interpretation of the given figure. |
| Wu Eqs. (1)–(4), IBA | Printed unnormalized inertia, signed velocity recurrence, V-transfer, then the specified global-best fallback. Flip the chosen proposal bit when the gate fires as a documented interpretation. | Compare with bounded inertia and ordinary proposal bit flips independently. Retain velocity clipping in the first comparison. Add an unclipped arm only with numerical safeguards and a fixture that exercises the difference. |
| Wu Eqs. (6), (10)–(11), Figs. 2–3 and 8, IGA | Inverse-cost roulette, two-point crossover as a concrete multipoint choice, zero-floor adaptive rates, swap/insertion, and no genetic elites. Freeze the current paper-oriented coefficients and declare the parent-fitness timing and flat-fitness fallback. | Test tournament/elite survival, mixed mutation, and genetic refinement around the archive as independent changes before testing bundles. Keep the stronger tuned IGA as a control. |
| Wu Eq. (8), adaptive fitness | Record the missing operational definition of the target optimum for this problem. Use Eq. (16) for the Fig. 8 reference as the figure directs. | Ask for the authors’ inputs or code if an exact reproduction is needed. Any proxy gets an explicit name, definition, and test. It must never use planted truth or a known optimum unavailable during real search. |
| Wu Fig. 8, hybrid schedule | Logistic initialization followed by one IBA sweep and one IGA generation per cycle. Shared binary masks and one best solution. | Compare fixed bat-heavy schedules, stagnation-triggered bursts, and archive-centered genetic refinement. State handoff remains an explicit choice because the paper does not resolve it. |
| Wu Eqs. (14)–(16), scoring | Keep the current pairwise signed Pearson and the declared `ddof=0` interpretation of `σρ`. | Record correlation, dispersion and size penalties separately. Any test of signed versus absolute correlation or different `M1/M2` values runs under a distinct objective ID. |

Source for the Wu rows. [Wu, Wang and Wang, 2025](https://www.nature.com/articles/s41598-025-18326-x)

Classify each difference before experimenting. A **direct match** implements the
printed behavior. An **interpretation** resolves an ambiguity using a recorded
choice. A **deviation** deliberately changes a source rule and needs a measured
reason to enter the recommended config. Flag a change to the encoding, objective,
or role of either phase as a change to the method. Flag combinations of several
operator deviations for a bundle-versus-reference test even when each one
passed on its own. If the resulting algorithm no longer follows Figure 8's
phase schedule, give it a distinct variant name and claim only the mechanisms
it retains. Keep a paper reference runnable throughout.

## Files and interfaces

| Location | Responsibility |
| --- | --- |
| `src/iga_iba/algorithms/base.py`, `ba.py`, `iba.py` | Keep the shared evaluator. Add explicit bat phase policies and observer data to the existing sweep. Separate accepted positions, global guide, and best evaluated result. |
| `src/iga_iba/algorithms/ga.py`, `iga.py` | Reuse one genetic step and shared operator builders. Wire reference IGA and hybrid IGA through the same selectable genetic rules. |
| `src/iga_iba/algorithms/hybrid.py` | Manage the schedule, state handoff, and archive-centered parent selection. Reuse the same phase functions as standalone runs. |
| `src/iga_iba/config.py`, `experiments.py`, `results.py` | Validate settings, resolve them once, identify the selected variant, and verify schedule and budget provenance. Preserve v1 reading and schema for old runs. Use a new result variant for variable schedules and their event accounting. |
| `configs/iga_wu_ref.toml`, `configs/iba_wu_ref.toml`, `configs/hybrid_wu_ref.toml` | Source-oriented references with all interpretation choices spelled out explicitly. Their algorithm IDs use the existing CLI. |
| `scripts/benchmark_optimizer_variants.py`, `configs/optimizer_study.toml` | Run the declared paired cases, preserve each resolved candidate and trial, freeze selection, and emit reports using the existing plotting/report stack. Reuse `scripts/tuning.py` where it preserves fair selection. |
| `tests/test_iga.py`, `tests/test_iba.py`, `tests/test_hybrid.py`, `tests/test_config.py`, `tests/test_results.py` | Extend focused operator, budget, settings, and artifact tests. Keep forensic probes out of production code. |
| `docs/archive/optimizer_improvement_progress.md`, `results/optimizer_study/` | Log evidence and promotion decisions. Store effective settings, manifest, CSVs, original and candidate runs, plots, and the Chapter 3/4 summary. |

The phase contract remains `bat_step(population, bat_state, context, ...)` and `genetic_step(population, context, ...) -> GeneticStepResult`. Optional named policy values preserve legacy behavior when absent. Introduce a small sweep result only if needed to record acceptance and archive changes. Outcome is still `OptimizationResult`. A hybrid phase record adds integer phase ID, outer event, start/end evaluation count, and reason for a scheduled phase. Keep actual counts in the evaluator rather than inferring them from iteration numbers. Use explicit resolved settings and validate that the event intervals cover the budget exactly.

## Milestone 0. Freeze the reference and evaluation protocol

- [x] Preserve the original configurations and manifest the current tuned IGA, tuned IBA, tuned hybrid, and both isolated hybrid phases. Include GA and BA in the final benchmark after verifying reference-only numerical parity on saved examples.
- [x] Make a small replay manifest from the saved numerical artifacts. For synthetic 607 seed 11 and CDC15 seed 11, compare masks, per-checkpoint objective components, and phase counts. Verify legacy budget, full/partial generation boundaries, and old artifact loading.
- [x] Write `configs/optimizer_study.toml` before evaluating changes. Proposed development matrix seeds are 42, 123, 73, 607, 809, 1213, and 1619. Use 42/73/607 × optimizer seeds 0/11/29 for the first screen and the seven matrices × 0/11/19/29 for finalist selection. Freeze one candidate before final tests. Proposed fresh synthetic matrix seeds are 2347, 3011, 4513, 5801, 6619, and 7919 × optimizer seeds 7/17/37/47. Confirm these cases have never been used in project tuning, and predeclare replacement seeds if needed. Use an immutable plan hash or protocol digest for each trial group.
- [x] Keep the current CDC15 subset as a real-data development case. Before selection results are inspected, select at least two fresh, traceable biological matrices from independent experiments or study conditions with documented accessions and provenance. Prefer different studies and report any shared biology. Two disjoint row subsets of one matrix count as one dataset. Record raw/processed fingerprints, ID namespace, missingness/normalization handling and subset rule in `data/README.md`. If author matrices or cluster labels are unavailable, proceed on independent public data and state the scope.
- [ ] Decide materiality before running candidates using the default thresholds below. Log wall-clock worker limits, hardware, and a fixed BLAS thread policy. Estimate runtime from a small run instead of guessing duration.

**Exit evidence** Runnable references, exact replays, dataset and seed manifest, fairness protocol, no new rankings based on the final cases.

## Milestone 1. Resolve the BA acceptance and timing differences first

- [x] Add a test with archive cost `1.0`, current bat cost `2.0`, proposal cost `1.5`, loudness `0.8`, and random draw `0.2`. The current-position gate accepts and Fig. 7 rejects. Add a second case with cost `0.9` and a draw that fails loudness. The bat rejects it, and best-evaluated reporting may still record it only under the declared archive policy.
- [x] Add a two-bat test where the first bat improves the guide and the second proposal exposes the guidance used. Immediate mode uses the new guide and frozen-sweep mode uses the old guide. Ensure `global_best` references the guide used for that decision, never the already-updated best-evaluated score of the same candidate.
- [x] Add validated policies `acceptance = current_bat | global_best | valid_replace` and `guide_update = immediate | end_of_sweep`. Keep legacy defaults and independent best-evaluated logging. In frozen mode select the lowest valid guide at the boundary and use the older on ties. Document Fig. 7 plus Figure 8 interpretations separately. `valid_replace` is for the Fig. 8-only reference and keeps the current position when the proposed score is invalid. Paper references declare whether an evaluated but rejected candidate contributes to the search guide. Start the one-factor gate comparison with the best-evaluated guide policy in both arms. Run an accepted-only guide sensitivity only if the distinction changes the recommendation.
- [x] Test and replay at fixed population 16 and fixed paper inertia denominator. Add the four gate × timing cells (`current_bat` and `global_best` crossed with both timing modes) on the same path, plus the explicit Fig. 8-only reference. A common denominator is set in config independent of the reachable number of sweeps. Use matched initialization, genetic bundle, and repair in all four cells. Clone the old configuration at the same experimental horizon if the new budget demands a larger ceiling.
- [x] Record gate disagreements, accepts/rejections, improvements in accepted state, best-evaluated improvements, and same-sweep guide changes. Separate what follows directly from the printed diamond from what the full rerun establishes.

**Exit evidence** Gate and timing tests pass, saved legacy histories replay, and an acceptance table and phase-aware convergence plot show which rule impacts our results.

## Milestone 2. Build and test paper-oriented standalone IBA and IGA

### IBA

- [x] Move or expose the best-guided mutation callback so that standalone IBA and hybrid IBA invoke the same implementation and random draws. A probability-zero probe must produce the guide mask under Eq. (4), while ordinary mutation at zero leaves its proposal unchanged. Test those endpoints and a mixed vector with controlled draws.
- [x] Expose `paper_arctan` and bounded `arctan_decay` in both entry points. For `w_max=1`, `w_min=0.25` test the paper endpoint `1 - 0.75*atan(4)` and the normalized endpoint `0.25`. Ensure the phase-only hybrid reproduces standalone IBA’s mask and numerical history under identical source settings, initializer, and stop conditions.
- [ ] Freeze a Wu reference using printed inertia, best-guided mutation, Logistic initialization as a declared common initializer, and the selected Fig. 7/8 interpretation. Keep review-derived BA separate. Test inertia and mutation individually before any tuned IBA bundle. Evaluate clipping and the sparse local branch only after the gate/timing contrast.
- [ ] Select an improved IBA using the predeclared rule. Record characterization cases where it loses. Do not call a variant density-based BA when it lacks R2’s mechanisms.

### IGA

- [ ] Share the paper-oriented genetic operator builder across standalone and hybrid. Test that a best-fitness parent with a genuinely non-flat population gives zero adaptive crossover and zero mutation for its own child. With tied valid fitness, return the configured base rate and record the fallback. Confirm identical roulette probabilities, two cuts, per-offspring mutation gate, and matched behavior when IBA is disabled.
- [x] Freeze a reference with inverse-cost roulette, swap/insertion, two-point crossover, no elites, Logistic initialization, and the literal nondegenerate rate equations. Use declared starting values `k1=0.70`, `k2=0.80`, `k3=0.075`, `k4=0.10`, not a claim about the authors’ unpublished parameters. Keep initialization selectable for matching the current uniform standalone.
- [ ] Test `elite_count` of `0,1,2` and an archive-parent policy independently. Test one mutation contrast that changes cardinality: a small per-child chance of one gene or condition add/remove, respecting minimum dimensions with one scored candidate per successful operation. Keep branch probability semantics explicit. A per-bit probability and per-child probability are different knobs. Retain the prior positive-floor and duplicate replacement results as controls rather than rerunning them blindly.
- [ ] Freeze the stronger reference and empirical choice for IGA. Compare the published operator bundle and the tuned standalone as separate arms. Do not rank raw costs computed under different objectives.

**Exit evidence** Two standalone reference configs run through the normal CLI, phase-only parity passes, and selection records identify which deviations have evidence behind them.

## Milestone 3. Make the hybrid budget and handoff explicit

- [x] Freeze an original alternating reference at the same total budget and the same numeric inertia denominator as its controls. Separate `max_generations` as a stop limit from `inertia_horizon` where the schedule can change the reachable bat sweeps. With paper inertia, use the declared fixed reference denominator and validate every permitted sweep. Legacy configs keep their existing interpretation.
- [x] Add a fixed scheduler over existing phase functions with `bat_sweeps_per_iga = 1, 3, 7`. For population `P` and `E` genetic elites, one cycle costs `kP + (P−E)` after initialization, so compute and report actual shares. Verify final partial phases never overrun the cap. Use the actual phase budget for matched standalone controls, including partial last generations.
- [x] Compare three handoffs before combining them with alternative operators. Keep the same population slots, preserve state only for proven survivors and initialize new slots, or retain the bat population while IGA can update the shared archive. Add a fourth small-injection arm only if the previous traces suggest it: at most two strictly better, distinct children replace the corresponding worst accepted bats in deterministic cost/index order, with fresh bat state. Use existing saved evaluations for all replacements. A child equal to a prior mask is not automatically its source survivor.
- [ ] Trace every phase with start/end work, accepted and evaluated costs, unique/repeated masks, invalid candidates, improvements, and best source. Track best mask before and after a handoff. For standard comparisons count all requests as before. For a duplicate-suppression arm, use the same proposal-attempt budget, charge skipped repeated proposals as attempts, and additionally report actual objective calls. If evaluating a separate matched-actual-call protocol, cap attempts at `2 ×` the scoring budget, report both counts, and keep its results out of the primary table.
- [ ] Add saved-event fixtures with early stop, skipped phase, budget exhaustion inside IBA or IGA, and truncated history. Validate monotonically increasing work, correct phase totals, dataset fingerprints, and completed schedule or explicitly declared stop reason. Require that v1 saved artifacts still regenerate the original shared report.

**Exit evidence** One experiment runner can reproduce fixed alternation and match both phase workloads precisely. Figure 8 stays runnable while alternative handoff and budget schedules are independently testable.

## Milestone 4. Develop the most promising hybrid

Use the best-supported IBA and IGA settings from Milestone 2 as starting candidates. Use a small staged search and always include the original hybrid, the strongest standalone from each family, and the best of independent matched-work IBA and IGA on the same initial population as a coordination control. Account for initialization once in the independent control only when the same evaluated initialization is actually shared or proved identical from the saved masks and scores.

- [x] **First test allocation.** Compare the fixed 1:1, 3:1, and 7:1 schedules. Rank at 2,000 evaluations on development cases and carry forward the top two allocations, including the initial 1:1 as a reference even if it ranks last. At 5,000 evaluations, add a stagnation schedule that triggers one IGA generation after eight IBA sweeps without an archive improvement, with a four-sweep cooldown. Use a deterministic budget reservation measured in proposal attempts so IGA receives 5–30% of the post-initialization budget on eligible full runs. Validate these bounds and the forced final, possibly partial, genetic burst. If the run budget cannot support both phases, reject that schedule or use the separately named smoke case.
- [x] **Then test what IGA refines.** Compare current population-only parents with one archive parent and one distinct roulette-selected donor. If no positive-weight distinct donor exists, use the declared mutation-only fallback and record it. Keep crossover as an actual recombination step whenever a donor is available. Compare original permutation mutation against a mixture with one feasible add/remove or same-segment swap. For a one-bit edit, choose gene and condition segment with equal probability first, then uniformly among eligible coordinates, with an explicit fallback to the other segment if needed. This avoids selecting a condition edit rarely just because the real matrix has many more genes. Evaluate at most one final candidate per child. Report distance to archive, valid novel candidates, and gain per charged phase evaluation.
- [x] **Then validate handoff.** Cross the top two allocation settings with at most two handoffs that delivered net benefit in Milestone 3. Retain the original handoff as a control. Record whether gains come from direct IGA improvements, the following bat proposals, or both. A lower duplication rate alone is insufficient for promotion.
- [x] **Retune only active knobs.** Shortlist fixed and triggered schedules on 2,000/5,000-evaluation development runs. Use 10,000 for final training selection. Start with population sizes 16, 32, 50, bat share and cooldown, permitted number of inserted children, and mutation probabilities. Use declared feasible grids or deterministic samples. A practical cap is 12 new hybrid bundles per stage and three finalists. Reevaluate the same frozen references at every stage. Reserve the fresh final cases for the single selected hybrid per family and the frozen controls.
- [x] For the best hybrid and matched controls, show both comparisons. First, compare equal total attempts. Standard arms also match actual scoring calls. A duplicate-suppression arm reports the difference and receives a separate matched-actual-call comparison only if it reaches the cap within its attempt limit. Second, compare with standalone prefixes or exact-budget reruns at the number of bat/genetic evaluations used by the hybrid. If the hybrid gains over the matched-work control but loses with equal total budget, quantify the opportunity cost. If it loses even at matched work, treat the coordination as unproven and inspect the handoff and next-sweep proposals.

**Exit evidence** One frozen candidate, complete paired development tables, and a mechanistic explanation that distinguishes extra useful work from population disruption or budget displacement. If no candidate outperforming the stronger standalone emerges, keep the best hybrid as experimental and report that outcome.

## Milestone 5. Evaluate ideas from the other papers in priority order

These are separate extensions to the Wu-style candidate. They are optional for the first recommended release and each receives a one-factor ablation. Include the following in the project source coverage even when an experiment is deferred.

| Priority and source | First test | Scope of fidelity |
| --- | --- | --- |
| 1. Bi et al., SBAGO, §III and Algorithm 1 | Try persistent per-bat learned guidance and replacing only stalled guides. Store previous personal/global masks, combine them with a declared binary operator, and count any scored exemplar. Keep the shared archive and compare with the strongest hybrid from Milestone 4. | This is a binary adaptation of SBAGO’s exemplar idea. Full SBAGO also uses continuous crossover/mutation and linearly decreasing inertia. Build a separate continuous reference only if a direct claim about Algorithm 1 is needed. [Bi et al.](https://www.ieee-jas.net/article/doi/10.1109/JAS.2022.105695) |
| 2. Al-Asadi and Al-Mamory, §§4.1–4.3 | Try one budgeted stagnation-triggered restart first. Compare an ordinary restart with a declared Logistic/Tent-driven proposal. Attempt density-informed two-pool initialization only after defining what is clustered, Hamming/latent distance, noise handling and the two-pool scoring cost. | A restart or chaotic bit sampler alone does not implement the density-based algorithm. Keep a separate variant and description for any binary adaptation. [Al-Asadi and Al-Mamory](https://journal.iberamia.org/index.php/intartif/article/view/1100) |
| 3. Galindo-Hernández et al., OAEVOB, Algorithm 2 | Compare support for guided gene/condition add/remove, then optionally test an explicit overlap-control threshold. Define whether overlap is over cells or identifiers and separate search-time redundancy from synthetic recovery metrics. | Feature probes use our binary encoding and objective. A full comparator needs the paper’s integer representation, SBX, VEt, ACV, online adjustment, and a multi-bicluster result. Use an author implementation if obtainable and reproducible. Compare it in a separate multi-output protocol. [Galindo-Hernández et al.](https://academic.oup.com/bib/article/26/1/bbae681/7941742) |
| Background. Shehab et al. | Use the review to document the binary BA lineage and local/global control terminology. | The review describes multiple BA variants. It does not define a fifth implementation target. [Shehab et al.](https://link.springer.com/article/10.1007/s11831-022-09817-5) |

- [ ] For any promoted extension, rerun the same development selection protocol before the final benchmark. Limit this milestone to the single strongest extension per source during screening. Assign each full-implementation proposal a distinct scope and reference fixture before coding.
- [x] Record experiments to skip because of unavailable inputs or an incompatible objective, and the specific evidence required to revisit them. Keep three labels distinct in the report: direct reference, source-inspired adaptation, and source reviewed only.

## Milestone 6. Final benchmark and promotion

Completed 2026-11-16. Both budgets fail candidate promotion. The final
comparison includes original IBA, which was absent from the development
standalone screen. See [final results and limitations](optimizer_final_summary.md)
and the [artifact audit](../../results/optimizer_study/final_holdout/artifact_audit.json).

- [x] Freeze all finalist settings before opening final outcomes. Compare GA, BA, original and tuned IGA/IBA, original hybrid, the stronger selected IGA/IBA, source-oriented controls, and the candidate hybrid as practical. Always include the original hybrid and the strongest standalone from each family. Run 10,000 evaluations on paired cases. Add a 20,000-evaluation sensitivity only after the 10,000-evaluation analysis is frozen. Include the strongest controls at both caps.
- [x] For every dataset report mean/median and spread, paired cost differences, wins/ties/losses, and objective components. Aggregate datasets with equal weight so a dataset with more seeds cannot dominate. Use paired dataset-level bootstrap (10,000 deterministic resamples) for synthetic uncertainty, and report all real-matrix effects if the number of independent studies is too small for a meaningful interval. Leave exact `1e-12` ties in the raw counts. Discuss meaningful effect size separately.
- [x] Compare on synthetic truth using cell-Jaccard and selected dimensions. On real data, report per-matrix objective cost, coherence, size and coverage, runtime, and stability across seeds. Include FMI, ARI, silhouette, or DBI only after defining a valid ground-truth or partition protocol. Keep KEGG as a downstream analysis with original gene IDs, an eligible background and adjusted p-values. An enrichment result cannot replace the primary comparison.
- [x] Record two timing views. Search timings include proposal handling and objective calls, exclude preprocessing and plotting, and use the same machine/thread policy. A small serial matched test excludes optional diagnostic observer overhead. Label wall time from a parallel tuning pool separately. Where runtime or memory is claimed, include the dataset size, hardware and repeated measurement protocol.

### Proposed promotion rule

The following thresholds are engineering defaults for this plan and must be frozen before outcomes are seen. For each dataset, compare candidate mean cost across paired seeds with the lower mean of the applicable frozen standalone/reference comparators. For a given comparator, compute relative gain `(reference cost − candidate cost) / reference cost`; express it as a percentage and average across datasets within each domain. Choosing the lower reference mean is a conservative benchmark, computed across seeds within each matrix, never a per-seed oracle. Also show results against each reference individually.

| Decision | Evidence required |
| --- | --- |
| Recommend a faster or better IGA/IBA | At least 1% mean relative cost improvement over the incumbent in the declared target domain, with a positive lower bound of the paired interval where supportable. On each available other domain, mean regression at most 2%, and no real matrix more than 5% worse. Mean synthetic cell-Jaccard may fall by at most 0.02 absolute relative to the incumbent. Report any speed tradeoff. |
| Prefer the closer-to-paper standalone | If performance is practically tied, favor the more faithful rule when the paired confidence interval fits within a predeclared ±1% equivalence band where sample size supports it, and there is no material runtime, recovery, or stability regression. A nonsignificant result alone is insufficient for an equivalence claim. |
| Claim a hybrid performance advantage | The candidate must improve over the current hybrid and the stronger standalone benchmark by at least 1% mean relative cost in the declared target domain. Confirm with a positive paired interval where enough independent cases exist. Apply the same 2% domain, 5% real-matrix, and 0.02 Jaccard margin relative to the stronger comparator. For a broad biological claim require independent replicated real datasets. With too little evidence, report a bounded pilot result. |
| Keep the closer paper variant as a reference | If the printed rule loses materially or has uncertain benefit, preserve its result and runnable configuration. Keep the stronger existing rule as the default and list the exact difference with paired evidence. Apply the same rule to experiments inspired by R2/R4/R5. |

Any deployment or default change needs the complete comparison and reproducible artifacts. On a failed or inconclusive result, still finish the study and preserve the paper reference, strongest tested variant, and the cause supported by the matched-work comparisons. A superiority claim is an experimental outcome, not a completion requirement.

## Milestone 7. Finish the assignment artifacts

- [x] Run operator-level tests first, then the full suite and checks below. Rebuild a report from saved results without invoking the optimizer. Verify that figures and heatmaps display offline and show the correct dataset, method, objective and seed.
- [x] Write a concise decision table for Chapter 3. For every paper mechanism list source equation/figure, exact implemented rule, evidence, and whether the output uses it as a reference, keeps it in the recommended variant, or defers it.
- [x] Export Chapter 4 convergence by attempted and scored evaluations, paired cost and recovery tables, real-data heatmaps with selected gene IDs, phase budgets, runtime, and duplicate/novel/improvement rates. Include an evidence table for cases where hybridization helped or hurt compared with matching work. Save per-run TOML/JSON/CSV outputs and plot PNG/SVG with the same labels.
- [x] Update `README.md` with normal Windows run and visualize commands and a link to the comparison. Keep the tuned original configuration reproducible. Export a new recommended config only when a variant passes its promotion gate.
- [x] Inspect saved artifacts for accidental missing or mismatched dataset fingerprints, objective weights, schedules, phase budgets, selected IDs, and effective parameter values. Explicitly report any fidelity questions that require the authors’ datasets, labels, MATLAB settings, or code.

```powershell
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m ruff check src tests scripts
.\.venv\Scripts\python.exe -m ruff format --check src tests scripts
.\.venv\Scripts\python.exe -m compileall -q src scripts
git diff --check
```

**Execution order** Milestones 0–2 establish clean controls. Milestones 3–4 receive the main engineering and benchmark effort. Milestone 5 probes only mechanisms that have a defined question and can be assessed within the common budget. Milestones 6–7 freeze, verify, and report the outcome, including a decision to retain the current algorithm if the new candidate falls short.
