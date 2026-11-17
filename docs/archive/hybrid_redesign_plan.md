# Cooperative IGA–IBA Implementation Plan

> **For agentic workers:** Use Superpowers `executing-plans` to implement this plan task by task. Track completed steps with the checkboxes below.

**Goal** Build a simple cooperative hybrid and establish whether exchanging solutions improves completed-run bicluster quality over standalone IGA, standalone IBA, and independent execution of both.

**Architecture** Keep two persistent populations and two random streams. Exchange one good candidate in each direction per round, using IGA population insertion and IBA archive guidance. Reuse the current phase functions and normal CLI, then run a small development screen followed by a frozen confirmation study.

**Tech stack** Python 3.11+, NumPy, the existing TOML configuration, pytest, Ruff, Matplotlib, and the offline HTML report stack.

**Spec** [hybrid_redesign_design.md](hybrid_redesign_design.md). The [research study](hybrid_redesign_study.md) records the supporting literature and earlier interventions.

## Global requirements

- Final quality and useful cooperation determine success. Each method has its own stopping and population settings.
- Use `pearson_size_v1`, `m1=1`, `m2=10`, and `variance_epsilon=1e-12` for the primary comparisons.
- Resolve the new candidate's base mutation probabilities as `1 / (G + C)` for each actual matrix.
- Keep component state persistent and copied masks independent across transfer boundaries.
- Complete exchange operations using existing scores from the same data and objective.
- The public algorithm is `hybrid`, the new schedule is `cooperative`, and the variant is `cooperative_iga_iba_v1`.
- Defaults proposed for the pilot are 50 bats, 32 genetic individuals, 10 bat sweeps and 5 genetic generations per round, and 10 stagnant rounds before hybrid termination. Standalone patience starts at 50 steps. Freeze final settings after the pilot.
- Follow the existing simple `docs/`, `configs/`, `scripts/`, and package structure. Put the new controller in `algorithms/cooperative.py` and the study driver in `scripts/study_cooperative_hybrid.py`.

## Review focus

1. Exchange disabled must keep archives private. A combined best used for display must never become a hidden guide. Slice 2 pins this behavior.
2. Transfers must copy masks, handle duplicates, ties and invalid scores, and preserve every bat's state. Slice 2 pins these boundaries.
3. Natural stopping must observe complete steps or rounds and accumulate small improvements correctly. A safety interruption must retain the best result and a truthful stop reason. Slices 1–3 cover this.
4. Existing saved results and configured runs must retain their numerical behavior when new options are absent. Slices 1 and 3 cover replay and round-trip checks.
5. Study decisions must use independent matrices, the frozen comparator IDs, and exactly three primary comparisons. Slice 4 pins the inferential calculation and restart behavior.

## Slice 1 — Natural stopping through existing standalone entry points

**Files** Modify `src/iga_iba/algorithms/base.py`, `ga.py`, `ba.py`, `config.py`, and `results.py`. Extend `tests/test_search_state.py`, `test_iba.py`, `test_iga.py`, `test_config.py`, and `test_results.py`.

**Interface** Add `StagnationTracker(patience: int)` in `algorithms/base.py`, with `update(best_cost: float | None) -> bool`. Its state consists of the last significant improvement and the number of subsequent stagnant complete steps. The tolerance is the fixed `1e-6 * max(1, abs(anchor))` convention from the design. Add optional `[search].stagnation_patience` and propagate it through resolved settings for standalone IGA and IBA. Successful natural stops use `stop_reason="stagnation"`.

- [ ] Add regression tests for first valid score, no valid score, patience boundaries, unchanged scores, and small cumulative gains. With patience 2 and anchor 1.0, costs 0.9999996 and 0.9999988 must reset stagnation on the second update because their accumulated improvement exceeds the threshold.
- [ ] Run these focused tests and confirm the new behavior is absent before implementation.
- [ ] Add the tracker and invoke it after complete genetic generations or bat sweeps. Use the existing result metadata override for the stop reason. Keep the declared inertia horizon fixed during a run.
- [ ] Teach configuration and saved-result validation about optional standalone stagnation. Reject booleans and nonpositive patience. Preserve all configured generation and evaluator safety stops.
- [ ] Verify the normal `run_experiment()` path, then replay one saved original IBA run and one saved IGA run with the option absent. Compare best masks, costs, and checkpoints, excluding elapsed time.

Run focused checks with `python -m pytest tests/test_search_state.py tests/test_iba.py tests/test_iga.py tests/test_config.py tests/test_results.py -q` using the project virtual environment.

**Deliverable** Existing standalone IGA and IBA can finish on stagnation and save readable results through their current entry points.

## Slice 2 — Persistent populations and explicit exchange

**Files** Create `src/iga_iba/algorithms/cooperative.py` and `tests/test_cooperative.py`.

**Interfaces** Implement `CooperativeIGAIBA(Optimizer).optimize(data: ExpressionData, *, seed: int) -> OptimizationResult`. Its input is the resolved cooperative settings dictionary described in the spec. Reuse `Population`, `SearchContext`, `BatState`, `bat_step()`, `genetic_step()`, and the existing operator callbacks.

Use two small transfer functions in this module.

- `offer_to_archive(context: SearchContext, mask: Mask, score: ObjectiveScore) -> bool` copies a strict valid improvement and reports acceptance.
- `offer_to_genetic(population: Population, context: SearchContext, mask: Mask, score: ObjectiveScore) -> tuple[bool, bool]` reports population insertion and archive improvement separately. The lowest index resolves tied worst-member scores. Invalid members rank worse than valid members.

- [ ] Add tests showing strict archive improvement, score reuse, mask-copy isolation, duplicate rejection, tied scores, and invalid recipients. Verify that transfer itself performs no objective call.
- [ ] Add a deterministic step-fixture test in which an IGA improvement becomes the next bat-block guide. Confirm the exact bat positions, velocities, loudness, and pulse arrays survive the transfer.
- [ ] Add an exchange-disabled fixture where IGA finds a better mask but IBA's private archive and next guide remain unchanged. The returned combined output should still contain the best result from either component.
- [ ] Implement independent contexts and RNG streams. Initialize both populations, then execute complete rounds in the order specified by the design. Preserve each context's archive and population between rounds.
- [ ] Implement round-level stagnation, monotone combined history, aggregated actual counters, and the existing safety guard. Check the guard before every phase and use `limit_evaluations()` to handle a partially available step. An interrupted round must not advance stagnation.
- [ ] Test both populations evaluating only invalid masks, exhaustion during initialization, interruption during either phase, and a valid best found before interruption. Use the existing no-valid-result error when neither component ever finds a valid mask.
- [ ] Run `python -m pytest tests/test_cooperative.py -q` and a tiny direct-call smoke experiment on the existing synthetic generator.

**Deliverable** A directly callable cooperative optimizer with real IGA-to-IBA and IBA-to-IGA information flow and a working exchange-disabled control.

## Slice 3 — CLI integration, saved results, and visible contributions

**Files** Modify `src/iga_iba/algorithms/hybrid.py`, `config.py`, `experiments.py`, `results.py`, `plots.py`, and the existing HTML renderer as needed. Create `configs/hybrid_cooperative.toml`. Extend `tests/test_cooperative.py`, `test_config.py`, `test_results.py`, `test_module_interfaces.py`, and `test_plots.py`.

**Interfaces** Add `resolved_cooperative_settings(config: dict, shape: tuple[int, int] | None) -> dict` and `validate_cooperative_settings(settings: Mapping[str, object], shape: tuple[int, int] | None = None) -> dict` in `config.py`. Resolve independent component population sizes and operator settings. Route cooperative configurations before the legacy shared-population validator and scheduler. Add `_validate_cooperative_history(result: OptimizationResult, shape: tuple[int, int]) -> None` in `results.py`.

- [ ] Add a config fixture with bat population 50 and genetic population 32. Assert the resolved sizes, shape-dependent rates, fixed bat horizon, and the ordinary public `hybrid` algorithm label. Cover missing or invalid round settings, unsupported combinations, and the minimum initialization allowance of both populations together.
- [ ] Implement `schedule="cooperative"` dispatch from `HybridIGAIBA.optimize()` and the cooperative configuration path. Resolve the bat horizon and component step bounds using the formulas in the design. In `experiments.py`, resolve and save the cooperative fields through that path rather than applying the legacy hybrid operator-default update blindly.
- [ ] Save per-component counters, round/phase checkpoints, combined `population_capacity`, component settings, RNG stream conventions, and exchange records. Each exchange record contains round, direction, fingerprint, score, receiver best before/after, and separate population/archive acceptance flags. The next bat-block record contains its starting guide fingerprint and score before/after.
- [ ] Add the dedicated cooperative result validator. Validate monotone combined counts and cost, independent component settings, actual population capacity, phase totals, interrupted rounds, and the final winner. Validate exchange records as recorded facts. Recognize block-level associations in the contribution labels.
- [ ] Verify save/load/visualize round trips, new and old standalone stagnation records, and existing hybrid artifacts. Keep source components importable without loading Matplotlib.
- [ ] Run the normal CLI commands from the design against a fresh smoke output directory. Inspect the saved config, selected IDs, heatmap, and report. Confirm the report can be rebuilt from artifacts with optimizer entry points blocked.

**Deliverable** A usable candidate accessible through the normal run and visualization commands, with auditable exchange contributions.

## Slice 4 — Small quality-focused study and report

**Files** Create `scripts/study_cooperative_hybrid.py`, `configs/cooperative_study.toml`, and `tests/test_cooperative_study.py`. Reuse existing plotting and experiment helpers.

**Interfaces** The script exposes `--stage development|confirmation`, `--output PATH`, `--resume`, and `--report-only`. Implement `build_trials(study: dict, stage: str) -> list[dict]` and `summarize_quality(rows: list[dict], primary_refs: dict[str, str]) -> dict` in that script. Add `make_study_synthetic(pattern: str, shape: tuple[int, int], noise: float, seed: int) -> tuple[ExpressionData, list[Bicluster]]` for the confirmation generator defined in the spec. Saved trials carry explicit arm, dataset ID, configuration, seed, and matrix/configuration fingerprints.

- [ ] Build the four essential arms, with distinct exact-component and stronger standalone references included when necessary. Record each arm's independent stopping settings. Use the fixed development seed proposal `[0, 11, 29, 37, 47]` for the initial screen.
- [ ] Add tests where a stopped arm has a different evaluation total and trajectory length. The report must use its actual final score and endpoint. It must distinguish an exchange-disabled combined result from a pure IGA or IBA result.
- [ ] Implement artifact-backed resume, failure records, and report-only execution. Reuse completed runs only after input and configuration fingerprints match. A resumed result must pass ordinary score and result validation.
- [ ] Implement the study-only synthetic generator. Save its matrices as CSV inputs and its planted blocks in a separate evaluation sidecar. Compute recovery in the study driver using the existing cell-Jaccard calculation, taking the maximum over declared blocks. Test seed replay, randomly placed blocks, identical recovery rules across arms, and that truth never enters solver configuration.
- [ ] Implement the development reference-selection rule from the spec, then persist exactly one primary IGA ID and one primary IBA ID before confirmation.
- [ ] Add a numerical fixture where many seeds on one matrix favor the hybrid and most independent matrices do not. Assert equal matrix weighting and recovery margins calculated separately against IGA and IBA. Verify exactly three primary contrasts and Bonferroni lower bounds at `0.05 / 3` from 10,000 matrix resamples with seed 1207. Supporting control IDs must not silently change this family.
- [ ] Generate one offline report with endpoint distributions, per-dataset gains, wins/ties/losses, recovery, correlation components, selected sizes, representative heatmaps, and contribution tables. Use separate convergence panels or each arm's true horizontal coordinates. Mark actual endpoints.
- [ ] Verify report regeneration with optimization disabled. Run `python -m pytest tests/test_cooperative_study.py tests/test_cooperative.py tests/test_plots.py -q`.

**Deliverable** A study that answers whether final quality and cooperation improve, with readable shared figures and reproducible numeric exports.

## Slice 5 — Development pilot and candidate selection

**Files** Use `configs/cooperative_study.toml` and `results/cooperative_hybrid/development/`. Record the decisions in `docs/archive/hybrid_redesign_progress.md` when execution begins.

- [ ] Run the candidate and controls on already inspected synthetic and real matrices. Screen the three round configurations 10/5, 5/5, and 10/10. Preserve each tested configuration and its actual endpoint.
- [ ] Inspect distinct genetic offspring, accepted transfers, final cost gains, planted recovery, and the difference from exchange disabled. Review cases with beneficial direct genetic updates and cases with later bat gains.
- [ ] Repeat representative cases with doubled stopping patience and a larger declared horizon. If conclusions change materially, settle stopping during development and rerun the candidate and controls under their recorded rules.
- [ ] When a specific failure remains, test one matching remedy from the design. Select donor diversity for collapsed parents, one weak-bat immigrant for alternatives blocked by archive-only transfer, or segment-aware crossover for lost parental differences. Record its exact mechanism before adding code and its targeted regression check. Avoid combining several untested remedies in one candidate.
- [ ] Choose the smallest candidate that improves the development quality and cooperation comparisons. Freeze its settings, the two primary standalone references, stopping rules, success criteria, and source hash. If no candidate qualifies, record the unresolved mechanism and revisit the simpler pipeline before starting confirmation.

**Deliverable** One frozen hybrid candidate and credible frozen standalone references, with an experimental reason for every selected cooperation rule.

## Slice 6 — Independent confirmation and report-ready conclusion

**Files** Finalize `configs/cooperative_study.toml`. Save `results/cooperative_hybrid/confirmation/`, `docs/hybrid_redesign_results.md`, and the concise final method description.

- [ ] Assemble the 12 new synthetic matrices and three unused yeast GEO series specified in the design. Validate each matrix's finite values, IDs, gene and condition selection, planted masks where applicable, and source fingerprints. Confirm these matrices were absent from the earlier studies. Freeze exact accessions, matrix seeds, and the 20 optimizer seeds before evaluating the candidate.
- [ ] Run all frozen arms using their own stopping settings. Resume recoverable interruptions through the study driver. Resolve safety-limited searches before describing them as completed searches.
- [ ] Compute the three primary comparisons, adjusted lower bounds, dataset-level wins, and recovery margin from the frozen protocol. Report all biological effects individually and inspect the worst cases.
- [ ] Confirm that exchange is accepted and that the contribution table describes actual score improvements. Use exchange-disabled outcomes to assess the aggregate value of interaction.
- [ ] Rebuild the complete report from saved outputs. Inspect figures, endpoints, heatmaps, contribution labels, and linked tables. Run the full existing test suite once after the final code changes, followed by Ruff and the diff whitespace check.
- [ ] Write the conclusion against the specified acceptance criteria. A successful conclusion states that the cooperative hybrid improves final bicluster quality over both standalone references and that solution exchange contributes to the gain on the evaluated independent cases. Tie the numerical claim to the objective, recovery results, and datasets.

**Deliverable** Independent evidence for the hybrid's quality and cooperation, a runnable method, and a concise report section describing the actual scientific result.

## Completion check

The final handoff includes the runnable configuration, completed study manifest, numeric exports, shared offline report, method description, and explicit success decision. The progress log identifies completed slices and their verified outputs. Proposed pilot settings become final settings only when the development record establishes the choice.
