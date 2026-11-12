# Execution ledger â€” plan: docs/hybrid_implementation_plan.md

- Workspace: inline, preserving the existing uncommitted implementation; source/test backup and 18 seeded numerical snapshots: `C:\Users\hgtfh\AppData\Local\Temp\hybrid_before_2nyd5jap`.
- Pre-flight: Tasks 1â†’2 share population/evaluator; 2â†’3 share phase functions and survivor indices; 3â†’4 share phase histories and nested settings; 4â†’5 share persisted artifacts. No conflicting interfaces.
- Ruling: latest user request prioritizes the published Fig. 8 over the old plan's tuned defaults. Hybrid defaults use Logistic initialization, roulette, two-point crossover, zero-floor adaptive rates, and swap/insertion mutation. Existing standalone defaults stay unchanged. Cost if wrong: different seeded search trajectories from the originally planned tuned hybrid.
- Ruling: implement printed Eq. (2) as a separate `paper_arctan` schedule, keeping normalized `arctan_decay` available. Its horizon is configured max_generations as printed, even if the evaluation cap stops early; weights may fall below inertia_min. Cost if wrong: the paper may have intended a normalized formula.
- Ruling: swap/insertion act on the entire chromosome, matching Fig. 3 (no unpublished segment boundary restriction); choose swap or insertion with equal probability after a per-offspring mutation gate. Paper does not specify this choice or the mutation-fitness timing; use saved parent fitness to avoid uncounted evaluations. Cost if wrong: the authors may have used different mutation frequencies.
- Ruling: retain survivor bat state and reset new offspring's state, with an independent best-evaluated archive. Paper omits bat-state handoff. Cost if wrong: different acoustic/velocity dynamics from the authors' unpublished code.

## Progress

- Setup: inspected primary paper PDF, Eqs. (1)â€“(4), (6), (10)â€“(12), (16), Figs. 2â€“3 and 7â€“8. Baseline captured before source changes.

- Task 1: complete. New shared-state tests first failed for missing SearchContext; after extraction, evaluator tests and optimizer suites pass. Repair/scoring instrumentation moved to base.py.
- Task 2: complete. Genetic provenance test first failed for missing genetic_step. Shared generation/sweep functions preserve the 18 pre-change snapshots exactly; 122 focused tests passed before hybrid work.
- Task 3: core complete. Hybrid controls, provenance reconciliation, partial budgets 6/7/12/13/16/17, and one-phase numerical parity pass. New controls and paper formulas first failed before implementation.
- Task 4: in progress. Runner initially failed on unregistered hybrid. Phase-total tampering test then failed because validation was absent; conditional saved-artifact validation added.
- Ruling: implement Eq. (4) literally for hybrid: flip a proposal bit if rand<pm, otherwise copy the archive bit. Keep standalone IBA's bit flips and expose that mode for hybrid ablations. Cost if wrong: paper prose may describe a different interpretation than its equation.
- Ruling: paper pseudocode replaces the population, so the primary hybrid comparison uses zero genetic elites plus the independent archive. Population 72 and acoustic/frequency coefficients reuse the tuned IBA configuration; k1=.7,k2=.8,k3=.075,k4=.1 are declared starting values, not reported paper parameters. Cost if wrong: these unspecified coefficients can change benchmark rankings. Standalone comparisons differ in fitness/mutation semantics, so only paired uniform/Logistic hybrid comparisons isolate initialization.

- Task 4: artifact/report integration passed; primary reset-policy comparison produced 15/15 successful runs with all methods at 10,000 evaluations. Full suite: 308 passed in 135.86 s; focused suite expanded to 35 passing tests. All 18 legacy numerical snapshots still match after paper operators were added.
- Task 5: first 40-run uniform/Logistic comparison completed on dataset seeds 42/123 and optimizer seeds 0-4; artifacts preserved under results/hybrid_demo and results/hybrid_validation as the survivor/reset-policy ablation.
- Ruling (supersedes primary handoff choice above): use `retain_slots` in the paper-oriented configuration, retaining velocity/loudness/pulse by bat index through IGA replacement. Fig. 8 updates those arrays without specifying a reset; resetting all new offspring with zero elites erased every cross-cycle inertia contribution. Keep `retain_survivors_reset_new` selectable for the original planned ablation and provenance tests. Costs if wrong: the authors may have reset or inherited state differently; index-based state is attached to a replacement chromosome. Scores always belong to the newly evaluated chromosome. The test `test_persistent_slots_preserve_bat_dynamics_across_full_genetic_replacement` failed for unsupported policy, then passed after the three-line implementation change.
- Verification added: actual phase-to-phase population/state handoff, one scoring call per evaluation, rejection followed by genetic replacement preserving archive, invalid initial-population recovery, unchanged inputs, generation-limited termination, inverse-cost roulette probabilities, and hand-computed permutation/flip mutation.


## Paper alignment and implementation choices

| Paper mechanism | Implementation |
| --- | --- |
| Fig. 8: one population, IBA followed by IGA | hybrid.HybridIGAIBA, one SearchContext and one RNG |
| Eq. (12): Logistic initialization and threshold .5 | hybrid.logistic_masks; row-zero coordinate seeds, zero burn-in, bounded reseeding of 0/.5/1/repeating coordinates |
| Eqs. (1)–(3): velocity, inertia, V-shaped transfer | ba.bat_step/propose_global/transfer_probability, iba.paper_inertia_weight; printed denominator uses configured iteration ceiling |
| Eq. (4): flip or global-best coordinate | hybrid.best_guided_mutation after the chosen global/local proposal, before one repair/scoring call |
| Eq. (6): minimizing cost to fitness | inverse_cost uses C=0 and scales f by its maximum; the scale cancels in roulette and adaptive ratios |
| Eqs. (10)–(11): adaptive crossover/mutation | zero floors, crossover based on stronger selected parent, mutation on each corresponding saved parent; tied/invalid rates fall back to base |
| Fig. 2/3 and Fig. 8: multipoint and swap/insertion | two-point crossover; per-child mutation gate; equal probability swap/insertion over the full chromosome |
| Eq. (16): gene/condition weighted cost | existing pearson_size_v1, m1=1, m2=10; existing ddof=0 pairwise-standard-deviation interpretation retained |

Invalid candidates retain an absent cost, receive no roulette weight, and are excluded from the adaptive valid-fitness mean. The paper does not describe numerical invalidity or tie behavior. Fig. 8 uses Eq. (16) as the operational fitness; Eq. (8)'s abstract error variables have no additional implemented target mapping. The same independent best-evaluated archive and one-evaluation-per-admitted-candidate rule apply to every method.

- Task 3: complete for both handoff policies. Survivor/reset policy retains indexed states without aliases; persistent slots retain dynamics across full genetic replacement. One-phase equivalence requires uniform initialization and matching project operator settings, as the tests specify.
- Task 4: complete. New primary run results/hybrid_paper_demo: 15/15 successful, exactly 10,000 evaluations each; 15 heatmaps plus convergence/quality/resources exported in PNG and SVG; self-contained report regenerated with all five optimizers forbidden. Offline Edge/Playwright checks: 18 loaded embedded images, 15 selected-ID tables, no errors, no horizontal overflow at widths 1280 and 390.
- Task 5: complete. Forty persistent-slot comparison runs on datasets 42/123 and optimizer seeds 0–4 passed artifact loading; results and common-budget convergence are in results/hybrid_paper_validation. Two selected reruns instrumented duplicates and progress and exactly matched saved numerical histories. See validation_report.md for the measured results and interpretation limits.
- Final review: one fresh read-only review by gpt-6-astra found one P2 artifact-validation issue: a truncated prefix could claim budget exhaustion. Three new regression cases (evaluation-limited truncation, generation-limited truncation, wrong stop reason) each failed before the fix and passed after terminal schedule validation was added.
- Final review: no deferred minor findings.
- Final: Ruling (review's author-choice item): keep the declared coefficients, mutation timing and persistent-slot policy; the paper omits executable details. Cost if wrong: original-author trajectories may differ.
- Final: Ruling (review's printed-inertia item): keep the literal printed equation as paper_arctan and retain normalized arctan_decay separately. Cost if wrong: the authors may have intended a normalization absent from the print.
- Final: Ruling (review's biological-validity item): scope claims to these synthetic tests; biological validity and algorithmic superiority require real expression datasets and an evaluation protocol. Cost if wrong: synthetic rankings may fail to transfer.
- Final: Ruling (review's parent-verification item): final full-suite and comparison verification remain the parent's responsibility and are being run here; no reliance on the reviewer for those completion claims.
- Finishing workflow: verified that this workspace does have a Git repository. The initial conversation summary incorrectly reported otherwise. Existing IBA/tuning work was already uncommitted; the source/test backup captures that precise pre-change state. Preserve those dependencies and keep this requested implementation inline. No commit, merge, push, or workspace deletion was requested. The independent review compared against the correct captured source rather than HEAD.

- Verification: all four original all-invalid failure messages exactly match after executing the captured pre-change source in a fresh interpreter. Results saved in the pre-change backup's invalid_failures.json.


## Final verification

- Final review issue fixed: terminal-history regression tests 3/3 RED → GREEN; final whole suite **314 passed in 192.75 s**. No remaining Important/Critical findings and no deferred minors.
- Ruff check: passed for src/tests/scripts. Ruff format check: 43 files already formatted. compileall: passed. git diff --check: passed.
- Forty primary persistent-slot experiment records reloaded and recomputed through artifact validation after the final validator fix; every run succeeded at exactly 10,000 evaluations.
- Offline report: 15 successful runs, 15 per-run heatmaps and 3 shared figures; all 18 images embedded and loaded at desktop/mobile widths, no browser errors or overflow. Saved-only regeneration succeeded with all optimizers disabled.
- Preserved compatibility: 18/18 saved numerical baseline snapshots match; 4/4 original all-invalid failure messages match the captured pre-change source.
- Tasks 1–5 complete. Primary runnable configuration: configs/hybrid_comparison.toml. Report: results/hybrid_paper_demo/report.html. Measured comparisons, diagnostics and interpretation limits: results/hybrid_paper_validation/validation_report.md.
