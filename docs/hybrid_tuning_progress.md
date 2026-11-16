# Execution ledger — plan: docs/hybrid_tuning_plan.md

- Scope: joint hybrid tuning, including both phase parameter sets. Preserve all existing optimizer behavior and unrelated working-tree changes.
- Pre-flight: runner produces training-selected overrides before holdout; tuner consumes them for a valid TOML export; reports consume only saved experiment artifacts.
- Ruling: keep objective weights, feasibility minima, epsilon, evaluation cap, seeds, paper operators and zero adaptive floors fixed. These define the problem, evaluation protocol or the published mechanism. Tournament size is inactive with roulette. Cost if wrong: categorical variants or a different objective may perform better but would answer a different comparison.
- Ruling: tune genetic elitism as a declared project parameter and the configured iteration ceiling as the printed inertia horizon; ensure the latter reaches the entire 10,000-evaluation cap for every sample. Cost if wrong: elitism differs from full population replacement and low-budget stage ranking may differ from full-budget ranking.
- Ruling: use training datasets already established in this project and fresh held-out datasets 607/809/1213/1619; select only on mean training objective. Cost if wrong: generalization is limited to this synthetic generator and sampled seeds.

## Progress

- Tasks 1–2 implemented. New module import first failed; baseline eligibility/on-selected hook tests failed for missing arguments before implementation. Nine focused tests passed after adding the shared-runner safeguards, deterministic candidate generation, trial evaluation, and TOML export.
- 162 unique configurations: 3 references, 31 nonduplicate low/high controls, and 128 balanced joint samples. Every active numeric coordinate varies; paper mechanisms stay fixed. Training protocol and candidate/reference settings are saved before held-out evaluation.
- Search started using six worker processes with one BLAS thread each. Raw rows are flushed after every completed trial.
- Export path regression: a generated TOML outside configs/ initially resolved its default output to the wrong directory. A new assertion failed; export now computes the output path relative to its actual file location. This affects only output placement, not measured search settings. The already-running study holds the earlier export function in memory; publish the final configs/hybrid_tuned.toml with the corrected exporter and use explicit output paths for the frozen study copy.

- Completed 1,206 runs and 3,594,000 objective evaluations. Verified each stage's trial membership, paired seeds, budget, eligibility and ranking against the saved protocol. The full-budget training winner used population 16 and tied `joint_030` on mean cost at 1.345662. The predeclared candidate identifier tie break selected the population control. The original averaged 1.437753.
- On 12 held-out pairs, tuned hybrid mean cost was 1.486570 versus 1.497659 originally. The paired outcomes were 5 wins, 2 ties and 5 losses. Mean cell-Jaccard was 0.221491 versus 0.224663 originally. Tuned IGA averaged 1.453963 and tuned IBA 1.533162 under the same budget.
- Published `configs/hybrid_tuned.toml` and verified that it resolves to the exact frozen optimizer settings. Corrected the frozen study TOML's default output path after confirming every other parsed value was identical.
- Six CLI replays on held-out matrix 607 matched the study costs and cell-Jaccard exactly. Shared charts, heatmaps and reports are in `results/hybrid_tuning`. All three HTML reports were checked offline at widths 1280 and 390.
- The independent review could not run because the review agent hit its usage limit. Self-review checked baseline eligibility, conditional parameter constraints, phase settings, frozen selection, CLI reproduction and existing runner callers. No additional material issues were found.
- Final verification passed with 319 tests, Ruff check and format, Python compile checks and `git diff --check`.
