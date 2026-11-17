# Hybrid parameter tuning plan

> Use superpowers:executing-plans inline, with regression tests before implementation and one final fresh review. Preserve the existing uncommitted work.

**Goal:** jointly tune all 17 active numeric hybrid search parameters, keep the paper's operators, and publish a training-selected configuration with held-out evidence and shared plots.

**Architecture:** add `scripts/tune_hybrid.py` using the existing staged process-pool runner. Let its baseline remain eligible to win; persist selection before held-out evaluation. Optimizer implementation and original configs stay unchanged.

**Constraints:** one 10,000-evaluation final budget; no objective/minimum-size/epsilon changes; fixed Logistic, IBA→IGA, persistent slots, inverse-cost roulette, two-point crossover, adaptive zero-floor rates, swap/insertion and best-guided bat flips. Tournament size is inactive under roulette. Tune population, generation ceiling (also inertia denominator), elite count, both genetic base rates and at-mean ratios, both frequencies, velocity limit, loudness, pulse maximum, alpha, gamma, both inertia bounds and bat mutation rate. Elitism is a declared project parameter, not a coefficient supplied by the paper.

**Protocol:** train datasets 42/123/73 × optimizer seeds 0/2; fresh held-out datasets 607/809/1213/1619 × seeds 11/19/29. Deterministic space seed. Marginal low/high controls plus 128 joint samples. Stages 2,000→5,000→10,000 evaluations keep 20→5→1 candidates; reference current hybrid and previously tuned standalone IGA/IBA at every stage. Minimize mean training cost, report Jaccard without using it for selection. Generation ceiling must permit the full final budget for every candidate; freeze it across stages.

## Tasks and verification

- [x] Add failing regression tests proving a reference baseline may remain eligible, selection is frozen before holdout, and no candidate/seed is evaluated twice in a stage. Extend shared runner with an optional eligible-reference list; preserve old callers.
- [x] Add failing hybrid-tuner tests for deterministic unique candidates, coverage of every active numeric parameter, paper mechanisms remaining fixed, valid nested settings/common values, full budget at boundary populations and horizon, trial reproducibility, and runnable exported config. Implement the tuner and export helper.
- [x] Run the complete staged study. Save candidate space, protocol, per-case CSVs, training-selected settings and effective config before holdout; never change selection based on holdout.
- [x] Save `configs/hybrid_tuned.toml`, training/holdout analysis and per-parameter controls. Render shared original/tuned hybrid figures on the same held-out data and evaluation cap. Inspect the offline report.
- [x] Run appropriate tests/lint/format/compile checks, review the completed study and artifact generation, fix any material findings, and record all results in `docs/archive/hybrid_tuning_progress.md`.

## Review focus

1. Original hybrid may win; tuning must never force an inferior sampled candidate.
2. Common search parameters must propagate to both nested phases, with unchanged objective and operators.
3. Generation ceilings permit every stage's full budget while keeping one fixed inertia denominator per candidate.
4. Held-out data cannot affect candidate selection or tuned config export.
5. Saved TOML and result metadata must identify the exact measured winner; standalone comparators retain their prior tuned settings.
