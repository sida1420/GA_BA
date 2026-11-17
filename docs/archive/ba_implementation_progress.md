# Execution ledger — plan: docs/ba_implementation_plan.md

## Pre-flight

- Tasks 1 -> 2/3: resolved BA dictionaries use common search/objective keys plus the specified BA parameters; no GA-only settings.
- Tasks 2 -> 3: binary proposal helpers return independent Boolean masks and float velocity; acoustic updates occur only on acceptance.
- Tasks 3 -> 4: BA returns existing OptimizationResult/history fields with algorithm `ba` and variant `binary_v_atan_v1`.
- Tasks 4 -> 5: manifests and run IDs distinguish algorithm/seed; existing readers/plots/report consume real mixed results.
- Ruling: execute in the existing non-Git workspace and record verification here instead of Git-dependent worktree/commit scripts — the project is not a repository — rollback has no Git history.

## Tasks

- Task 1: complete — new supported config cases failed first, then full suite passed (113 tests). GA-only default retained; common and per-algorithm validation separated.
- Task 2: complete — 24 helper tests failed first, then passed; full suite: 137 passed.
- Task 3: complete — 20 new cases failed against the stub before implementation; 45 BA tests now pass, including invalid-initialization recovery. Full suite: 158 passed.
- Task 4: complete — four new cases failed against GA-only dispatch, then all 21 runner/storage tests passed. Full suite: 164 passed.
- Task 5: complete — CLI help test failed against GA-only wording; shared renderer is exercised unchanged by actual mixed/BA-only runs. Full suite: 172 passed; Ruff and compilation passed. Full comparison, offline visual inspection, and final fresh review passed.

## Verification in progress

- GA compatibility: `ga.py` is byte-for-byte unchanged; masks, score components, and numerical histories exactly match the pre-implementation snapshot for seeds 0, 1, and 2. Five existing GA runs reload successfully; hashes of their 32 saved files were captured before the new demonstration.
- Mixed CLI coverage: four successful runs, seven PNG/SVG panels, complete identifiers, BA-only output, partial/all failure exits, and a fresh-process `visualize` with both optimizers disabled.
- Plot verification: the actual-run IQR assertion initially included both sides of a step boundary; corrected the test to inspect interval interiors and the final endpoint. No plotting changes were necessary.

## Full demonstration

- Commands: `python -m iga_iba run --config configs/ga_ba_baseline.toml --output results/ga_ba_demo`, followed by `python -m iga_iba visualize --results results/ga_ba_demo`; both returned exit 0 with 10/10 successful runs.
- Every run ended at exactly 10,000 evaluations with `max_evaluations`; the shared loader recomputed all ten best objective values. The 32 original GA artifact hashes remained unchanged.
- Offline Edge/Playwright inspection: 13 embedded images, zero broken images, ten complete selected-ID mappings, both algorithm identities, zero external assets or page errors, no page overflow at 1440px or 390px. Inspected convergence, quality, resources, and representative GA/BA heatmaps visually. Preview: `results/ga_ba_demo/report_preview.png`.

| Algorithm | Median cost | Median cell-Jaccard | Median optimization seconds |
| --- | ---: | ---: | ---: |
| GA | 1.36371452 | 0.28571429 | 4.850 |
| BA | 1.66266077 | 0.13186813 | 4.272 |

These are five-seed measurements on the synthetic 40-by-12 validation example, not evidence of biological or general algorithm superiority. Per-seed values remain in `results/ga_ba_demo/summary.csv` and the report. Timing excludes loading and plotting and reflects this run's environment.

## Final review

- One fresh read-only reviewer independently inspected the implementation and ran 73 focused BA/config/runner tests successfully. No Critical or Important findings. The documented baseline, compatibility, evaluation accounting, and shared reporting were accepted.
- Final: minor (initially deferred; resolved in follow-up cleanup): direct numeric settings such as integer `frequency_max=10**20` previously raised NumPy `TypeError` while the float equivalent worked. Guarded float conversion and regression tests now provide consistent validation.
- Final: minor (initially deferred; resolved in follow-up cleanup): calling `update_acoustics` directly with `generation=10**400` previously overflowed before exponent saturation. Exact capped multiplication and regression tests now cover this case and tiny-gamma products.
- Final: Ruling: retain the explicitly named project adaptation rather than promise exact published BBA reproduction — the reviewed plan defines its binary neighborhood and archive policy — treating these results as exact paper reproduction would invalidate that comparison.
- Final: Ruling: retain the synthetic demonstration as implementation validation, without claims of biological or statistical superiority — no benchmark protocol establishes such claims — broader conclusions would require separate experiments.

All five implementation tasks are complete. Changes remain in the existing non-Git workspace; there is no branch to merge or Git history for rollback. The plan and this ledger remain as the execution record.

## Follow-up code cleanup — November 12, 2026

- Consolidated GA/BA population summaries in `algorithms/base.py`; accepted-population statistics remain separate from the best-evaluated archive.
- Consolidated finite nonnegative numeric validation in `config.py`, using guarded float conversion and contextual `ValueError` messages. The earlier large-integer validation finding is resolved.
- Resolved acoustic-update overflow by capping the exact `gamma * generation` product before float conversion. Regression coverage also checks a tiny gamma multiplied by a generation outside float range, where the product must remain small.
- Clarified search-loop names and type annotations, removed an unnecessary configuration copy/re-resolution, simplified algorithm/seed iteration, and corrected stale type documentation. Source layout and artifact contracts are unchanged.
- All 12 numeric regression cases failed before their fixes, then passed. Focused config/GA/BA/runner/interface verification: 111 passed. Ruff, formatting checks on all 34 Python files, and source compilation passed.
- Numerical compatibility: GA and BA seeds 0–2 at population 8 / evaluation cap 137 exactly match the pre-cleanup snapshot for masks, progress scores, settings, best objective components, evaluation counts, and stopping reasons. All 117 existing result-file hashes match.
- Final verification: `python -m pytest -q` passed all 184 tests in 138.87 seconds; Ruff, formatting, and compilation checks passed. The independent read-only cleanup review found no actionable regressions and additionally checked exact agreement for 10,000 ordinary acoustic updates.
