# Execution ledger — plan: docs/ga_implementation_plan.md

## Pre-flight

- Tasks 1 -> 2 -> 3: ExpressionData/Bicluster, Boolean masks and component scores match.
- Tasks 2/3 -> 4: GA supplies search metadata; runner adds provenance and schema v1.
- Tasks 4 -> 5/6: saved results, objective identity and dataset fingerprints drive plots.
- Task 6 -> 4: report reads artifacts; CLI imports the renderer locally to avoid a cycle.
- Ruling: work in the existing non-Git workspace and record verification here instead of Git-dependent worktree/task scripts and commits — no repository exists and creating one was not requested — no Git history is available for rollback.

## Tasks

- Task 1: complete — 21 tests first failed on missing functions, then passed (`pytest tests/test_data_encoding.py -q`).
- Task 2: complete — 9 objective tests RED -> GREEN; Tasks 1-2: 30 passed.
- Task 3: complete — 20 GA tests RED -> GREEN; full suite: 50 passed.
- Task 4: complete — 16 artifact/configuration tests RED -> GREEN; full suite: 66 passed.
- Task 5: complete — 8 visualization tests RED -> GREEN; full suite: 74 passed. Test-fixture correction: replace the frozen ProgressRecord instead of reassigning its scores field.
- Task 6: complete — CLI/report tests RED -> GREEN; full suite: 83 passed. Five-seed demo succeeded; offline browser inspection loaded all 8 images, with no external assets, page errors, or horizontal overflow.

## Final review

- Fresh read-only reviewer found no core GA budget/elitism defects; three Important issues: population mean overflow, insufficient metric validation, and ambiguous long labels without a standalone ID mapping. Regression tests added before fixes.
- Ruling: treat malformed CSV quoting as an input-validation defect to fix in the same pass — the approved plan explicitly promises useful rejection of malformed input — accepting a traceback would break the documented CLI exit-code contract.
- Ruling: biological performance/paper reproduction and BA/IGA/IBA/hybrid implementation remain outside this baseline — they need separate scientific protocols and implementations — this demo cannot establish their performance.
- Ruling: honor the declared gene_id CSV orientation rather than infer biology from headers — the schema cannot detect a falsely labeled transpose — users must provide the documented orientation.
- Ruling: allow different search hyperparameters in shared comparisons while matching data/objective identity — comparison of different algorithms/settings is intentional — users must interpret settings disclosed in saved metadata.
- Final: fixed population-statistic overflow — `test_large_finite_costs_keep_population_statistics_finite` RED -> GREEN with scaled finite-cost averaging.
- Final: fixed metric schema/status/domain validation — seven invalid metric records RED -> GREEN; unavailable scores remain null and carry reasons.
- Final: fixed ambiguous long labels and missing standalone provenance — distinct heatmap labels and complete escaped gene/condition ID tables RED -> GREEN.
- Final: fixed malformed CSV exception translation — malformed quoting regression RED -> GREEN; loader raises contextual ValueError for CLI handling.
- Final: extended the large-finite-cost fix through visualization — a CLI regression first reproduced Matplotlib overflow, then passed after explicit scientific scaling on chart axes. Original saved costs are unchanged.
- Final formatted-tree suite: **94 passed in 56.11s**. Ruff check, Ruff format check, and `compileall -q src` passed.
- Final demonstration: `run --config config.toml --output results/ga_baseline` completed **5/5 seeds**; each performed 9,850 evaluations within the 10,000 cap and stopped at 200 generations. Costs ranged from 1.3637145162861906 to 1.383018956555825. These synthetic demonstration results do not establish biological performance or guaranteed planted-module recovery.
- Final replot: `visualize --results results/ga_baseline` succeeded without optimization. Offline Edge inspection loaded all **8/8 embedded images**, found **5 selected-ID mappings**, **zero remote assets**, **zero page errors**, and no horizontal overflow at desktop or mobile widths. Heatmap, convergence, quality/resource figures and report preview were visually inspected.
- Review findings addressed in one fix pass; no deferred minor findings remain. Work is preserved in the existing workspace. No merge, push, or commit was attempted because no Git repository exists.

## Structure maintenance — 2026-11-12

- Extracted configuration/GA validation to `config.py`, artifact persistence/validation to `results.py`, command handling to `cli.py`, and HTML generation to `report.py`.
- Kept `experiments.py` for executing runs and `plots.py` for shared figures; old public imports forward to the focused modules. The root config, source layout, command syntax, and schema-v1 artifacts remain compatible.
- Separated tests by data, encoding, configuration, results, metrics, and experiment responsibilities. Added focused-module/legacy-entry-point checks.
- Baseline: 94 tests passed before changes. Final suite: **99 passed**. Ruff check, formatting check, and source compilation passed.
- Before/after seeds 0, 1, and 2 produced identical masks, objective components, evaluation positions, and score histories. Core generator/encoding/metric bodies and the GA loop were unchanged.
- Re-rendered a temporary copy of the five-run saved experiment: **report HTML identical to the previous version**, with 8 embedded figures and 5 ID tables. SHA-256 checks confirm original saved results were untouched.
- Independent read-only review: no findings or introduced import cycles. The current source map is `docs/architecture.md`; earlier plan sections describe the original implementation layout.
