# Execution ledger — plan: docs/iga_implementation_plan.md

- Ruling: execute inline in the existing non-Git workspace and record checkpoints here. The plan explicitly provides for this; Git history and worktree operations are unavailable.
- Preflight: the shared GA loop takes a per-generation mating factory and owns mutation, scoring, and the budget. IGA's resolved settings and helpers feed that factory; the runner registers IGA using the existing result and reporting interfaces.
- Task 1: complete. Existing GA tests: 21 passed; three seeded snapshots matched exactly at checkpoints [6, 11, 13], including the partial generation.
- Task 2: complete. Nine new behavior cases failed before configuration and rate helpers existed; all 46 focused config and IGA tests passed after implementation.
- Task 3: complete. Eleven optimizer/mating cases failed against the stub, then all 38 GA/IGA tests passed. Fixed-mode IGA matches GA, and a 12-evaluation run performs exactly six initialization scores and six child scores, with six mutation calls.
- Task 4: complete. Eleven optional-operator tests failed before implementation; all 28 IGA tests now pass, including both operator switches together.
- Task 5: complete. Five runner/CLI cases failed before dispatch and effective-config support, then the full suite passed: 226 tests. Ruff, formatting checks, and source compilation passed. The five-seed comparison and saved report checks below passed.

## GA versus adaptive IGA demonstration

Both methods used the same synthetic 40-by-12 matrix (data seed 42), seeds 0–4, 50 candidates, the same cost definition, and 10,000 evaluations per run. All ten runs stopped at the evaluation cap. Loading the artifacts revalidated the ten saved best scores, dataset fingerprint, and objective settings. The prior GA-only and GA/BA results still load; all 117 existing artifact hashes matched.

| Seed | GA cost | IGA cost | GA cell-Jaccard | IGA cell-Jaccard | GA seconds | IGA seconds |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1.383019 | 1.383019 | 0.352941 | 0.352941 | 9.748 | 6.620 |
| 1 | 1.363715 | 1.383019 | 0.285714 | 0.352941 | 9.199 | 7.350 |
| 2 | 1.363715 | 1.587390 | 0.285714 | 0.076923 | 7.706 | 5.223 |
| 3 | 1.383019 | 1.383019 | 0.352941 | 0.352941 | 12.537 | 5.824 |
| 4 | 1.363715 | 1.428943 | 0.285714 | 0.410959 | 7.073 | 6.028 |
| Median | 1.363715 | 1.383019 | 0.285714 | 0.352941 | 9.199 | 6.028 |

Median paired differences (IGA minus GA): cost +0.019304, cell-Jaccard 0, optimization time −2.483 s. IGA tied two seeds and had higher cost on three; recovery improved in two, tied in two, and declined in one. These measurements validate the implementation on this synthetic dataset. The timings reflect this run, which overlapped the test suite, and are not a controlled speed comparison.

[Shared offline report](../../results/ga_iga_demo/report.html) and [summary CSV](../../results/ga_iga_demo/summary.csv). The CLI generated and regenerated the report with 10/10 successes. Offline browser checks found 13 loaded images, ten selected-ID sections, no external assets or page errors, and no horizontal page overflow at desktop or phone width.

All 26 figure exports validated. The new full-budget GA runs matched the old GA/BA demo's GA runs exactly for all five seeds: selected masks, objective scores, and numerical history.

## Final review

- Independent read-only review found no actionable findings. It also verified exact parity across 60 cases spanning several population sizes and budget boundaries, and checked finite bounded adaptive rates on extreme positive and subnormal costs.
- Ruling: the rate helpers consume the objective's nonnegative finite costs or `None`; arbitrary negative and nonfinite direct helper inputs remain outside that contract. Extending the objective domain would require revisiting the normalization.
- Ruling: keep the published method attribution and project variant distinct; this five-seed synthetic check does not establish reproduction or general superiority.
