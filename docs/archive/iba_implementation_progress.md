# IBA implementation ledger

Plan in [iba_implementation_plan.md](iba_implementation_plan.md).

- The workspace has no Git repository. The pre-change BA snapshot and this ledger supply the execution checkpoints.
- BA and IBA share the search loop. The inertia and mutation callbacks change proposals before their single evaluation. The runner saves IBA through the existing schema and report.
- Task 1 complete. All 47 BA tests passed after extraction. Three pre-change BA runs reproduced exactly at checkpoints 6, 12, and 13, including selected masks, score components, and numerical history.
- Task 2 complete. Twelve tests failed before IBA validation and the schedule existed. All 66 config and schedule tests passed after implementation.
- Task 3 complete. Eleven operator tests failed against the IBA stub, then all 67 BA/IBA tests passed. Tests cover matching draws with both changes off, partial-sweep inertia, both proposal branches, archive updates after rejection, and recovery from invalid initialization.
- Task 4 complete. Five integration cases failed before registry support. The full suite passed with 271 tests. Ruff, formatting checks on 38 files, and source compilation passed. All 40 matched runs and the final report checks passed.

## Matched experiments

Forty successful runs used two 40-by-12 synthetic matrices, dataset seeds 42 and 123, optimizer seeds 0–4, population 50, and 10,000 evaluations per run. The loader validated saved best scores, data fingerprints, and objective metadata. All five full-budget BA runs on dataset 42 matched the previous GA/BA report exactly, including numerical histories. All 258 pre-existing artifact hashes matched.

| Dataset seed | Mode | Median cost | Mean cost | Median cell-Jaccard | Wins / ties / losses against BA |
| ---: | --- | ---: | ---: | ---: | --- |
| 42 | BA | 1.662661 | 1.639972 | 0.131868 | — |
| 42 | Inertia only | 1.428943 | 1.528113 | 0.410959 | 2 / 2 / 1 |
| 42 | Mutation only | 1.383019 | 1.453869 | 0.352941 | 5 / 0 / 0 |
| 42 | Both | 1.428943 | 1.472239 | 0.352941 | 5 / 0 / 0 |
| 123 | BA | 1.341757 | 1.478777 | 0.272727 | — |
| 123 | Inertia only | 1.341757 | 1.405516 | 0.272727 | 2 / 2 / 1 |
| 123 | Mutation only | 1.341757 | 1.419086 | 0.272727 | 1 / 3 / 1 |
| 123 | Both | 1.341757 | 1.409616 | 0.272727 | 1 / 3 / 1 |

Lower cost is better. Paired cost differences within `1e-12` count as ties. These initial settings were evaluated on the project's synthetic generator. The runs overlapped the test suite, so their saved runtime values reflect concurrent work.

[Shared report](../../results/ba_iba_demo/report.html), [all 40 per-seed rows](../../results/ba_iba_ablation/summary.csv), and [exact experiment configs](../../results/ba_iba_ablation/configs).

## Diagnostic measurements

Separate instrumented runs checked dataset 42 / optimizer seed 1 and dataset 123 / optimizer seed 4, where the cost differences were large. All eight reproduced the corresponding cost in the matched experiment. Each run used 10,000 evaluations. Counts of extra flips describe the additional mutation before repair.

| Dataset / optimizer seed | Mode | Distinct evaluated masks | Local replacements | Extra mutation flips |
| --- | --- | ---: | ---: | ---: |
| 42 / 1 | BA | 5,665 | 4,935 | 0 |
| 42 / 1 | Inertia only | 1,360 | 4,928 | 0 |
| 42 / 1 | Mutation only | 7,212 | 5,014 | 9,840 |
| 42 / 1 | Both | 3,588 | 5,058 | 9,801 |
| 123 / 4 | BA | 5,632 | 4,992 | 0 |
| 123 / 4 | Inertia only | 1,461 | 4,992 | 0 |
| 123 / 4 | Mutation only | 7,019 | 5,055 | 9,723 |
| 123 / 4 | Both | 3,622 | 5,014 | 9,746 |

Extra mutation was called exactly 9,950 times per enabled run, once for each proposal after the 50 initialization evaluations. Mutation-only evaluated more distinct masks in both diagnostic cases. Inertia-only evaluated fewer and reached a lower cost in both cases. The matched experiment shows that the combined operator result varies by seed. [Diagnostic counts](../../results/ba_iba_ablation/diagnostic.csv)

## Final verification

- CLI regeneration of the report returned 10/10 successes. The fresh-process test disabled BA and IBA optimization during visualization.
- Offline Edge checks found 13 loaded images and ten selected-ID mappings, with zero broken images, external assets, page errors, or horizontal page overflow at desktop and mobile sizes. All 26 PNG/SVG exports validated. Convergence, quality, and an IBA heatmap were inspected visually.
- Independent read-only review reported no findings. It compared old BA, current BA, and fixed-inertia/zero-mutation IBA across 75 cases. Selected results, explicit errors, and complete RNG traces matched, including invalid initialization, initialization-only budgets, partial sweeps, and generation limits.

All four tasks are complete. The IBA default uses the plan's normalized arctangent inertia schedule from 0.9 to 0.4 and an extra mutation rate of one divided by mask length. These settings were evaluated through the recorded matched experiments.
