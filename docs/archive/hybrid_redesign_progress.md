# Cooperative hybrid execution progress

Plan [hybrid_redesign_plan.md](hybrid_redesign_plan.md) and specification [hybrid_redesign_design.md](hybrid_redesign_design.md).

## Execution decisions

- Work in the authorized current workspace. The environment exposes Git metadata as read-only, so execution uses source edits and saved progress in this workspace.
- Implement inline using the executing-plans workflow. A fresh reviewer checks the completed implementation.
- Pre-flight dependency check covers stopping, cooperative settings, result validation, and the study driver. Cooperative routing and persistence need their own paths because legacy hybrids use a single population and a predetermined schedule.

## Slices

1. Natural stopping — implemented. Fourteen new stopping regressions passed, and 144 focused stopping/configuration/result tests passed. Saved original IGA and IBA seed-37 runs on GSE4987 replayed with identical masks, objective components, and checkpoints.
2. Persistent cooperative populations — implemented. Tests cover private archives with exchange disabled, copied score reuse, preservation of bat state, and interrupted work.
3. Normal entry points and contribution records — implemented. The normal runner saves and reloads the cooperative variant and produces the offline report with contribution counts.
4. Quality-focused study and report — implemented. Report-only execution reloads validated artifacts and requires exact frozen trial coverage. Resumption preserves incomplete outputs before retrying. Reference selection and bootstrap decisions are recorded in the study.
5. Development pilot — first screen and targeted follow-up complete.
6. Independent confirmation — completed. All 1,200 trials stopped at stagnation, and all three primary comparisons and both recovery margins passed.

## Initial development screen

The first screen completed 240 searches across synthetic 42 and 607, GSE4987, and CDC15, with five seeds, three round settings, exchange-disabled controls, exact component configurations, and original/tuned standalone references. The best screened round setting was 10 bat sweeps / 10 genetic generations. Its mean relative cost gains were -0.66% against selected IGA, +0.66% against selected IBA, and -3.53% against exchange disabled. The recovery margin also failed. This candidate does not qualify for independent confirmation.

[Initial shared report](../../results/cooperative_hybrid/development/report.html)

## Review fixes

The independent code review identified incomplete-run recovery, partial-step counters, completed-round boundary counts, validation of contribution records, exact study coverage, and source-freeze enforcement. Regression checks reproduce these cases. Subsequent exports contain complete bat-block bounds; readers also accept the initial four-field blocks and derive their work boundaries from checkpoints.

## Targeted follow-up

Ruling: test independent warm-up before first exchange. The initial synthetic-42 trace shows a bat mask entering IGA before its first generation and later reciprocal transfers preceding a weaker final genetic outcome. A new optional `warmup_patience` lets each component develop independently until its own best cost has stagnated. Reuse StagnationTracker, preserve both populations, then start cooperation and its separate round patience. The proposed follow-up patience is 50 complete component steps. This changes exchange timing and adds one optional setting.

The focused suite now passes 29 tests covering the new features, including delayed first exchange. The follow-up uses one 10/5 round setting and the existing four development matrices with five seeds. Its frozen protocol and outputs are in `results/cooperative_hybrid/warmup/`.

The follow-up completed 160 runs. Its relative mean cost gains were +3.58% against selected IGA, +4.55% against selected IBA, and +0.19% against exchange disabled. Both standalone comparisons won all four matrices. Exchange won two and tied two, with a lower adjusted bootstrap bound of zero. Recovery margins passed. This is a promising development candidate, with cooperation requiring independent confirmation.

Ruling: use directional improvements and recovery to decide development eligibility. Final confidence criteria belong to independent confirmation. Requiring the four-matrix pilot to meet the final confidence threshold would block collecting the independent evidence it is intended to motivate. The final success criteria remain the three predeclared adjusted comparisons. Record this decision before confirmation outcomes.

The warm-up pilot's exact source was captured before changes to the study driver. All package source files are checked against that snapshot before selection. The selection records both the original development source and the final source used for confirmation. Code changes after the pilot concern eligibility, report formatting, and experiment recovery, with optimizer package hashes unchanged.

Verification reached 477 passing full-suite tests. After the final study-driver changes, the focused suite passed 30 tests and Ruff passed. The initial HTML report loaded all eight embedded figures in Edge.

[Warm-up shared report](../../results/cooperative_hybrid/warmup/development/report.html)

## Independent confirmation

The study freezes the 50-step independent warm-up, 10 bat sweeps and five genetic generations per cooperation round, 10 stagnant rounds as the hybrid stopping rule, and one selected standalone configuration from each family. It evaluates the full hybrid, exchange disabled, standalone IGA, and standalone IBA on 12 planted matrices and three new yeast expression matrices. Each of the 15 matrices uses 20 seeds per arm. The selected data, source files, configurations, and trials are recorded in the confirmation directory.

Additional processes executed disjoint subsets of the frozen yeast trials. The main driver checks each trial fingerprint and reuses the saved result. Elapsed times reflect the process scheduling and serve as run metadata.

The development stopping sensitivity doubled patience and the search horizons on two seeds each for synthetic 42 and GSE4987. Its synthetic mean still favored the hybrid over all three controls. On GSE4987, the hybrid tied IBA and exchange disabled and scored slightly worse than IGA (0.894494 versus 0.888664). This small sensitivity exercise shows that some comparisons depend on when the algorithms stop.

[Frozen confirmation manifest](../../results/cooperative_hybrid/warmup/confirmation/study.json) · [Stopping sensitivity](../../results/cooperative_hybrid/warmup/stopping_sensitivity/summary.json) · [Yeast data provenance](../../data/README.md)

The cooperative hybrid reduced mean final cost by 3.58% versus standalone IGA and 2.56% versus standalone IBA, winning all 15 datasets against each. Exchange reduced mean cost by 0.18% versus independent execution of both components, with eight dataset wins, four ties, three losses, and an adjusted lower bound of 0.0295%. The final results include the separate yeast means and attribution from the recorded transfers.

An independent arithmetic audit matched all 1,200 frozen trial identities and source hashes, rederived the three adjusted lower bounds and both recovery differences, and checked transfer counts against the saved run records. The final code passed all 479 tests, and Ruff and the diff whitespace check passed. The offline report loaded all 30 figures in Edge.

[Method and results](../hybrid_redesign_results.md) · [Confirmation report](../../results/cooperative_hybrid/warmup/confirmation/report.html)
