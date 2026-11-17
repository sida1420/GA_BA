# Original IBA genetic-novelty study

> Execute inline using Superpowers executing-plans and test-driven-development.

**Specification:** Continue the controlled original-IBA experiment by testing
whether gene/condition add/remove mutation yields useful novel genetic
candidates. Reuse the existing operator and development protocol.

## Frozen design

Use three full arms: IBA-only, the previous fixed-clock permutation hybrid,
and that hybrid with support_edit_probability = 0.25. On that per-child
branch, repair first, choose the gene or condition segment equally, and
flip one eligible coordinate without violating minimum dimensions. The
branch replaces permutation mutation for that child and does not multiply
its adaptive mutation gate. Other children retain the existing mutation.

Hold population 50, uniform initialization, original ordinary automatic bat
mutation and acoustics, archive roulette, eight-sweep stagnation threshold,
four-sweep cooldown, reset-new handoff, bounded inertia horizon 199, and
10,000 evaluations fixed. Use development matrices 42/73/607 and CDC15,
seeds 0/11/29. Run 36 full trials plus 48 exact phase controls. Both phase
controls retain the full run's actual work, initial population and bat clock.

This repeats an existing mechanism on a different bat foundation. The earlier
support-edit result on a paper-oriented hybrid remains evidence, not a reason
to change probability after seeing this result. No parameter sweep, duplicate
cache, uncharged proposals, final-holdout reuse or automatic promotion.

Compare candidate against permutation directly, and both against IBA-only.
Report paired cost differences and W/T/L, synthetic cell-Jaccard differences,
novel-valid counts, repeat fractions, direct genetic gains and matched-phase
effects. Lower repeat rates alone do not establish an improvement. An observed
1% cost gain with at most 0.02 synthetic recovery loss is only a development
shortlist signal; fresh validation is required before any recommendation.

## Implementation tasks

1. Add failing tests for a support_edit comparison profile, exact one-setting
   contrast, paired reference/recovery arithmetic, and matching both phases.
2. Extend scripts/study_original_iba_refinement.py with --comparison
   support_edit; keep the default clock study, saved schema and reports
   compatible. Reuse all existing optimizer mechanisms without source changes.
3. Freeze and execute 84 trials under a new result directory; export shared
   plots, heatmaps, per-run files and a report showing the mutation contrast.
4. Verify full tests, old clock report reconstruction, saved-only reconstruction
   with optimizers blocked, artifact invariants and one independent review.

## Review focus

- Only support_edit_probability differs between the two active hybrids.
- The probability is per child and bypasses that child's permutation gate.
- Direct comparisons use permutation as reference, not IBA-only by mistake.
- New candidate phase controls are included and preserve the mutation branch.
- Old clock configs, source hashes, reports, resume schema and seeds retain
  their semantics; no old artifacts are overwritten by this study.

## Ledger

Baseline: 433 tests passed; the previous fixed-clock study found no genetic
advantage and 90–98% repeated proposals. Existing add/remove operator and
boundary tests are retained. Work continues in the existing authorized dirty
checkout without commits. Cost of this workspace ruling: a shared diff.

Tasks 1–2: the new profile test failed on the unsupported comparison
argument, then the 10 profile/previous-study tests passed. The direct statistics
fixture verifies a 12.5% mean-cost gain, paired wins and a 0.05 recovery gain
against permutation, plus correct per-seed minimum of independent phases.
Existing operator code is unchanged; the runner now selects the support-edit
profile and includes its two phase controls. Default clock configurations
keep their previous schema.

Task 3 complete. The frozen study produced 36 full runs and 48 phase
controls. Relative to permutation, the edit cost 0.04% more on the three
synthetic matrices and 0.29% more on CDC15. Mean synthetic recovery fell
0.0033 cell-Jaccard. CDC15 repeats fell from 90.09% to 67.40% while novel
valid masks rose from 49.3 to 162.3 per run. Its edited hybrid cost 0.98%
more than IBA-only and lost on all three seeds. The candidate misses the
development shortlist threshold.

All 436 tests passed. The artifact audit verified the one-setting contrast,
the source hash, identical scored starts, exact phase work and horizon,
24 full control replays, four convergence plot pairs and seven offline
images. Both reports rebuilt with optimizer calls blocked. The clock report
rebuilt byte-for-byte from a copy of its saved results.

Task 4 complete. Independent review recomputed paired statistics from all
84 saved runs. The Markdown and HTML reports now show novel valid mask counts
side by side. After the reporting change, 46 focused tests and Ruff checks
passed. Both reports rebuilt again with optimizer calls blocked, and the
earlier report still matches byte-for-byte.

[Shared report](../../results/optimizer_study/original_iba_novelty/report.html)
[Verification evidence](../../results/optimizer_study/original_iba_novelty/artifact_audit.json)
