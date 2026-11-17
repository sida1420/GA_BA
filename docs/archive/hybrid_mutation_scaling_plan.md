# Hybrid bat mutation scaling

Use the selected development hybrid at 10,000 objective evaluations, with
population 32 and paper inertia horizon 624. Compare its fixed mutation
probability `2/52` against `1/(genes + conditions)`. Run original IBA at the
same evaluation budget as a standalone reference. Use development matrices 42, 73, 607,
and CDC15 with optimizer seeds 0, 11, and 29. Freeze configurations and matrix
fingerprints before executing the 36 trials.

The two hybrid configurations differ only in the value of bat mutation
probability. The phase scheduler can allocate different work when the search
trajectory changes. Report phase work alongside the outcome. Original IBA
uses its original settings and ordinary bit flips. Its score provides a
benchmark for the complete hybrid, independent of the rate ablation.

Record the actual draws from best-guided mutation using the original callback.
Count gated bits, Hamming distance from the proposal immediately before
mutation, and Hamming distance from the guide. Measure those distances before
repair. Verify that observation preserves the seeded trajectory and RNG state.
Record paired cost gains, synthetic cell-Jaccard changes and objective
components. Save the run artifacts, CSVs and offline shared report.

Use the existing experiment, report, and frozen-job helpers. Apply the
Superpowers execution and test workflow within the current checkout. Preserve
the previous benchmark inputs and outputs. Verify the later report rebuild
against the saved trials and review the resulting comparison independently.

## Results

All 36 trials reached 10,000 objective evaluations. The two hybrid arms
shared identical scored initial populations for each matrix and seed.
Positive gain means lower cost for the scaled hybrid.

| Development matrix | Gain vs fixed hybrid | Gain vs original IBA |
| --- | ---: | ---: |
| Synthetic 42 | +6.74% | +13.41% |
| Synthetic 73 | +6.60% | +8.96% |
| Synthetic 607 | −6.00% | +3.09% |
| CDC15 | +38.25% | −3.49% |

The mean synthetic gains across the three equally weighted matrices were
2.45% against the fixed hybrid and 8.49% against original IBA. Mean synthetic
cell-Jaccard increased by 0.0588 and 0.1492, respectively. On CDC15, the
scaled hybrid beat original IBA at seeds 0 and 11. At seed 29, its cost was
0.945944 versus 0.796048 for IBA, enough to reverse the mean comparison.

On CDC15, observed gates averaged 10.74 with the fixed rate and 1.00 with
scaling. Average distance from the incoming proposal fell from 15.59 to
5.06 bits. Distance from the guide fell from 10.54 to 0.99 bits. At a position
where the proposal and guide differ, either branch produces the guide bit.
A gated bit differs from the guide only when the proposal and guide agree
at that position. These counts explain why mutation gates and changed bits
measure different aspects of the operator.

The CDC15 mean cost improved from 1.332658 to 0.822869 with scaling.
Mean correlation rose from 0.3733 to 0.8164 and correlation SD fell from
0.2573 to 0.0575. Those gains outweighed the higher size penalties for
smaller biclusters. The rate change therefore closes most of the gap to
original IBA in this development case. The experiment uses three synthetic
matrices and one yeast matrix already used in development.

## Verification

The full suite passed 438 tests. Two uninstrumented CDC15 seed-11 runs exactly
reproduced each hybrid arm's 313 numerical checkpoints, final bicluster and
phase allocation. Independent review checked all 36 runs, recomputed the
paired statistics and matched all 12 fixed-rate trajectories to their prior
development runs. The review identified a missing guard for population and
inertia horizon. Both were correct in the trial manifest, and the runner
now checks those settings before executing a new study. Two focused tests
passed after the guard was added.

The report rebuilt with every optimizer entry point blocked. All seven
embedded images and four PNG/SVG convergence pairs passed verification.
[Artifact audit](../../results/optimizer_study/hybrid_mutation_scaling/artifact_audit.json)

[Shared convergence, heatmaps and results](../../results/optimizer_study/hybrid_mutation_scaling/report.html)
