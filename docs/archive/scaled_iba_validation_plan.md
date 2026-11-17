# Fresh validation of scaled bat-only IBA

Freeze the scaled bat-only configuration selected in the IGA ablation and
original standalone IBA. Compare them at 10,000 objective evaluations with
paired optimizer seeds 101, 131, 173, and 211. Keep their populations and
inertia settings as previously run. The scaled candidate keeps its 32 bats,
Logistic initialization, V-shaped velocity transfer, dimension-scaled
best-guided mutation and paper inertia horizon 624. Original IBA uses population 50, uniform
initialization and bounded inertia with ordinary dimension-scaled flips.

Evaluate eight fresh synthetic matrix seeds 8209, 9043, 10007, 11003,
12007, 13001, 14009, and 15013, and two independent GEO yeast studies. Use
all seven diauxic-shift samples from GSE28 ordered by elapsed time and the
seven samples from GSE13097 osmotic-stress replicate 1. Join each platform's
exact probe ID to its ORF column. Keep unique, finite, nonconstant ORF rows
with an unambiguous probe and use the lowest 256 SHA-256 ranks of accession
and ORF. Keep the submitted expression values as provided. Save original
probe mappings, sample IDs and raw, platform, processed and matrix hashes.

Before optimization, freeze the complete job grid, source hash, candidate
hash, matrix fingerprints and decision thresholds. Run 80 paired trials
across the two methods and ten matrices. Compare mean costs and individual
paired runs, measure synthetic cell-Jaccard, and export real gene IDs and
eligible backgrounds for pathway analysis. Show shared convergence and real
heatmaps. Give synthetic matrices equal weight. Bootstrap their paired
matrix-level relative cost gains with 10,000 resamples and RNG seed 1207.

Use the earlier study's materiality thresholds for a synthetic recommendation.
Require mean synthetic relative cost gain of at least 1%, positive lower 95%
bootstrap limit, and mean synthetic recovery loss no greater than 0.02.
Require real mean cost regression of no more than 2%, and regression of no
more than 5% on either biological matrix. Report both biological effects
individually. The biological evidence covers two yeast subsets and supports
a bounded comparison. Use the same frozen setup regardless of outcome.

Reuse the current optimizer, experiment format and resume helpers. Add
targeted tests for annotation handling and the decision criteria. Verify
saved inputs, replay the report with optimizer calls blocked, and review the
study independently.

## Results

All 80 runs reached the frozen 10,000-evaluation cap. A search across 1,405
previous saved configurations found no use of the new synthetic matrix seeds.
The biological datasets were assembled independently from the GSE28 and
GSE13097 series and platform records. Both have 256 eligible selected genes
and seven conditions.

| Evaluation set | Scaled cost gain vs original IBA | Paired W/T/L |
| --- | ---: | ---: |
| Eight synthetic matrices, equal matrix weight | −0.46% | 12/10/10 |
| GSE28 diauxic shift | +0.01% | 1/3/0 |
| GSE13097 osmotic stress | +0.31% | 4/0/0 |

The synthetic 95% paired matrix bootstrap interval is [−1.67%, +0.50%].
Mean cell-Jaccard changed by −0.0066, inside the recovery margin. The
candidate passed the recovery and both biological regression checks. It
missed the 1% synthetic gain and positive lower interval criteria, so the
assignment retains original IBA as its baseline recommendation. Synthetic
11003 and 12007 had the largest scaled regressions at 4.02% and 1.81%.
Both biological studies favored the candidate slightly on cost. These are
two yeast subsets from different studies and platforms, each with seven
selected samples.

The report includes four seed-101 heatmaps and ten convergence plots.
The membership CSV contains every selected gene and condition for all 16
biological runs. Each study's background file contains the 256 ORFs the
optimizers could select. These exports support the pathway analysis.

## Verification

The full suite passed 446 tests and the final focused suite passed 18 tests.
Independent review reproduced the GEO joins, checked every saved run and
recomputed the paired statistics and recommendation criteria. The offline
report rebuilt with optimizer calls blocked. The artifact audit verified all
80 single-seed configurations, 14 embedded images, 502 membership records,
and both eligible gene backgrounds. The final charts omit IGA markers and
the report links the gene backgrounds directly.

[Shared validation report](../../results/optimizer_study/scaled_iba_validation/report.html)
[Artifact audit](../../results/optimizer_study/scaled_iba_validation/artifact_audit.json)
[Diauxic-shift series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28) · [Osmotic-stress series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13097)
