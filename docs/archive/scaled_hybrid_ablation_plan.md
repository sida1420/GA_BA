# Scaled hybrid IGA ablation

Use the frozen scaled hybrid and original IBA results from the dimension-scaled
mutation study. The four development matrices are synthetic 42, 73, 607 and
CDC15 with optimizer seeds 0, 11 and 29. Use the same scored initial masks,
32 bats, automatic best-guided mutation and paper inertia horizon 624 for every
scaled arm.

1. Add a bat-only configuration builder and test schedule, phase work, partial
   final sweep and matched inertia. Reuse existing scheduling and tracing.
2. For every matrix and seed, run bat-only at the same 10,000-evaluation cap
   and at the hybrid's initialization plus bat evaluations. Verify the shorter
   run matches the full bat-only prefix at complete checkpoints and final cost.
3. Compare hybrid versus both bat-only controls and each full-budget scaled arm
   versus original IBA. Report paired cost, recovery, phase work, direct IGA
   improvements and the CDC15 seed-29 trajectory.
4. Audit frozen settings and inputs, rebuild the shared report with optimizers
   blocked, run relevant tests and review independently.

The matched-work comparison measures what the genetic phase and its effects
on later bat proposals contributed before budgeting its calls. The equal-total
comparison charges those calls against the bat work they replace. Use the
equal-total result to decide whether IGA earns that work. Report matrix-specific
tradeoffs. This slice uses development data and prepares a candidate for fresh
validation.

## Development results

The report covers 24 new bat-only runs and 24 saved reference runs. The
scored initialization, shared checkpoints, and exact-cutoff bicluster and
score matched for each of the 12 bat-only prefixes. Every full bat-only run
had already reached its final cost by the matched-work cutoff.

| Development matrix | Hybrid cost without IGA | Hybrid cost with IGA | IGA cost change | IGA W/T/L |
| --- | ---: | ---: | ---: | ---: |
| Synthetic 42 | 1.383019 | 1.398327 | +1.11% | 0/2/1 |
| Synthetic 73 | 1.312209 | 1.312209 | 0.00% | 0/3/0 |
| Synthetic 607 | 1.502567 | 1.502567 | 0.00% | 0/3/0 |
| CDC15 | 0.807734 | 0.822869 | +1.87% | 1/1/1 |

IGA used 16,998 evaluations across the 12 runs and produced two direct
archive improvements. Both occurred on synthetic runs that tied their
bat-only counterparts by the end. IGA increased cell-Jaccard by 0.0193 on
synthetic 42 and tied on the other two synthetic matrices.

On CDC15 seed 29, the hybrid's first IGA burst began at evaluation 5,824.
Its archive score stayed at 1.066056 during that burst. At the first
checkpoint with a different best cost and equal bat work, the hybrid had
cost 1.065415 and bat-only had 1.056729. That checkpoint is at evaluation
5,920 for bat-only and 5,952 for the hybrid. Both bat-only controls finished
at 0.888371, versus 0.945944 for the hybrid and 0.796048 for original IBA.
The hybrid's 499 IGA calls made zero direct archive improvements. The gap
at equal bat work establishes an effect on the search trajectory in this
pair. The comparison includes the state handoff and the RNG draws made
during IGA.

At the CDC15 seed-29 endpoint, the hybrid retained 19 conditions versus 21
for bat-only. The condition penalty accounted for +0.050125 of the
+0.057573 cost gap. Lower mean correlation contributed +0.014040 and
higher correlation dispersion contributed +0.021185. The hybrid retained
12 genes versus 9, which reduced its gene penalty by 0.027778.

The full scaled bat-only candidate averaged 8.80% lower cost than original
IBA across the three synthetic matrices and 1.58% higher cost on CDC15. It
is the candidate from this slice for fresh validation against original IBA.

## Verification

Independent review checked all 48 saved runs and 16 paired comparisons.
The regression test runs the observer and rejects a corrupted partial-sweep
archive record. The initially selected Tk plotting backend lacked Tcl. The
report now selects Agg and rebuilds from saved runs with all optimizer entry
points blocked. The audit verified five embedded charts and matching
PNG/SVG exports.

The final full test suite passed all 439 tests. Ruff, formatting, compilation
and whitespace checks passed. Resuming the completed study verified all
saved runs and preserved their result files byte-for-byte.

[Shared report](../../results/optimizer_study/scaled_hybrid_ablation/report.html)
[Artifact audit](../../results/optimizer_study/scaled_hybrid_ablation/artifact_audit.json)
[Candidate configuration](../../results/optimizer_study/scaled_hybrid_ablation/synthetic_42/bat_only.toml)
