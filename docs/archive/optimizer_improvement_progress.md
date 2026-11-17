# Optimizer improvement progress

The study protocol is frozen in [optimizer_study.toml](../../configs/optimizer_study.toml).
The paired screen uses population 16, identical initialization and genetic operators,
10,000 evaluations, and a paper inertia denominator of 624. The existing tuned
configs are the incumbent references. Saved hybrid runs supply numerical replay
fixtures. The pilot and previously used synthetic cases remain development data.

The two real holdout studies were named before the first screen. GSE4987 tracks an
alpha-factor synchronized yeast cell cycle from the Pramila and Breeden study.
GSE15147 tracks yeast heat shock in a separate study. Both are yeast, with different
biological conditions and platforms. Raw files, column selections, preprocessing,
and fingerprints remain to be frozen before candidate selection. The synthetic
holdout seeds did not appear as matrix seeds in the existing TOML and JSON
configuration artifacts searched in this checkout.
[GSE4987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4987)
[GSE15147](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15147)

Work is proceeding in the existing checkout so the current tuned config, scripts,
and local saved results remain directly runnable.

## Bat rules

The Fig. 7 interpretation compares the valid proposal with the guide that existed
when that proposal was generated. When all evaluated masks are invalid, it falls
back to the current bat's score until the first valid proposal. The archive records
every strict best valid evaluation even when loudness rejects a position update.
The gate comparison holds that archive policy fixed.

The Fig. 8 interpretation holds the sweep-start guide, skips sparse local search
and the loudness draw, replaces the position on a valid evaluation, and leaves
loudness and pulse unchanged. The observed best at the sweep boundary becomes the
next guide, preserving the earlier best on ties. Velocity clipping and the shared
objective are retained. These choices follow the operations shown in the figures
and make the ambiguous parts of the flow executable.
[Wu, Wang and Wang](https://www.nature.com/articles/s41598-025-18326-x)

## Replays and gate screen

The synthetic 607 and CDC15 fixtures each matched all 625 saved checkpoints,
the winning mask and objective components, and the allocation of 16
initialization, 4,992 IBA and 4,992 IGA evaluations. The independent review
also compared 126 seeded runs against the starting code across all five methods
and read 65 saved runs from six experiment directories.
[Replay record](../../results/optimizer_study/final_replays/study.json)

The seed-0 GA and BA from an older 10,000-evaluation experiment also replayed
exactly. The offline hybrid report was rebuilt from a copy of its saved artifacts.
[GA and BA replay evidence](../../results/optimizer_study/ga_ba_replays.json)
[Regenerated offline report](../../results/optimizer_study/legacy_report_replay/report.html)

Across the 12 paired cases, the immediate global-best gate accepted 363 of
59,904 bat proposals. The incumbent immediate current-bat gate accepted 2,166.
On the incumbent trajectories, 1,927 proposals passed only its gate. The
immediate global-best gate raised mean cost on synthetic 42, synthetic 73, and
CDC15, and lowered it on synthetic 607. Freezing the guide with the current-bat
gate worsened average cost on all four matrices. Figure 8's combined changes
helped on synthetic 42, tied on 73, and hurt on synthetic 607 and CDC15.
The current-bat gate and immediate guide stay in the development incumbent.
[Gate results and convergence](../../results/optimizer_study/bat_policy_screen/screen.md)

## Runnable Wu-oriented references

| Config | Source rules and choices |
| --- | --- |
| [IGA](../../configs/iga_wu_ref.toml) | Inverse-cost roulette, two-point crossover, zero-floor adaptive rates, no elites, a per-offspring swap/insertion gate, and Logistic initialization. The mating rates use the saved parent fitness at generation start. Coefficients are 0.70 and 0.80 for crossover and 0.075 and 0.10 for mutation. Flat valid fitness falls back to the base rate. |
| [IBA](../../configs/iba_wu_ref.toml) | Unnormalized paper inertia, V transfer, proposal-bit flip or guide-bit copy, and the Fig. 7 gate with immediate guidance. Keeps the project's sparse local walk and velocity clamp. Uses Logistic initialization to match hybrid controls. |
| [Hybrid](../../configs/hybrid_wu_ref.toml) | One IBA sweep followed by one IGA generation, with the Fig. 8 bat policies above. Keeps bat state by position across IGA replacement. Uses one evaluation archive and the same objective as both standalone arms. |

The author code, exact source settings, and the target optimum in Wu Eq. (8)
remain unknown. The references use the project's shared signed Pearson and size
objective. All three complete 10,000 evaluations through the normal CLI.
Phase-only parity tests compare masks, scores, and checkpoints through a
partial final phase. Hybrid initialization is set by `[hybrid]`.
Explicit hybrid operator settings take precedence over standalone phase settings.
Existing IGA configs preserve their bit-flip default and the legacy hybrid
continues to select its own mutation.
[Reference reports](../../results/optimizer_study/wu_references)

### Standalone development comparison

The standalone screen ran 72 trials at 10,000 evaluations each. The Wu IGA
bundle had higher mean cost than tuned IGA on all four matrices. For
synthetic 42, Wu IGA's final biclusters averaged 21.3 genes and 0.025 mean
correlation, versus 4.3 genes and 0.819 for tuned IGA. Wu IGA's larger blocks
improved the gene-size term, but their correlation and dispersion accounted
for the higher cost. The bundle-level test leaves each operator's individual
contribution open.

The Wu IBA reference beat tuned IBA on synthetic 607 and CDC15. Changing only
its mutation to ordinary bit flips improved cost on synthetic 42 and 73,
and raised cost on synthetic 607 and CDC15. Normalized inertia helped on
synthetic 73, tied on 607, and raised cost on 42 and CDC15. The evidence supports
keeping both IBA mutation rules available for the next comparison.
[Standalone results and convergence](../../results/optimizer_study/standalone_screen/screen.md)

## First hybrid allocation screen

The fixed scheduler holds paper inertia's denominator at 624, advances it on
the bat clock, and records phase intervals for bat-heavy schedules. The three
handoffs tested carry state by slot, copy state by survivor provenance, and
preserve the bat population while the genetic offspring can improve the archive.
The two alternative handoffs use the 1:1 schedule. Comparisons at 2,000 evaluations
use the same four development matrices and optimizer seeds as the gate screen.
All 156 runs reached their assigned budget, including exact phase-only controls.

The 7:1 split spent 1,744 bat and 240 genetic evaluations after initialization.
It lowered mean cost versus 1:1 on every matrix by 1.15% to 13.91%. It beat tuned
IBA at equal total work on synthetic 42 and CDC15. It beat the best of its two
independent matched-work phases on synthetic 42 and 73. Synthetic 607 lost on
both comparisons, and on CDC15 the apparent equal-budget gain disappeared
when compared with its own phase-work controls. These data support carrying
forward 7:1 and 3:1, with 1:1 as the reference at the next budget.
[Allocation results and convergence](../../results/optimizer_study/allocation_screen/screen.md)

The phase records verify time ordering and budget intervals. Bounded inertia
uses the actual reachable number of bat sweeps. Keep it out of fixed-denominator
allocation contrasts unless the horizon policy is extended.

## Stagnation-triggered IGA at 5,000 evaluations

The new `stagnation_iba_iga_v3` variant counts IBA sweeps without a strict gain
in the best-evaluated archive. A gain by either phase resets the stagnation
count. Once the count reaches eight, IGA runs one generation. A subsequent
optional burst needs at least four more IBA sweeps. An unsuccessful IGA
generation retains the stagnation count.

For post-initialization budget `B`, the scheduler reserves `ceil(0.05 * B)`
evaluations and caps IGA at `floor(0.30 * B)`. Once the remaining budget is
all reserved, IGA uses the balance in consecutive generations. The last IBA
sweep and last IGA generation can be partial. The reserve is a separate
reason in the trace, so those final generations are distinguishable from
cooldown-governed bursts. Runs with an undersized work budget, iteration
ceiling, or paper inertia horizon fail validation. The ceiling must cover
the maximum possible bat sweep count, and the comparison used the same
paper inertia denominator of 624 for all matched bat phases.

The screen ran 192 paired trials across synthetic 42, 73, 607, and the CDC15
pilot with optimizer seeds 0, 11, and 29. It compared fixed 1:1, 3:1, and 7:1
allocation, the triggered schedule, and independent phase controls at each
run's actual allocation. Hashes of the ordered, repaired initial masks and
their scores matched within each phase-control pair. The standalone
comparison used tuned IGA, tuned IBA, Wu IBA, and the Wu IBA ordinary bit-flip
ablation. Each 5,000-evaluation arm used the same objective and assigned work
budget. The convergence plots carry forward each seed's last recorded best
cost at the union of observed evaluation counts.

| Matrix | Best hybrid at 5,000 | Cost | Best screened standalone | Cost |
| --- | --- | ---: | --- | ---: |
| Synthetic 42 | 7:1 | 1.398327 | Wu IBA, ordinary bit flips | 1.383019 |
| Synthetic 73 | 3:1 | 1.312209 | Tuned IBA | 1.312209 |
| Synthetic 607 | Stagnation | 1.488595 | Tuned IGA | 1.462079 |
| CDC15 pilot | 1:1 | 1.493601 | Wu IBA | 1.472214 |

The stagnation schedule's mean cost was lower than the best per-seed
independent phase result on all four matrices. It lost against the strongest
screened standalone at equal total budget on all four. Genetic bursts used
8.0%–17.0% of post-initialization work per run. They repeated 7,749 of 8,384
evaluated masks and produced three direct archive improvements. On synthetic
73, the triggered hybrid gained most against its matched phases even though
its IGA made zero direct archive improvements. Handoff and the shared random
stream can both change later bat proposals. Attribution between those
mechanisms remains open.

Runs save per-phase evaluation intervals, invalid and repeated counts,
archive source and mask before and after each phase, and accepted-population
statistics at checkpoints. The saved archive snapshots bracket an entire
phase. The later handoff screen records the incoming and outgoing bat population.
[5,000-evaluation comparison and shared plots](../../results/optimizer_study/stagnation_screen/screen.md)

## Genetic refinement

The refinement screen took the 7:1 and stagnation schedules and changed one
operator setting at a time. Each full arm used 5,000 evaluations and the same
bat policy, handoff, initialization, and objective. The study ran 300 trials,
including the 1:1 reference, four screened standalones, and isolated phases
matched to each hybrid run's work.

The archive mating policy freezes the best evaluated mask and score at the
start of the IGA phase. Each mating pairs that mask with a distinct,
positive-weight roulette donor. It always attempts crossover, so this is a
joint change in parent choice and crossover behavior. When the chosen cuts
miss all differences, one randomly selected differing locus is exchanged.
Exchanging every differing locus can return the parental masks in reverse order.
When no donor qualifies, both children start from separate archive copies and
use the configured base mutation rate. The run records that fallback.

The one-bit edit arm takes its edit branch with probability 0.25 per child.
That branch repairs the raw child and chooses the gene or condition segment
with equal probability. It samples uniformly from bits that can be flipped
without crossing the segment minimum. If the first segment has no feasible
edit, it tries the other segment. The remaining branch uses the original
adaptive permutation mutation. Each admitted child uses one objective call.

| Matrix | Best fixed or triggered archive arm | Mean cost | Strongest screened standalone | Mean cost |
| --- | --- | ---: | --- | ---: |
| Synthetic 42 | 7:1 archive | 1.436967 | Wu IBA with bit flips | 1.383019 |
| Synthetic 73 | Stagnation archive | 1.312209 | Tuned IBA | 1.312209 |
| Synthetic 607 | 7:1 archive | 1.427316 | Tuned IGA | 1.462079 |
| CDC15 pilot | 7:1 archive | 1.432359 | Wu IBA | 1.472214 |

With fixed 7:1, archive mating raised the number of valid novel genetic masks
from 927 to 1,996 at the same 7,392 evaluations. Direct IGA archive gains
increased from 2 to 153, including 126 gains on CDC15. Mean final cost improved
on synthetic 607 and CDC15 and worsened on synthetic 42 and 73. On synthetic
607 and CDC15, the archive arm beat both the equal-budget standalone benchmark
and the independent phase-matched controls. On synthetic
73, IGA gained an additional 0.069527 in mean cost reduction, while subsequent
IBA lost 0.200942 in mean cost reduction. The net regression was 0.131415.
The phase accounting locates the loss in bat work. A separate handoff
contrast is needed to distinguish changed bat state and population from the
effect of changed random draws.

One-bit edits increased valid novel candidates from 927 to 2,177 under 7:1
and from 635 to 2,589 under stagnation. They yielded nine direct gains under
7:1 and three under stagnation. Despite their higher novelty, the edited
arms tied the strongest standalone on synthetic 73 with stagnation and
finished behind it elsewhere. Carry the two archive mating schedules into the
handoff comparison, with the corresponding unmodified operators as controls.
[Refinement comparison, phase diagnostics, and shared plots](../../results/optimizer_study/refinement_screen/screen.md)

## Bat-state handoff

Ruling: Test both existing alternatives because each lowered cost on at least
one earlier development matrix. Cross them with the two archive mating
schedules and preserve the original slot policy as their control. The screen
uses 5,000 evaluations, population 16, paper inertia horizon 624, and the
same four matrices and three optimizer seeds. It records 372 trials including
matched phase controls and the four screened standalone methods.

| Schedule and archive handoff | Synthetic 42 | Synthetic 73 | Synthetic 607 | CDC15 |
| --- | ---: | ---: | ---: | ---: |
| 7:1, retain slots | 1.436967 | 1.497394 | 1.427316 | 1.432359 |
| 7:1, reset new bats | 1.436967 | 1.441394 | 1.468592 | 1.434201 |
| 7:1, keep bats | 1.476233 | 1.653194 | 1.470979 | 1.444722 |
| Stagnation, retain slots | 1.438679 | 1.312209 | 1.491110 | 1.434694 |
| Stagnation, reset new bats | 1.436967 | 1.312209 | 1.502330 | 1.412130 |
| Stagnation, keep bats | 1.438679 | 1.342386 | 1.529998 | 1.468773 |
| Strongest screened standalone | 1.383019 | 1.312209 | 1.462079 | 1.472214 |

Keeping the previous bat population raised cost against the slot policy on
seven of eight schedule–matrix combinations and tied the other. Resetting
state improved 7:1 on synthetic 73, worsened it on 607 and CDC15, and tied
on 42. Under stagnation it improved synthetic 42 and CDC15, tied on 73,
and worsened on 607. These results support keeping slot inheritance and
the reset policy available for the next parameter selection.

On CDC15, stagnation plus reset reached mean cost 1.412130. Its mean IGA
archive reduction was 0.093068 versus 0.090810 with retained slots. The bat
reduction in sweeps immediately following IGA increased from 0.005256 to
0.016181 per run, with an additional increase from 0.455504 to 0.464886
in other bat sweeps. Their sum accounts for the 0.022564 lower final cost.
Both phases contributed to the gain.

Every recorded transfer stores the ordered mask/score digest and bat-state
digest before and after handoff, the best accepted bat, and slot changes.
A separate diagnostic replay verified all checkpoints through the first
following bat sweep for 72 runs. Within each paired seed and schedule,
the scored genetic population, archive mask and cost, incoming bat state,
and RNG state matched before the three different handoffs. The replay keeps
the original full budget and horizon and stops by an observer after that
bat checkpoint. It makes no extra objective calls.

For CDC15's first stagnation transfer, resetting raised accepted proposals
in the next bat sweep from 1/48 to 12/48 across the three seeds. It produced
three new archive bests versus zero with slot inheritance. Average proposal
cost was 1.640613 versus 1.638808, while the mean accepted population cost
fell from 1.618343 to 1.613697 after resetting, versus 1.618004 with retained
slots. Resetting changes velocity, loudness and pulse together. The observation
shows greater acceptance and archive progress under that complete policy.

Carry 7:1 with retained slots and both stagnation handoffs into active-parameter
selection. The fixed 7:1 reset arm loses the improvement over tuned IGA on
synthetic 607, while stagnation reset improves the CDC15 pilot. A wider
development comparison can test whether that choice generalizes.
[Handoff results and shared convergence](../../results/optimizer_study/handoff_screen/screen.md)
[First-transfer replay and raw observations](../../results/optimizer_study/handoff_screen/handoff_prefixes.md)

Verification for this stage passed all 359 tests, Ruff checks and formatting,
compilation, and the diff whitespace check. Saved-report regeneration succeeded.
The evidence audit checked 372 unique runs, 156 full-budget runs, all 72
archive handoff runs against their phase controls, and 72 diagnostic prefixes.

## Active parameter selection

The declared search contains 12 configurations. Nine cross population sizes
16, 32, and 50 with the three shortlisted schedule/handoff families. Three
more vary the active genetic and bat mutation probabilities together with a
3:1 allocation or cooldown of 2 or 8. The first stage uses 2,000 evaluations
on the four screening matrices and three seeds. The best six advance to
5,000 evaluations on seven synthetic matrices plus CDC15 with seeds 0, 11,
19, and 29. Three advance to the 10,000-evaluation development selection.
Every stage includes the current hybrid at the common paper horizon, tuned
IGA and IBA, and the two screened Wu IBA settings.

Ranking averages each candidate's relative cost difference against the
strongest standalone seed mean within a matrix, then gives each matrix equal
weight. The same fixed horizon of 624 is used across candidate budgets and
population sizes. The selected hybrid is exported with an experimental
development label before its exact phase-control reruns. The study saves the
candidate grid, effective settings, protocol digest, ranked stages, raw
artifacts, and shared plots.

The 2,000-evaluation stage advanced stagnation reset with population 16,
3:1 with population 32 and lower mutation, stagnation slots with population
16, 7:1 with populations 16 and 32, and stagnation reset with population 32.
The 5,000-evaluation stage advanced stagnation slots with population 16,
stagnation reset with population 32, and 7:1 slots with population 16.

The 10,000-evaluation stage selected stagnation with state reset and population
32. All three finalists retain archive-centered roulette mating. The selected
configuration uses eight stagnant bat sweeps and a four-sweep cooldown, bat
mutation probability 0.03846153846, and base genetic mutation probability 0.1.
It retains paper inertia and adaptive mutation. Archive mating forces
crossover, as declared in the refinement experiment.
[Runnable experimental config](../../results/optimizer_study/active_retuning/selected_config.toml)

| Development outcome | Selected hybrid |
| --- | ---: |
| Mean synthetic cost gain vs strongest standalone | −3.12% |
| Descriptive synthetic dataset bootstrap interval | [−4.69%, −1.48%] |
| Mean synthetic cost gain vs current hybrid | +0.78% |
| Mean synthetic cell-Jaccard difference vs strongest standalone | −0.0564 |
| CDC15 cost gain vs strongest standalone | +2.47% |
| CDC15 cost gain vs current hybrid | +7.98% |

This is an experimental selection. The synthetic cost regression exceeds the
2% cross-domain limit, and the recovery loss exceeds the 0.02 margin. The
CDC15 improvement meets the minimum cost effect on that pilot. Evidence from
the reserved matrices is needed for a broader claim.

Matched independent phase controls improved mean cost over the hybrid on
synthetic 1213, tied it on 123, and lost on the other six matrices. On synthetic
73, coordination lowered mean cost by 0.072130 compared with the independent
phase allocation, but full-budget tuned IGA still beat the hybrid by 5.30%.
The cooperation recovered part of the opportunity cost without exceeding the
stronger complete standalone. On CDC15, the hybrid beat both the matched
controls by 0.062438 cost and the strongest full-budget standalone by 2.47%.
The IGA phase produced 131 direct archive improvements across the four pilot
seeds, compared with seven across all 28 synthetic cases.

The study completed 876 trials. The three budget stages contain 204, 352 and
256 trials, and the selected hybrid has 64 exact phase-control trials. Each
final dataset has four seeds and a separate shared convergence plot. Raw
tables include objective components, selected dimensions, recovery and phase
work. The experimental export precedes the matched-control reruns. The
finalists and reference settings are frozen in the saved trial manifests.
[Selection tables, phase comparisons and plots](../../results/optimizer_study/active_retuning/selection_report.md)
[Machine-readable development evidence](../../results/optimizer_study/active_retuning/development_evidence.json)

The resume audit normalizes CSV paths before comparing their identities,
verifies current input fingerprints, and preserves incomplete jobs before a
retry. The focused tests cover those failures, paired-seed coverage, matrix
weighting, reference selection by seed mean, and exact config round-trips.
All 366 tests passed after the resume fixes. Ruff, formatting, compilation and
diff checks passed. The final audit matched the exported settings to all
32 winning trials, verified 876 unique study runs and eight PNG/SVG pairs,
and checked both biological subset hashes. Resuming the completed study
regenerated its tables and plots using the saved trials.

## Frozen real-data holdout

The two public GEO series named before screening have now been downloaded.
The source files and deterministic, complete-case ORF subsets are fingerprinted
in their provenance records. GSE4987 contributes a 256 × 25 matrix from its
first time course. GSE15147 contributes a 256 × 6 DBY8268 heat-shock series.
The six-column heat-shock matrix has a different condition count from the
training cases, which will be handled as a separate matrix-level comparison.
The final holdout remains reserved for the next evaluation.
[Data preparation and source records](../../data/README.md)

## Final holdout benchmark

The selected configuration was frozen before evaluating six reserved
synthetic matrices and the two GEO subsets. The primary comparison uses
four optimizer seeds and twelve methods at 10,000 evaluations, followed by
64 selected-hybrid phase controls. The serial and larger-budget checks are
defined in the final harness.

The primary hybrid gain is −3.67% on synthetic cases with dataset bootstrap
interval [−6.19%, −1.25%]. Recovery differs by −0.0214 cell-Jaccard from the
strongest standalone benchmark. Mean gain against the incumbent hybrid is
+0.55%, below the declared 1% minimum.

Original IBA wins both biological matrices. Its cost is 1.031764 on the
cell-cycle matrix and 1.835098 on heat shock, versus 1.472207 and 2.351387
for the selected hybrid. The cost increases are 42.69% and 28.13%.
The final benchmark repairs the earlier comparison gap by including the
original IBA control omitted from development tuning. The hybrid's gain
against the older hybrid does not establish an advantage over that control.

No new source-inspired extension was promoted. SBAGO's exemplar flow,
density-based BA and a full OAEVOB comparator remain deferred under the
optional-source scope. Their required representations and counted
operators are recorded in the final method summary.
[Final method decisions and results](optimizer_final_summary.md)
[Primary offline report](../../results/optimizer_study/final_holdout/primary/report.html)

### Completed larger-budget and timing checks

The 20,000-evaluation sensitivity finished after the primary analysis was
frozen. It includes nine methods, including original IBA under the frozen
rule that carries forward primary winning standalone methods. It uses
eight matrices, two optimizer seeds, and 32 exact phase controls: 176 trials.
Together with the 448 primary trials, the final study preserves 624 trials.

The selected hybrid's synthetic gain is −5.07%, with a dataset-bootstrap
interval of [−9.22%, −1.44%]. Its recovery difference is −0.0234. Original
IBA remains the strongest biological control: selected-hybrid costs are
48.53% higher on GSE4987 and 21.30% higher on GSE15147. Both promotion checks
fail again. The sensitivity changes optimizer-seed coverage and rescales
paper inertia's horizon to 1,249; it does not isolate an extra-budget effect.
The final outcome keeps the candidate experimental and preserves all
reference configurations without exporting a new recommended default.

The final serial sample contains 54 observer-free optimizer measurements:
nine methods, two matrices and three repeats at 1,000 evaluations. It adds
every primary winning standalone, including original IBA, to the initial
six-method sample. The original 36 measurements remain preserved in a
separate CSV. The final sample ran with one BLAS thread after the worker pool
and tests finished; its hardware and scope are recorded alongside the CSV.
[Sensitivity offline report](../../results/optimizer_study/final_holdout/sensitivity/report.html)
[Timing environment](../../results/optimizer_study/final_holdout/timing_environment.json)

### Final verification

The full suite passed 370 tests. The final focused report and ablation checks
passed 11 tests; Ruff, formatting, compilation and whitespace checks passed.
Both reports rebuilt from saved artifacts while all five optimizer entry
points were patched to raise on invocation. Each report embeds twelve valid
PNG images and requires no external image, script or stylesheet download.
The convergence plot and both GSE4987 heatmaps were inspected visually.

The audit validated every completed job against its frozen trial settings,
eight dataset fingerprints, unchanged algorithm-source and selected-config
hashes, identical scored initial populations for the phase controls, exact
phase evaluation totals, reconstructed costs, paired seed counts, exported
gene/condition IDs and 256-gene eligible backgrounds. Sixteen shared
convergence plots have matching PNG/SVG exports. All 624 individual trial
TOML exports round-trip and resolve to their saved run settings; they write
replays to a separate output location and do not recommend a default.
[Machine-readable final audit](../../results/optimizer_study/final_holdout/artifact_audit.json)

Milestones 6–7 are complete. Earlier unchecked experiments and the optional
full algorithms from other sources remain separately scoped follow-up work.
KEGG enrichment remains downstream of ID mapping and a specified corrected
testing protocol. Neither was required to establish the measured failure of
hybrid promotion, and neither is presented as completed here.

## Original IBA parity foundation

The approved next task establishes an IBA-only hybrid matching the original
standalone IBA before testing a genetic phase. The new runnable configuration
is configs/hybrid_original_iba_parity.toml. It preserves population 50,
uniform initialization, ordinary bit flips with probability 1/(genes +
conditions), the original acoustics and bounded arctangent inertia. IGA is
explicitly disabled; its section remains present for schema validation.

All 46 new regression cases pass. Across three matrix shapes, three optimizer
seeds and five budget/iteration cases, they compare every evaluated proposal,
accepted population at checkpoints, RNG state, objective components, selected
mask and numerical history. They cover initialization-only work, one proposal,
partial and full sweeps, and iteration-limit stopping. A saved-experiment
round trip also matches the original standalone configuration.

The existing shared bat phase needed no changes. Before enabling IGA, the
next experiment must account for bounded inertia's denominator: it uses the
reachable bat-sweep count, which can change when work is assigned to IGA.
That clock effect needs to be controlled or measured separately from genetic
refinement. No final holdout cases are used for the parity proof.
[Task plan and ledger](original_iba_parity_plan.md)

The full-budget proof verified 12 pairs (24 runs) on synthetic 42/73/607 and
the 256 × 23 CDC15 development matrix, using optimizer seeds 0/11/29. All
proposals and accepted checkpoint populations have equal hashes; final RNG
states, 200 numerical checkpoints, objective components, selected biclusters
and stopping reasons match. Each hybrid spent 50 initialization and 9,950
bat evaluations with no IGA work. The full suite passed 416 tests. Independent
review found no issues; Ruff, formatting, compilation and whitespace checks
passed. These results establish parity without changing optimizer code.
[Shared parity report](../../results/optimizer_study/original_iba_parity/report.html)
[Exact numerical evidence](../../results/optimizer_study/original_iba_parity/parity_audit.json)

## Original IBA with genetic refinement

The optional inertia_horizon now supports bounded arctangent inertia as
well as the printed paper schedule. Missing values retain the prior
interpretation. Standalone and hybrid callbacks use an explicit denominator
consistently, and schedulers reject a horizon shorter than reachable bat work.
The 12 full-budget IBA-only runs replay the prior numerical histories exactly.

The new development study freezes original IBA's population 50, uniform
initialization, ordinary automatic mutation and acoustics. The genetic
bundle uses archive roulette, permutation mutation, eight stagnant sweeps,
four-sweep cooldown, 5–30% work reservation and reset-new-bat handoff. It
compares a common denominator of 199 with the enabled hybrid's reachable
bound of 190. Two phase controls per enabled run retain the full run's
denominator, exact phase work and scored initial population.

All 84 trials finished on development matrices 42/73/607 and CDC15 with
seeds 0/11/29: 36 full runs and 48 controls. At common horizon 199, synthetic
mean cost is 0.1243% higher with IGA, and CDC15 cost is 0.6922% higher. The
reachable-horizon variant gains 0.0355% on synthetic cases and loses 0.7382%
on CDC15. The difference between horizon policies is measured separately.
These small, development-only effects establish neither superiority nor
equivalence. No tuning or default promotion followed the results.

The fixed-clock IGA phase spends about 1,567–1,683 calls per synthetic run;
97.3–97.6% are repeats, with zero direct archive gains on matrices 42 and 607
and one gain across all three seeds on 73. CDC15 reserves 498 genetic calls
per run, with 90.1% repeats and three direct gains across its three seeds.
The fixed-clock hybrid loses to independent matched-work phases on three
matrices and ties on one. This measures limited useful genetic work under
the tested bundle; it does not isolate a single operator as the cause.

Independent review identified a saved-report validation gap. Reports now
validate every trial against frozen matrix fingerprints/shapes, seed coverage,
algorithm, settings and budget before writing outputs. Four negative
regression cases verify those failures, and all 17 focused clock/study
checks pass. The final full-suite verification is recorded in the task ledger.
[Shared development report](../../results/optimizer_study/original_iba_refinement/report.html)
[Per-matrix horizon effects](../../results/optimizer_study/original_iba_refinement/analysis.json)
[Plan and execution ledger](original_iba_refinement_plan.md)

Final verification after the review fix passed 433 tests. Ruff, formatting,
compilation and whitespace checks passed. Two historical paper-hybrid
fixtures replayed numerically, alongside all 12 original-IBA controls. The
report rebuilt with every optimizer entry point blocked. Its seven embedded
images and four convergence PNG/SVG pairs passed the artifact audit, which
also validates all 84 trials, frozen fingerprints/settings/seeds, phase
budgets, scored initial populations and objective components. No default
configuration or old benchmark result was changed.
[Final artifact audit](../../results/optimizer_study/original_iba_refinement/artifact_audit.json)

## Add/remove mutation on original IBA

The 84-trial development study compared original IBA, the fixed-horizon
permutation hybrid, and the same hybrid with a 25% per-child chance of one
feasible gene or condition edit. The edit branch runs after repair and
replaces permutation mutation for that child. All full runs used 10,000
evaluations and the same bounded inertia horizon of 199.

| Matrix | Novel valid IGA masks per run, permutation → edit | IGA repeats, permutation → edit | Cost gain vs permutation | Cost gain vs IBA-only |
| --- | ---: | ---: | ---: | ---: |
| Synthetic 42 | 45.0 → 143.7 | 97.32% → 91.12% | +0.23% | +0.11% |
| Synthetic 73 | 39.7 → 124.3 | 97.61% → 92.14% | 0.00% | 0.00% |
| Synthetic 607 | 37.7 → 137.7 | 97.57% → 91.58% | −0.35% | −0.60% |
| CDC15 | 49.3 → 162.3 | 90.09% → 67.40% | −0.29% | −0.98% |

On CDC15 the edit produced five direct genetic archive improvements across
three seeds, compared with three from permutation. The edited hybrid still
lost against IBA-only on all three seeds. Equal-weight synthetic mean cost
rose 0.04% versus permutation, with a mean cell-Jaccard change of −0.0033.
Producing more distinct masks was insufficient to improve the final score
under this edit rule. The result applies to the tested development cases.

All 24 full control runs reproduced their previous numerical histories and
selected masks. The audit verified 48 matched phase controls, all paired
initialization hashes, and seven embedded images. Both study reports rebuilt
from saved results with optimizer calls blocked. The earlier report rebuilt
byte-for-byte in a separate directory. The full suite passed 436 tests.
[Shared report](../../results/optimizer_study/original_iba_novelty/report.html)
[Artifact audit](../../results/optimizer_study/original_iba_novelty/artifact_audit.json)

## Dimension-scaled bat mutation

In 36 development trials at 10,000 evaluations, changing the selected hybrid
from fixed `2/52` to `1/(genes + conditions)` reduced CDC15 mean cost by
38.25%. Observed gates fell from 10.74 to 1.00 per bat proposal, and the
resulting masks differed from the guide by 0.99 bits on average instead of
10.54. The resulting biclusters had higher mean correlation and lower
correlation dispersion. The scaled hybrid's CDC15 mean cost was 3.49% higher
than original IBA's, despite winning two of three seeds. On synthetic matrices the scaled
hybrid's mean cost improved 2.45% relative to the fixed hybrid, with a 6.00%
regression on matrix 607 and a mean cell-Jaccard increase of 0.0588.

All 438 tests passed. The report rebuilt from saved runs with optimizers
blocked. The full cost and mutation breakdown appears in the study report.
[Shared report](../../results/optimizer_study/hybrid_mutation_scaling/report.html)
[Protocol and verification](hybrid_mutation_scaling_plan.md)

## IGA on the dimension-scaled hybrid

At 10,000 evaluations, keeping IGA raised mean cost by 1.11% on synthetic
42 and 1.87% on CDC15. The other synthetic means tied. Across the 12 paired
seeds, the hybrid had one win, nine ties and two losses. The exact matched
bat-work controls already reached the same scores as the full-budget
bat-only runs. IGA scored 16,998 proposals and made two direct archive gains.

CDC15 seed 29 first diverged at equal bat work after the first IGA burst,
which did not improve the archive. Both bat-only controls ended at cost
0.888371, versus 0.945944 for the hybrid. Original IBA reached 0.796048.
The full scaled bat-only configuration is the candidate from this
development comparison for fresh validation against original IBA.
[Shared report](../../results/optimizer_study/scaled_hybrid_ablation/report.html)
[Detailed results and verification](scaled_hybrid_ablation_plan.md)

## Fresh validation of the scaled bat-only candidate

The candidate and original IBA ran on eight fresh synthetic matrices and
two new GEO yeast subsets. All 80 runs spent 10,000 evaluations. The scaled
candidate cost 0.46% more on average on the synthetic matrices, with a 95%
matrix bootstrap gain interval of [−1.67%, +0.50%]. Mean cell-Jaccard
decreased by 0.0066. Cost gains were 0.01% on GSE28 and 0.31% on GSE13097.
The candidate missed both synthetic cost criteria. Original IBA remains the
assignment's baseline recommendation.

The saved biological membership table and two 256-gene backgrounds support
the pathway analysis. The frozen protocol records GEO source and platform
hashes, exact samples, probe mappings, and data fingerprints.
[Shared validation report](../../results/optimizer_study/scaled_iba_validation/report.html)
[Protocol and detailed results](scaled_iba_validation_plan.md)

## KEGG pathway enrichment

The analysis tested 416 pathway overlaps across all 16 fresh-validation
biclusters. It used each matrix's 256 eligible genes and one global
Benjamini–Yekutieli adjustment. All adjusted probabilities were 1.00.
The smallest raw p was 0.007602 for GSE28 metabolic pathways, with eight
observed genes versus 3.27 expected. Seven runs shared that result. These
repeated searches describe algorithm stability on the same matrix. The
analysis records KEGG mapping coverage and supports Chapter 4.5.
[Chapter 4.5 draft](../kegg_enrichment_results.md) · [Shared report](../../results/optimizer_study/kegg_validation/report.html)
