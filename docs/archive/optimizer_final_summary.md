# Optimizer study for Chapters 3 and 4

For the evaluated biclustering problem, we assess the paper's choice to run a full IGA generation after every IBA sweep as a poor allocation of the evaluation budget and unlikely to outperform pure IBA consistently. In the GSE4987 reconstruction with dimension-scaled mutation, its mean cost is 1.233 versus 0.936 for its bat-only counterpart at 10,000 evaluations across four paired seeds. This assessment concerns the reconstructed schedule and tested protocol. The authors' exact implementation remains unverified. [Schedule ablation results](../../results/optimizer_study/gse4987_cause/wu_iga_pairs.csv)

## Implemented method and source decisions

The report compares twelve frozen methods on reserved cases. The selected
experimental hybrid was chosen using the development objective before the
holdout outcomes were opened. The runnable paper-oriented references and the
original project configurations remain available for comparison.
Original IGA and IBA name the project's pre-tuning configurations. Wu labels
identify the later paper-oriented references.

| Mechanism | Source | Implemented rule | Use and evidence |
| --- | --- | --- | --- |
| Encoding | Wu, Fig. 8 | One Boolean vector contains all gene indicators followed by condition indicators. Decoding selects the corresponding submatrix. | Shared across every arm. Repair adds only enough selected coordinates to meet the minimum dimensions. |
| Initialization | Wu, Eq. (12) | Logistic coordinates are thresholded at 0.5, with no burn-in and bounded reseeding for degenerate or repeated orbits. | Declared interpretation in the Wu references and selected hybrid. The baseline and tuned standalone initializers retain their original settings. |
| Bat velocity and binary transfer | Wu, Eqs. (1) and (3) | Signed position-minus-guide recurrence, real velocity, and V-shaped arctangent transfer to bit flips. | The equation mechanisms are retained. Velocity clipping is a declared numerical deviation. |
| Bat inertia | Wu, Eq. (2) | The unnormalized arctangent equation is available alongside the bounded project schedule. | Paper references and selected hybrid use the printed equation. The reference horizon is 624 in the primary comparison and 1,249 in the larger-budget sensitivity. |
| Best-guided bat mutation | Wu, Eq. (4) | A gated bit flips the proposal coordinate. The remaining coordinates copy the guide. | The operand choice is an interpretation. The selected hybrid uses this rule. Ordinary flips remain a separately measured control. |
| Position acceptance | Wu, Fig. 7 | The reference compares the proposal with the guide before evaluation and applies loudness. | The selected hybrid instead compares with its current bat. The development gate experiment found greater acceptance and lower mean cost under this project choice on most tested matrices. |
| Figure 8 position update | Wu, Fig. 8 | The Fig. 8 reference freezes the guide for a sweep, skips the sparse local branch, and replaces a position on a valid proposal. | This executes the operations shown in the figure as an explicit interpretation. The selected hybrid uses immediate guidance and the current-bat gate. |
| Genetic reference operators | Wu, Eqs. (6), (10)–(11), Figs. 2–3 | Inverse-cost roulette, two-point crossover as a multipoint choice, zero-floor adaptive rates, swap/insertion, and no elites. | Shared phase functions make the standalone reference and isolated hybrid phase numerically comparable. Parent fitness is saved at phase start. Flat fitness uses the configured base rate. |
| Archive mating | Project extension | Pair the phase-start archive with a distinct positive-weight roulette donor. Force crossover and exchange a differing locus if the cuts miss all differences. | Selected after development tests. This changes both parent choice and crossover frequency. A mutation-only fallback is counted when no donor qualifies. |
| Genetic mutation | Wu reference plus project probe | The reference gates swap/insertion per child. A separate probe replaces that branch with one feasible gene or condition add/remove with probability 0.25. | The selected hybrid retains permutation mutation. Add/remove increased novelty and did not provide consistent cost gains. |
| Handoff | Unspecified in Wu | Keep state by slot, preserve state only for proven survivors, or keep the bat population while IGA can improve the archive. | The selected hybrid resets state for evaluated children. The handoff screen and first-transfer replays measure its impact on later bat work. |
| Phase allocation | Wu, Fig. 8, and project extension | The reference alternates 1:1. The selected method runs IGA after eight stagnant bat sweeps with a four-sweep cooldown and reserves 5–30% of post-initialization work for IGA. | The selected schedule has its own variant ID. Evaluation intervals and trigger reasons are verified in saved artifacts. |
| Objective | Wu, Eqs. (14)–(16) | Minimize 1 − mean signed pairwise Pearson + population correlation SD + 1/genes + 10/conditions. | Fixed across all methods. Population SD and pairwise signed Pearson are recorded interpretations. The target optimum needed by the separate Eq. (8) fitness remains unresolved. |
| Archive and output | Project accounting choice | Every valid strict improvement enters the independent best-evaluated archive, even when position acceptance rejects it. One best bicluster is returned. | Every proposed mask spends one objective call, including duplicates, invalid masks and repairs. |

The source method is Wu, Wang and Wang. The author datasets, full MATLAB
settings and executable reference code were unavailable for this comparison.
The independent public matrices and project objective support a controlled
comparison of the implemented mechanisms.
[Wu et al.](https://www.nature.com/articles/s41598-025-18326-x)
[Detailed fidelity audit](../algorithm_fidelity_audit.md)

## Scope of the other related methods

| Source | Coverage in this project | Decision |
| --- | --- | --- |
| Shehab et al. | Review background for BA, binary transfer and local/global control. | Source reviewed. The review describes several variants and supplies no unique fifth implementation. |
| Bi et al., SBAGO | Its persistent per-bat learned exemplars and exemplar tournament are outside the implemented shared-population flow. | Source reviewed. Defer a binary exemplar adaptation until it has its own operator definition and budgeted reference. |
| Al-Asadi and Al-Mamory | Density-based two-pool initialization, chaotic local search and temporary-population restart were reviewed. | Source reviewed. The current Logistic initializer alone supplies none of those full mechanisms. Defer the density/restart algorithm to a separate experiment. |
| Galindo-Hernández et al., OAEVOB | The gene/condition edit probe explores a related structural operation using the current binary objective. | Source-inspired probe. Full OAEVOB requires its integer encoding, SBX, VEt, ACV, online adjustment and multi-bicluster overlap protocol. Defer a full comparator to that protocol. |

These optional extensions were deferred while the project established clean
Wu-oriented references and tested the selected hybrid on reserved cases.
They can be revisited with a named binary adaptation or the source
representation, a counted evaluator, and an independent development screen.
[Related-source mapping](implementation_overview.md)

## Data and evaluation protocol

Development used seven synthetic matrices and the CDC15 pilot. The final
comparison uses six reserved synthetic matrices, four reserved optimizer
seeds, and two independent yeast studies. The biological matrices contain
256 genes across 25 cell-cycle conditions and six heat-shock conditions.
Their sample choices, filtering, processed fingerprints and raw-source hashes
were frozen before the final evaluation.
[Data provenance](../../data/README.md)

The primary budget is 10,000 evaluations per method and case. It includes
GA, BA, original and tuned IGA/IBA, Wu-oriented IGA/IBA/hybrid references, the
strongest development IBA ablation, the incumbent hybrid and the selected
hybrid. The selected hybrid's exact bat and genetic work is also rerun as
independent controls from identical scored initial populations.

The 20,000-evaluation sensitivity starts after the primary analysis is
frozen. It uses seeds 7 and 17, the frozen practical controls and any
additional standalone that wins a primary matrix. Paper inertia uses a
common denominator of 1,249 at this larger cap. Its result therefore
includes that predeclared horizon rescaling.

The strongest standalone benchmark is chosen by mean cost across paired
seeds within each matrix. Relative effects give each matrix equal weight.
The synthetic interval resamples matrices with a fixed seed. Each real
study's effect is shown individually. The promotion checks include cost,
recovery and other-domain regression margins declared before screening.

## Chapter 4 artifacts

### Primary results at 10,000 evaluations

The selected hybrid fails the declared promotion checks. Its mean cost is
3.67% higher than the strongest standalone benchmark across six reserved
synthetic matrices. The bootstrap gain interval is [−6.19%, −1.25%], and
mean cell-Jaccard recovery falls by 0.0214. Compared with the incumbent
hybrid, mean synthetic gain is 0.55%, below the 1% materiality threshold.

| Biological matrix | Selected hybrid cost | Strongest method | Cost | Selected cost increase |
| --- | ---: | --- | ---: | ---: |
| GSE4987 cell cycle | 1.472207 | Original IBA | 1.031764 | 42.69% |
| GSE15147 heat shock | 2.351387 | Original IBA | 1.835098 | 28.13% |

The original IBA control was absent from the four standalone variants used
during development tuning. Its inclusion in the final comparison exposes a
substantially stronger biological baseline. Earlier pilot gains are relative
to that smaller control set.

The objective components explain the numerical gap. On GSE4987, original IBA
selects an average of 12 genes with mean correlation 0.5971 and correlation
SD 0.1003. The selected hybrid averages 70.75 genes, correlation 0.1752 and
SD 0.2333. Its smaller size penalties offset part of the coherence loss.
On GSE15147, original IBA averages 16.25 genes with correlation 0.9341,
versus 63 genes and correlation 0.6094 for the hybrid. All six conditions
are retained by both.

One declared parameter difference also scales with matrix dimensions.
Original IBA uses ordinary mutation probability 1/(genes + conditions), so
the expected mutation gates per proposal equal one. The selected hybrid's
fixed probability 0.03846153846 gives 10.81 expected gates on GSE4987 and
10.08 on GSE15147. Its best-guided rule can copy guide coordinates, so gate
counts and final Hamming edits differ. The configurations also differ in
initialization, inertia, acoustics and population size. These scale
differences motivate a separate development ablation before attributing the
performance loss to a single operator.

### Sensitivity at 20,000 evaluations

The larger-budget comparison also fails both promotion checks. Across six
synthetic matrices, selected-hybrid mean cost is 5.07% higher than the
strongest standalone benchmark; the bootstrap gain interval is
[−9.22%, −1.44%]. Recovery differs by −0.0234 cell-Jaccard, and mean gain
against the incumbent hybrid is −2.23%.

| Biological matrix | Selected hybrid cost | Strongest method | Selected cost increase |
| --- | ---: | --- | ---: |
| GSE4987 cell cycle | 1.412981 | Original IBA | 48.53% |
| GSE15147 heat shock | 2.223434 | Original IBA | 21.30% |

The hybrid improves over its independent matched-phase controls on both
biological matrices at both budgets. That coordination benefit does not
overcome the gap to original IBA at equal total work. On synthetic cases,
the matched-phase cost gain is positive on three matrices and negative on
three at 10,000 evaluations; at 20,000 it ties on four and loses on two.
The numerical evidence supports useful interactions on some cases and
fails to establish a general hybrid advantage.

The primary analysis uses four seeds per matrix; this sensitivity uses
two. Its inertia horizon also changes from 624 to 1,249. Differences
between the two tables therefore cannot isolate the effect of extra
evaluations alone. No parameters were retuned after opening the holdout.
The selected hybrid remains experimental, with no new recommended default.

The primary and sensitivity directories each contain the following outputs.

- A portable report.html embeds the shared convergence plots and the
  seed-7 heatmaps for the selected hybrid and strongest biological control.
- report.md records the per-matrix comparisons and uncertainty.
- comparison.csv contains mean, median, SD, paired wins/ties/losses,
  coherence, dimensions, coverage, stability and parallel search time.
- summary.csv retains run-level objective components, phase work and
  diagnostics. The original TOML, JSON, CSV and expression matrix artifacts
  accompany each method.
- selected_memberships.csv preserves selected gene and condition IDs.
  Background gene files give the eligible search universe for enrichment.
- analysis.json freezes aggregate effects and the promotion checks.

The root serial_timing.csv records three serial repeats at 1,000 evaluations,
seed 7 and a paper horizon of 62, with preprocessing, plotting and observers
excluded. It contains 54 samples: nine methods on a 40 × 12 synthetic matrix
and the 256 × 6 heat-shock matrix. All primary winning standalone methods,
including original IBA, are included. The initial 36 timing samples remain
separately preserved as serial_timing_initial.csv. Timing used an Intel
Core i7-8850H, Windows 10.0.26200, and one BLAS thread per process. Final
serial samples ran after the four-worker benchmark pool and tests finished.
It complements the full-run search times collected in that pool. The timing
sample supports claims at its stated dimensions and smaller budget.
[Timing environment](../../results/optimizer_study/final_holdout/timing_environment.json)

The primary comparison contains 448 trials, including 64 phase controls.
The sensitivity contains 176 trials, including 32 phase controls. Together
they provide 624 saved benchmark trials, separately from the timing samples.

All 624 saved trial configurations have individual runnable config.toml files
whose resolved settings match their result metadata. The final audit verified
eight dataset fingerprints, source and selected-config hashes, exact phase
pairing, objective components, selected IDs and backgrounds, 16 convergence
PNG/SVG pairs, and all 24 embedded report images. Both reports rebuilt with
all optimizer entry points blocked. The full suite passed 370 tests; the final
focused report checks passed 11 tests. Ruff, formatting, compilation and the
diff whitespace check passed.
[Artifact audit](../../results/optimizer_study/final_holdout/artifact_audit.json)

FMI, ARI, silhouette and DBI require a reference or a valid partition protocol
that a single bicluster does not supply. The synthetic recovery measure is
cell-Jaccard against the planted bicluster. Real-data stability is mean
cell-Jaccard between outputs from different seeds. The subsequent fresh
validation supplies the gene IDs and eligible backgrounds for the separate
KEGG analysis. [Chapter 4.5 results](../kegg_enrichment_results.md)

[Primary holdout report](../../results/optimizer_study/final_holdout/primary/report.html)
[Primary numerical evidence](../../results/optimizer_study/final_holdout/primary/analysis.json)
[Larger-budget sensitivity](../../results/optimizer_study/final_holdout/sensitivity/report.html)
[Serial timing sample](../../results/optimizer_study/final_holdout/serial_timing.csv)
