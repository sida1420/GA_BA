# Algorithm fidelity audit

This audit records the implementation before the optimizer improvement project.
The [final method summary](archive/optimizer_final_summary.md) records the subsequent
reference variants, declared deviations, and reserved-case comparison.

The repository implements five runnable optimizers. GA and binary BA are project
baselines. Standalone IGA and IBA are project variants inspired by Wu et al.
The hybrid is closest to Wu et al.’s Figure 8, with differences in acceptance,
update timing, bat-state handoff, and benchmarking. The other papers supply
related methods and context. This audit compares the five local PDFs with the
executed code and resolved configurations. Page numbers refer to the local PDFs.

## The five papers

| Paper and location | Method checked | Repository coverage |
| --- | --- | --- |
| R1, Shehab et al., pp. 3–5, §§2.2 and 4.1 | Review of continuous BA and binary BA variants. The continuous position update adds velocity, and local search perturbs a selected good solution. | Binary BA shares the frequency/velocity, pulse, and loudness framework. Boolean V-transfer, sparse bit flips around the best-known mask, and per-bat acceptance are project choices. The review covers multiple variants and does not prescribe a single algorithm to reproduce. [Publisher](https://link.springer.com/article/10.1007/s11831-022-09817-5) |
| R2, Al-Asadi and Al-Mamory, pp. 8–10, §§4.1–4.3, Algorithm 2 in Fig. 3 | Density-based clusters and boundary-based sampling, evaluation and selection from two initial pools, chaotic local search, and recovery from stagnation using temporary populations. | **Unimplemented.** The Logistic initializer in our hybrid operates on initial masks. It does not supply clustering, pool selection, chaotic local proposals, or restarts. [Publisher](https://journal.iberamia.org/index.php/intartif/article/view/1100) |
| R3, Wu et al., pp. 4–11, Eqs. (1)–(16), Figs. 7–8 | Improved binary BA and adaptive GA integrated for biclustering. | **Partially reproduced.** The hybrid follows key equations and Figure 8’s schedule. The details below separate matches, deviations, and unspecified choices. [Publisher](https://www.nature.com/articles/s41598-025-18326-x) |
| R4, Bi et al., pp. 3–5, §III, Eqs. (4)–(9), Algorithm 1 | SBAGO keeps a separate learned exemplar for each bat. Genetic operations update the exemplars from prior personal/global bests. Stalled exemplars can be replaced by tournament, and exemplar-directed velocities use linearly decreasing inertia. | **Unimplemented.** Our hybrid operates on one shared population of bicluster masks and guides bats from a common archive. The code has no personal-best or exemplar arrays and no stagnation-triggered exemplar tournament. [Publisher](https://www.ieee-jas.net/article/doi/10.1109/JAS.2022.105695) |
| R5, Galindo-Hernández et al., pp. 4–7, Algorithm 2 | OAEVOB uses integer gene/condition lists, MIXRNG initialization and filtering, integer SBX, VEt-guided add/replace/remove mutation, and online operator adjustment against prior population fitness every five generations. It evaluates ACV with different similarity measures and replaces overlapping candidates using two Jaccard thresholds. | **Unimplemented.** Our code searches binary masks and returns one best bicluster. Its fitness-dependent GA rates use the current population, and its cell-Jaccard measures recovery against a synthetic reference. The latter never changes the search population and is distinct from OAEVOB’s redundancy control. [Publisher](https://academic.oup.com/bib/article/26/1/bbae681/7941742) |

## Executed variants

| Optimizer | What runs | Fidelity judgment |
| --- | --- | --- |
| GA | Uniform masks, tournament selection, one-point crossover, fixed per-bit flips, one elite. [`ga.py`](../src/iga_iba/algorithms/ga.py), [`config.toml`](../config.toml). | A simple binary GA baseline for our assignment. Wu et al. links the pymoo GA example as background. That example uses a real-valued problem and duplicate elimination. Our baseline uses binary masks, a different operator bundle and survival rule, and counts repeated evaluations. [Linked pymoo example](https://pymoo.org/algorithms/soo/ga.html#example) |
| BA | Uniform masks, real velocity, fixed inertia 1, V-shaped binary transfer, sparse best-mask flips under a pulse gate, and strict per-bat improvement with a loudness draw. [`ba.py`](../src/iga_iba/algorithms/ba.py), [`ga_ba_baseline.toml`](../configs/ga_ba_baseline.toml). | A binary adaptation of the continuous BA framework. Frequency and the unweighted velocity recurrence agree with Yang (2010), Eqs. (2)–(3), and R2’s background equations. Binary position updates replace Yang’s additive update and continuous local walk. Clipping, zero velocities/pulses, identical starting loudness, per-bat acceptance and an independent archive affect trajectories. Shehab’s printed frequency expression reverses the range subtraction relative to Yang and R2. Our implementation uses a draw on the configured range, following the latter sources. [Yang](https://arxiv.org/abs/1004.4170) |
| IGA, comparison | Uniform masks, tournament, one-point crossover, per-bit mutation, one elite. Both adaptive rates use default positive floors, 0.5 of the crossover base and 0.25 of the mutation base. [`iga.py`](../src/iga_iba/algorithms/iga.py), [`ga_iga_comparison.toml`](../configs/ga_iga_comparison.toml). | Inspired by R3 Eqs. (10)–(11). The positive floors prevent the zero rate specified at maximum fitness when the paper equations have nonzero fitness spread. Selection, mutation and elitism also differ from Fig. 8. |
| IGA, tuned | Tournament size 7, two-point crossover always attempted, per-bit adaptive mutation, two elites. [`iga_tuned.toml`](../configs/iga_tuned.toml). | Tuned project variant. It disables adaptive crossover and retains a positive mutation floor. Its stronger synthetic result does not measure Wu’s standalone IGA. |
| IBA, comparison and tuned | BA’s V-shaped transfer and sparse local search, normalized `arctan_decay`, and extra independent flips of the proposal bits. [`iba.py`](../src/iga_iba/algorithms/iba.py), [`ba_iba_comparison.toml`](../configs/ba_iba_comparison.toml), [`iba_tuned.toml`](../configs/iba_tuned.toml). | Inspired by R3 Eqs. (1)–(4). Its inertia schedule reaches the configured minimum at the last reachable sweep when there is more than one sweep. Eq. (2) as printed has no normalization and can go below its named minimum. Ordinary bit flips also omit Eq. (4)’s global-best fallback. Neither config implements R2 or SBAGO. |
| Hybrid, paper-oriented and tuned | Logistic masks, shared population, IBA then IGA each cycle, `paper_arctan`, best-guided bat flips, inverse-cost roulette, two-point crossover, zero-floor adaptive rate formulas, swap/insertion. [`hybrid.py`](../src/iga_iba/algorithms/hybrid.py), [`hybrid_comparison.toml`](../configs/hybrid_comparison.toml), [`hybrid_tuned.toml`](../configs/hybrid_tuned.toml). | Closest to R3, with the specific gaps below. The tuned hybrid preserves this operator bundle and selects a population of 16. The standalone IBA and IGA entries in `hybrid_comparison.toml` still use their own Python paths. In particular, `paper_arctan` in that TOML affects the standalone IBA inertia but does not activate the hybrid’s best-guided mutation for IBA. |

## R3 hybrid audit by mechanism

| Source | Implemented behavior | Finding |
| --- | --- | --- |
| Eq. (12), Fig. 5 and Fig. 8 | One initial value per mask coordinate, recurrence `4x(1−x)`, threshold at `0.5` including equality, deterministic reseeding of degenerate/repeated coordinate values. | Recurrence, initial seed constraints, and threshold match. Reseeding finite-precision cycles is a project safeguard. |
| Figs. 6 and 8 | Boolean gene prefix and condition suffix, decoded as a Cartesian submatrix. The best evaluated mask is returned. | Representation and single best-mask output match the pseudocode. Feasibility repair and rejection of constant profiles are project rules. |
| Eqs. (1)–(3) | Hybrid uses the printed unnormalized arctangent with configured `max_generations`, multiplies prior velocity by the weight, and uses the V-shaped transfer to flip bits. | Equation structure matches. The project adds velocity clipping, a sparse binary local proposal, and a shared score cap. The clipped transfer input may differ from Eq. (3) evaluated on the raw update. |
| Eq. (4) | On a per-bit draw below `pm`, flip that bit of the chosen proposal. Otherwise copy the same coordinate of the archive mask. | The global-best branch matches the printed rule. The paper’s flipped-bit branch does not name the operand. We use the selected global or local proposal. Standalone IBA uses a different mutation operator. |
| Fig. 7, acceptance diamond | Compare a proposal with its own bat’s accepted cost and require the loudness draw. A lower-than-archive evaluated proposal updates the archive even when the bat rejects it. | **Material mismatch with the printed diamond.** The diagram compares with `f(x*)`, the global best. Current-bat improvement can accept a proposal that fails that test. |
| Fig. 8, IBA sweep and update | Current archive updates immediately after each evaluation, including inside the bat sweep. Subsequent bats already use it. | Fig. 8 explicitly places global-best identification after its bat loop. In-loop sharing is a project choice and differs from a literal interpretation that holds the guide fixed through the sweep. Fig. 8 also omits the local branch shown in Fig. 7. |
| Figs. 7–8, phase order and state handoff | One bat sweep feeds one IGA generation in each outer cycle. IGA replaces the population with its evaluated offspring at zero elites. The default keeps velocity, loudness, and pulse rate by array index. | Phase order follows Fig. 8. A prose sentence in the complexity discussion describes IGA output feeding IBA, which is also consistent with feeding the next cycle. Neither figure fully specifies cross-generation bat-state ownership. Slot retention is our policy. |
| Eqs. (6), (8), (10)–(11), Fig. 8 | Roulette uses `1/(1+cost)` up to an equivalent rescaling. Crossover uses the stronger parent, and mutation rate uses the saved fitness of the corresponding parent. Flat or invalid fitness falls back to configured rates. | Eq. (6) gives a basis for inverse-cost fitness and the nondegenerate zero-floor formulas agree with Eqs. (10)–(11). The adaptive fitness expression in Eq. (8) is not implemented. Fig. 8 instead directs evaluation to Eq. (16). The numerical `k1`–`k4` settings, mutation fitness timing, and tie handling are project choices. |
| Figs. 2–3 and 8 | Two distinct internal cuts exchange a slice. A per-child gate selects swap or insertion with equal probability after firing. | Two-point crossover is a concrete multipoint choice shown in Fig. 2. Swap and insertion match Fig. 8’s named operators. Their mix, scope across the full mask, and gate details are project choices. Fig. 3 also illustrates inversion, which Fig. 8 does not select and our code does not implement. |
| Eqs. (14)–(16) | Mean signed Pearson across distinct selected gene pairs and `1 − mean + SD + 1/g + 10/c`. The SD is computed on the same pairwise correlations with `ddof=0`. | The mean and scalar formula structure match. The convention for `σρ` is an interpretation. The weights `1,10` match the paper’s subsequent experiments, while our configurations use them as fixed inputs. There is no explicit inter-bicluster distance term in Eq. (16). |

Relevant execution paths include [the local and acceptance gates](../src/iga_iba/algorithms/ba.py#L191), [the immediate archive update](../src/iga_iba/algorithms/base.py#L55), [bat mutation](../src/iga_iba/algorithms/hybrid.py#L70), and [the population handoff](../src/iga_iba/algorithms/hybrid.py#L157).

## Acceptance and update timing in saved runs

The audit replayed both saved hybrid runs below with seed 11 and the saved
10,000-evaluation settings. An observer captured the global archive before each
bat score and applied the Fig. 7 global comparison to the same proposals and
loudness draws without changing any decisions. Both selected biclusters and all
numerical history points matched the saved runs exactly.

| Replay | Bat evaluations | Accepted by code | Pass the Fig. 7 gate on those same proposals | Accepted by code only | Evaluations after a guide change inside the sweep |
| --- | ---: | ---: | ---: | ---: | ---: |
| Synthetic matrix 607 | 4,992 | 170 | 16 | 154 | 238 |
| Spellman CDC15 subset | 4,992 | 247 | 22 | 225 | 484 |

The archive also improved despite a rejected bat proposal 31 times on synthetic
607 and 68 times on yeast. These counts show differences on the actual execution
path. Running a different gate would produce different future candidates, so the
counts do not estimate the final score of that alternate implementation or explain
the entire hybrid performance gap.

For a concrete example, let the incumbent cost be `1.0`, the bat's current cost
be `2.0`, and the proposal cost be `1.5`. If the loudness draw passes, the code
accepts the proposal because `1.5 < 2.0`. The printed Fig. 7 comparison rejects
it because `1.5 < 1.0` is false.

## Experimental reproduction

The project experiments do not repeat R3’s published benchmark. R3 reports
quantile normalization, KNN imputation with `k=15`, and wavelet denoising. Our
loader rejects missing values and uses the supplied values directly. The yeast
pilot uses 256 sampled ORFs from a curated Spellman release, compared with R3’s
reported 1,154-gene CDC15 matrix. R3’s data statement makes its datasets available
on request. The reference labels and multi-cluster output protocol needed for its
FMI, ARI, silhouette, and Davies–Bouldin comparisons have not been reproduced. Our
results store those metrics as unavailable and compute cell-Jaccard when planted
memberships are available. KEGG enrichment is still a scaffold. [R3 experiments and data availability](https://www.nature.com/articles/s41598-025-18326-x)

The appropriate description is **paper-guided Wu et al. hybrid with documented
implementation choices**, evaluated against project baselines. Exact reproduction
would require clarifying the bat gate and guide-update timing, determining the
authors’ operator and state settings, and matching their inputs and evaluation
protocol. These are separate questions from whether changing the disputed choices
would improve our current fixed-budget benchmark.

Verification included 178 passing focused tests for the implemented optimizers,
encoding, objective, metrics, and ablation replay. Those tests establish the
behavior of this project. The source audit and instrumented replays establish
where the project differs from the papers.
