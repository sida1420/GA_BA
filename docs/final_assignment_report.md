# Hybrid IGA–IBA for gene expression biclustering

Course project report · 16 November 2026

## Abstract

A gene expression pattern may be coherent across a subset of experimental conditions. This project studies whether combining an improved genetic algorithm (IGA) with an improved bat algorithm (IBA) helps find one such subset under a fixed evaluation budget. We implement binary GA, BA, IGA, IBA, and hybrid variants with a common Pearson and size objective. We compare source-oriented variants and project adaptations on development data, then freeze their settings before evaluation. At 10,000 evaluations, the selected hybrid costs 3.67% more on average than the strongest standalone comparator across six reserved synthetic matrices. Original IBA also achieves lower cost on both reserved yeast matrices. Scaling the hybrid's bat mutation probability to the mask length improves its CDC15 development result, but the genetic phase fails to produce a consistent benefit. A second study finds that the scaled bat-only candidate misses its frozen recommendation criteria on fresh cases. KEGG analysis across 16 biological outputs finds no significant pathway enrichment after adjustment. Original IBA remains the recommended reference for this protocol.

**Keywords:** gene expression, biclustering, genetic algorithm, bat algorithm, evaluation budget, pathway enrichment.

## Contents

- [Introduction](#introduction)
- [Chapter 1 Background and related work](#chapter-1-background-and-related-work)
- [Chapter 2 Theoretical foundations](#chapter-2-theoretical-foundations)
- [Chapter 3 Hybrid architecture](#chapter-3-hybrid-architecture)
- [Chapter 4 Experiments and evaluation](#chapter-4-experiments-and-evaluation)
- [Chapter 5 Conclusions and future work](#chapter-5-conclusions-and-future-work)
- [References](#references)
- [Appendices](#appendices)

## Introduction

**Motivation.** Gene expression assays measure many genes across treatments, time points, or biological samples. A process may induce similar profiles in a few genes only during part of an experiment. Clustering complete expression profiles can miss that localized pattern. Biclustering searches for a subset of rows and a subset of columns together. As the matrix grows, enumerating all such subsets becomes impractical [1, 2].

**Objectives and scope.** The project builds a reproducible search for one bicluster per run and evaluates whether hybrid search improves the achievable objective at equal work. It tests genetic refinement, state handoff, and dimension-scaled mutation. Biological evaluation uses public yeast subsets and exploratory pathway over-representation. The study measures optimization and synthetic recovery separately.

**Research design.** The implementation maps the relevant equations and figures to explicit operators and tests their boundary behavior. Development experiments choose candidate settings. Reserved and fresh validation experiments keep their own matrix seeds and optimizer seeds. The evaluation counts every attempted mask after repair, even if it duplicates a prior mask or receives an invalid score. All comparisons use the same objective. Chapters 1 and 2 establish the context, Chapter 3 explains the solver, Chapter 4 presents the measurements, and Chapter 5 draws conclusions from those measurements.

## Chapter 1 Background and related work

### 1.1 Gene expression data

Write the expression matrix as X with G genes in rows and C samples or conditions in columns. A gene identifier gives each row a biological meaning independent of its numerical index. In the yeast studies, rows are mapped to unique systematic open reading frame (ORF) identifiers. The experiment keeps the submitted expression scale, selects a declared set of samples and removes rows with missing values or constant profiles before choosing the real-data subsets. Correlation then measures similarity between gene profiles within the selected conditions. It is positive when two profiles rise and fall together. It does not quantify an absolute expression change or establish regulation.

### 1.2 From clustering to biclustering

With whole-profile clustering, a gene's distances use all recorded conditions. With biclustering, the subset R of genes and subset S of conditions define cells R × S. Two genes may share a trend early in a time course and diverge later. A bicluster can retain the early conditions and capture that trend. General biclustering may find multiple overlapping submatrices. The present solver returns a single best submatrix from each stochastic run, with at least two rows and two columns. Its search space grows on the order of 2^(G+C) before accounting for minimum dimensions.

### 1.3 Representative biclustering methods

| Method | Search criterion or structure | Relation to this project |
| --- | --- | --- |
| Cheng–Church [1] | Extracts submatrices with low mean squared residue to capture additive coherence. | Establishes a classical local-submatrix formulation. Its residue is different from signed Pearson correlation. |
| Spectral biclustering [3] | Uses singular vectors after normalization to recover a checkerboard of gene and condition groups. | Useful when the matrix has a global block structure. It targets a different output from one locally selected bicluster. |
| OAEVOB [8] | Uses evolutionary search over integer gene and condition lists, adjusts operators online, and controls overlap across multiple outputs. | Informs a limited add/remove mutation probe in the binary representation. A direct comparison would require matching representation, score, and multiple-output protocol. |
| IGA–IBA of Wu et al. [4] | Uses paired gene and condition masks, a correlation and size score, and improved genetic and bat operators. | Supplies the main reference mechanism and source equations for the implementations. |

### 1.4 Genetic and bat search

GA generates new masks through selection, crossover, and mutation. Binary BA changes masks using velocities relative to a known guide and can make local edits near that guide. The two mechanisms create a plausible division of work. Genetic recombination can combine useful coordinates from different masks, and bat search can refine existing solutions. At a fixed cap, a genetic proposal uses an evaluation that could have gone to a bat proposal. This budget tradeoff explains why effective operators in isolation can still produce a weaker hybrid.

### 1.5 Related studies and research gap

Shehab et al. survey continuous, binary, and hybrid BA variants [5]. Al-Asadi and Al-Mamory improve initialization and restart using density information and chaotic search [6]. Bi et al. apply genetic operations to learned exemplars for individual bats [7]. The present project uses one shared guide rather than per-bat learned exemplars. OAEVOB provides a separate model for evolving several partially overlapping biclusters [8]. These studies motivate operator comparisons. Their full algorithms are outside the common binary, single-bicluster comparison here.

Wu et al. report favorable IGA–IBA results in their experimental protocol [4]. The question here is whether their transferable mechanisms, together with explicit interpretations for unresolved details, improve the common objective under matched evaluation work on independent matrices. The study distinguishes three effects: changing the bat search, improving a candidate directly in the genetic phase, and changing what bats subsequently propose through genetic state handoff and random draws.

## Chapter 2 Theoretical foundations

### 2.1 Evaluation metrics

| Metric | Definition | Requirements and direction |
| --- | --- | --- |
| Fowlkes–Mallows index (FMI) [9] | TP / √[(TP + FP)(TP + FN)] for pairs assigned together by the predicted and reference partitions. | Requires comparable partitions on the same items. Larger is better. |
| Adjusted Rand index (ARI) [10] | (RI − expected RI) / (maximum RI − expected RI), where RI counts pairwise assignment agreement. | Requires comparable assignments and a chance correction. One indicates agreement. |
| Silhouette coefficient (SC) [11] | Mean of (bᵢ − aᵢ) / max(aᵢ, bᵢ). Here aᵢ is the within-cluster distance and bᵢ is the mean distance to the closest other cluster. | Requires a distance and at least two assigned clusters. Larger indicates better separation. |
| Davies–Bouldin index (DBI) [12] | Mean over clusters i of max over j ≠ i of (sᵢ + sⱼ) / d(cᵢ,cⱼ), with within-cluster scatter s and centroid distance d. | Requires an assigned cluster structure and a distance. Smaller is better. |

The implementation marks these four partition metrics unavailable. Assigning every cell outside the selected bicluster to one artificial cluster would change the question. The project instead measures planted-block recovery with **cell-Jaccard**. For predicted cells A and planted cells T, J = |A ∩ T| / |A ∪ T|. This score lies in [0, 1] and penalizes extra selected rows or conditions through the cell union. It is distinct from the objective and is unavailable on real matrices without known memberships. On real data, dimensions, coverage, correlation, dispersion, and pairwise cell-Jaccard across optimizer seeds describe the selected results and their stability.

### 2.2 Genetic algorithm

Each individual is a Boolean mask. The GA baseline uses tournament selection, one-point crossover and ordinary bit-flip mutation. For a tournament, lower valid cost wins. One-point crossover exchanges the suffix after a cut. Each position has an independent chance of flipping, so the expected gate count is the mask length times the probability. A retained elite can enter the next population without rescoring. The budget counts the initialization and all evaluated offspring.

### 2.3 Bat algorithm

Yang's BA uses frequency, velocity, pulse rate, and loudness to define movement, local search, and acceptance [13]. In the project adaptation, the position is a bit mask and velocity is real-valued. A frequency is drawn uniformly within configured bounds. At sweep t, for bat i, the implementation computes vᵢ ← clip(wₜvᵢ + fᵢ(xᵢ − b)), where b is the current guide and the mask difference is evaluated numerically. BA uses wₜ = 1. Each coordinate of the mask flips with probability (2/π)|arctan(πvᵢⱼ/2)|. A pulse gate can replace this global proposal with sparse flips around the guide. Under the default gate, a valid proposal replaces its bat only if it strictly improves the current cost and a uniform draw is below the bat's loudness. On acceptance, loudness becomes αA and the pulse rate is rₘₐₓ(1 − exp(−γt)). The best evaluated candidate is tracked independently of acceptance.

### 2.4 Improved variants

The IGA reference uses roulette selection with inverse-cost fitness, two-point crossover, and per-offspring gated swap or insertion mutation. For valid cost Jᵢ, utility is (1 + J_best)/(1 + Jᵢ). Invalid scores carry no roulette weight. For each adaptive rate, a candidate at or above mean utility interpolates from the rate at the mean to the floor at maximum utility. Below-mean and flat-fitness cases use the base rate. The zero floor and two cuts are declared reference choices. A positive mutation floor and alternative genetic operators were explored as development controls.

Original IBA applies a bounded arctangent schedule and ordinary mask flips with probability 1/(G + C). For t = 1,…,T and T > 1, its inertia is wₘₐₓ − (wₘₐₓ − wₘᵢₙ) atan(4(t−1)/(T−1))/atan(4). The first sweep uses wₘₐₓ, including a one-sweep run. The Wu-oriented schedule uses wₘₐₓ − (wₘₐₓ − wₘᵢₙ) atan(4t/T) as printed [4, Eq. 2]. That formula is unnormalized and its named lower parameter need not be the attained value. The best-guided mutation interpretation flips the incoming proposal bit when its gate opens and otherwise copies the guide [4, Eq. 4]. An opened gate can yield the guide bit if the proposal and guide previously differed.

### 2.5 Rationale for hybridization

Both phases can score the same encoding and update one best-evaluated archive. That makes it possible to compare them under one budget without converting between representations. It also makes state transfer an explicit design choice. Bat velocity and acoustic values belong to individuals. New genetic children can either inherit slot state, start with fresh state, or update the archive without replacing bats. The comparison in Chapter 4 measures the combined effect of allocating calls to IGA and changing subsequent bat trajectories.

## Chapter 3 Hybrid architecture

### 3.1 Encoding and repair

Use a length G + C mask `[gene bits | condition bits]`. A one in the first segment includes its gene. A one in the second includes its condition. For four genes and three conditions, `[1,0,1,0 | 0,1,1]` selects genes 1 and 3 and conditions 2 and 3 using one-based labels. Decoding takes the Cartesian product of those selections. Repair samples missing positions without replacement within each segment until both minimum sizes are met. It uses the run RNG and evaluates only the repaired mask. A mask can still be invalid after repair if a selected gene has an effectively constant profile over the chosen columns.

### 3.2 Objective and weights

For g selected genes and c selected conditions, compute the signed Pearson correlation for each unordered pair of selected gene profiles on the selected columns. Let ρ̄ be their mean and σρ their population standard deviation, with denominator g(g−1)/2. The score to minimize is

**J(R,S) = 1 − ρ̄ + σρ + M₁/g + M₂/c**, with **M₁ = 1** and **M₂ = 10**.

The coherence term prefers positive correlations and the dispersion term penalizes inconsistency across pairs. The reciprocal penalties decrease as more genes or conditions enter the bicluster. For example, a 4 × 10 block with ρ̄ = 0.8 and σρ = 0.1 costs 1.55. At c = 5 with the other values held constant it costs 2.55. The weights therefore affect which dimensions are favored. The study uses M₁/M₂ = 0.1 as a fixed engineering ratio. It makes no golden-ratio or universal-optimality claim [4, Eqs. 14–16]. A row variance at or below 10⁻¹² makes the score invalid. The variance rule, signed Pearson interpretation, and population standard deviation are specified in `pearson_size_v1`.

### 3.3 Data flow and source fidelity

The source-oriented hybrid alternates one IBA sweep and one IGA generation. The development-selected hybrid instead checks for eight consecutive bat sweeps without an archive improvement, with at least four bat sweeps between eligible genetic bursts. It reserves at least ceil(0.05 × post-initialization budget) evaluations for IGA and caps IGA at floor(0.30 × that budget). Reserved calls may execute at the end, and a final phase may be partial. The selected variant starts with 32 Logistic-initialized masks, uses the printed inertia formula and best-guided mutation, and initially uses the fixed mutation probability 2/52.

At a genetic burst, one parent comes from the best evaluated archive and the other is a distinct roulette donor when one is available. Crossover is forced for a usable donor, with a differing-coordinate fallback if the sampled cuts exchange no difference. When no donor qualifies, mutation acts on copies of the archive mask. Scored children that enter the bat population receive fresh velocity and acoustic state. Proven survivors retain their own state. Every evaluated valid improvement updates the archive immediately, even if the bat acceptance gate rejects it.

| Mechanism | Reference or interpretation | Selected project choice |
| --- | --- | --- |
| Initialization and encoding | Binary mask in Fig. 8 and Logistic sequence in Eq. 12 [4]. | Threshold Logistic coordinates at 0.5 and reseed degenerate or repeated sequences. |
| Bat update | V-shaped transfer and printed arctangent inertia [4, Eqs. 1–3]. | Keep real velocity with clipping and an explicit bat-sweep horizon. |
| Acceptance and guide | Fig. 7 guide-comparison policy and Fig. 8 sweep-level guide are available as declared variants [4]. | Compare against the current bat, apply loudness, and use the immediate best evaluated guide. |
| Mutation | Eq. 4 interpreted as flip proposal on gate and copy guide otherwise [4]. | Keep this rule for the hybrid. Evaluate probability scaling separately. Original IBA uses ordinary flips. |
| Genetic schedule | One bat sweep then one genetic generation in Fig. 8 [4]. | Stagnation trigger, cooldown, bounded share, archive mating and survivor-aware state transfer are project extensions. |

### 3.4 Block diagram and pseudocode

![Figure 1. Evaluated masks flow through a shared scorer and best archive. IGA is scheduled from the remaining budget and the history of bat sweeps.](assignment_report_assets/hybrid_flow.png)

```text
Input: expression matrix X, population P, cap E, seed
Use the seeded RNG to create P masks. Repair and score each mask.
Initialize bat velocities and acoustics. Store the best valid evaluated mask.
while objective calls remain:
    choose the next phase from the schedule and its work allowance
    if IBA:
        update frequency and velocity, propose a binary mask, then mutate
        repair and score each proposal within the sweep allowance
        update the best evaluated archive and apply the bat acceptance gate
    else:
        mate the archive with a qualifying donor when available
        generate, repair and score offspring within the burst allowance
        update the archive and transfer the population and bat state
    record total calls, phase work, and best cost
return the best evaluated mask and its decoded gene and condition IDs
```

This pseudocode describes the selected experimental hybrid. The ablation changes the bat mutation probability to 1/(G + C) in both arms. Setting `iga_enabled = false` then spends the remaining evaluations on bat sweeps while keeping the same inertia horizon. The original IBA reference uses its own population, initialization, acoustics and ordinary mutation.

## Chapter 4 Experiments and evaluation

### 4.1 Environment, data and controls

The implementation runs on Python with NumPy for the expression calculations and Matplotlib for the saved figures. The fresh validation run metadata records Python 3.12.14, NumPy 2.5.4, pandas 3.1.1 and Matplotlib 3.11.2 on Windows 11 build 26200. The serial timing environment used an Intel Core i7-8850H at 2.60 GHz and one BLAS thread. Paired optimizer runs use the same matrix and seed. Population sizes and initializers remain part of each method specification. In the isolated-phase comparisons, initial masks and scores also match by hash.

Synthetic matrices are 40 × 12. The generator draws independent standard normal background values. It replaces the first 8 × 6 block with a linear trend over six conditions. Each planted gene has an independent positive scale drawn uniformly between 0.5 and 2, a standard normal offset and Gaussian noise with standard deviation 0.05. The optimizer receives the expression matrix. The planted cell set is used when measuring recovery. Matrix seeds determine expression values and optimizer seeds determine search draws.

| Role | Matrices or source | Optimizer seeds and cap |
| --- | --- | --- |
| Development | Seven synthetic matrices and CDC15, a 256 × 23 subset of the Spellman time course [14]. | Stage-specific paired seeds, typically 0, 11 and 29. Staged caps of 2,000, 5,000 and 10,000. |
| Reserved comparison | Six synthetic seeds 2347, 3011, 4513, 5801, 6619 and 7919, plus GSE4987 cell cycle and GSE15147 heat shock [15, 16]. Sizes 256 × 25 and 256 × 6. | Seeds 7, 17, 37 and 47 at 10,000 evaluations. A separate sensitivity uses seeds 7 and 17 at 20,000. |
| Fresh validation | Eight new synthetic seeds, plus GSE28 diauxic shift and GSE13097 osmotic stress [17, 18]. Each real subset is 256 × 7. | Seeds 101, 131, 173 and 211 at 10,000 evaluations. |

Real subsets use declared source samples, a deterministic hash rank for gene selection and the original systematic IDs. GEO platforms for the fresh cases use probe IDs. Preparation joins the probes to the platform ORF field and filters ambiguous and incomplete rows before selecting 256. Input fingerprints, file hashes and effective configuration values are saved with the studies. There is no imputation or new normalization for the reported real subsets. [Data preparation and provenance](../data/README.md)

The main study compares 12 methods over eight matrices and four seeds. It contains 384 full runs plus 64 isolated controls. The 20,000-evaluation sensitivity has 144 full runs and 32 controls. Fresh validation adds 80 full runs across two methods, ten matrices and four seeds. The reserved comparison chooses the strongest standalone by mean cost within each matrix across paired seeds. Positive gain means `(reference cost − candidate cost) / reference cost`. The aggregate gives each matrix equal weight. The 95% synthetic interval resamples whole matrices using 10,000 draws. Real effects are reported individually because the number of independent studies is small.

### 4.2 Convergence and the reserved comparison

The convergence plots use counted calls on the horizontal axis and lowest valid cost seen so far on the vertical axis. The plotted mean carries each seed's previous checkpoint forward on the common grid. A curve can improve even when the active population does not accept that proposal. In Figure 2 the selected hybrid improves on GSE4987, while original IBA continues downward to a lower final mean. The marker `x` denotes an IGA archive improvement on at least one seed at that checkpoint.

![Figure 2. Shared convergence on GSE4987 for the 12 full-budget methods at 10,000 evaluations.](../results/optimizer_study/final_holdout/primary/gse4987_orf256_convergence.png)

| Reserved comparison | Candidate cost or effect | Reference cost or uncertainty |
| --- | ---: | ---: |
| Synthetic mean gain, 10,000 | −3.67% | 95% interval [−6.19%, −1.25%] |
| GSE4987, 10,000 | 1.472207 | Original IBA 1.031764 |
| GSE15147, 10,000 | 2.351387 | Original IBA 1.835098 |
| Synthetic mean gain, 20,000 | −5.07% | 95% interval [−9.22%, −1.44%] |
| GSE4987, 20,000 | 1.412981 | Original IBA 0.951308 |
| GSE15147, 20,000 | 2.223434 | Original IBA 1.832973 |

At 10,000 evaluations, the hybrid's cost is 42.69% higher on GSE4987 and 28.13% higher on GSE15147. On GSE4987 the original IBA biclusters average 12 genes and mean correlation 0.5971. The hybrid averages 70.75 genes and mean correlation 0.1752. Its higher correlation dispersion adds to the loss. Its larger biclusters lower the size penalties, which partly offsets that loss. On GSE15147, both methods retain all six conditions, and original IBA averages mean correlation 0.9341 versus 0.6094 for the hybrid. Original IBA was missing from the earlier development shortlist. The development comparison therefore overstated the practical strength of the candidate relative to the later benchmark. The 20,000-evaluation sensitivity still shows a disadvantage, and changes both seed coverage and the explicit inertia horizon from 624 to 1,249.

### 4.3 Recovery, operator controls and fresh validation

The selected hybrid loses 0.0214 cell-Jaccard relative to the strongest standalone reference on the reserved synthetic matrices at 10,000 calls. Its mean cost advantage over the incumbent hybrid is 0.55%, below the predeclared 1% improvement threshold. FMI, SC, DBI and ARI are unavailable for the reported single-bicluster outputs for the reasons in Section 2.1. The raw reports retain per-seed cost, dimensions, recovery values and, on real matrices, seed stability.

Three controlled follow-ups explain the numerical pattern. First, adding IGA to the original-IBA foundation at a common inertia horizon increases synthetic mean cost by 0.12% and CDC15 cost by 0.69%. IGA repeats roughly 90–98% of proposed masks. A 25% per-child add/remove branch produces roughly three to four times as many novel valid genetic masks. It still increases cost slightly relative to permutation mutation. The tested change improves novelty while leaving the final search outcome unimproved.

Second, changing only the hybrid's bat mutation probability from 2/52 to 1/(G + C) lowers its CDC15 cost from 1.333 to 0.823, a 38.25% gain relative to the fixed-rate hybrid. Observed gates fall from 10.74 to 1.00 per bat proposal. Average distance from the guide falls from 10.54 to 0.99 bits. Mean gene correlation increases from 0.373 to 0.816. The scaled hybrid still averages a higher CDC15 cost than original IBA at 0.795. Synthetic effects are mixed, with a 6.00% cost regression on seed 607 and a 2.45% aggregate cost gain across the three development matrices.

Third, the scaled hybrid is compared with bat-only using the same start, auto mutation and inertia horizon. The full-budget comparison yields one hybrid win, nine ties and two losses in 12 pairs. Across 16,998 IGA evaluations, two direct archive improvements occur and both runs ultimately tie bat-only. Every shorter bat-only run stops at the matching bat-work cutoff and has already reached the full bat-only endpoint cost. On CDC15 optimizer seed 29 the hybrid ends at 0.945944, both bat-only controls at 0.888371, and original IBA at 0.796048. The first best-cost divergence at equal bat work occurs after the first genetic burst. The gap concerns subsequent search trajectories as well as budget. The comparison does not separate random-number consumption from the handoff policy.

| Fresh validation set | Scaled bat-only cost gain vs original IBA | Paired wins / ties / losses |
| --- | ---: | ---: |
| Eight synthetic matrices | −0.46% | 12 / 10 / 10 |
| GSE28 diauxic shift | +0.01% | 1 / 3 / 0 |
| GSE13097 osmotic stress | +0.31% | 4 / 0 / 0 |

The scaled bat-only candidate therefore proceeds to the fresh evaluation with IGA disabled. There, the synthetic cost-gain interval is [−1.67%, +0.50%] and mean cell-Jaccard changes by −0.0066. Recovery and both biological regression margins pass. The candidate falls short of the ≥1% mean synthetic gain and positive lower-interval requirements. The biological effects are small on two seven-condition subsets. These results retain original IBA as the recommended reference rather than extending the earlier development gain to new matrices.

![Figure 3. Shared convergence of scaled bat-only and original IBA on the fresh GSE13097 subset. The near-overlapping endpoints correspond to a 0.31% mean cost difference.](../results/optimizer_study/scaled_iba_validation/gse13097_orf256_convergence.png)

### 4.4 Work and scalability

The main fairness measure is the number of objective calls. A single evaluation of g selected genes across c conditions computes a g × g correlation matrix. Its leading arithmetic scales as O(g²c) and the correlation storage is O(g²), in addition to the selected expression block. A 256-gene input can still produce a small chosen block. Time per evaluation can consequently differ between methods at the same cap, depending on their proposed block dimensions.

The separate serial check uses 1,000 evaluations, seed 7, three repeats per method and matrix, one BLAS thread, and rotated method order. It excludes preprocessing, plotting and the diagnostic observer. The complete timing table contains nine methods on each matrix. It supports a timing comparison at the two recorded shapes and budget. Peak memory and scaling curves across a larger range of gene counts were not measured.

| Method | Median seconds, synthetic 40 × 12 | Median seconds, GSE15147 256 × 6 |
| --- | ---: | ---: |
| GA | 0.573 | 1.108 |
| BA | 0.598 | 1.136 |
| Original IBA | 0.712 | 1.206 |
| Selected hybrid | 0.587 | 1.516 |

[Complete serial timing sample](../results/optimizer_study/final_holdout/serial_timing.csv)

### 4.5 KEGG pathway enrichment

The KEGG analysis uses the 16 biclusters from both full-budget methods and all four seeds on each fresh yeast matrix. The background is each matrix's 256 eligible ORFs. The 16 lists are mapped by exact ID to KEGG's `sce` reference. The local snapshot was downloaded on 16 November 2026. Of the 256 background IDs, 236 on GSE28 and 243 on GSE13097 match the reference catalog. Respectively 108 and 100 have at least one pathway link. The original eligible denominators are retained.

Each pathway with at least three eligible background members is tested using the right-tail hypergeometric overlap probability. For N background genes, K pathway members in that background, n selected genes and overlap k, the p-value is P(X ≥ k) and the expected overlap is nK/N. Benjamini–Yekutieli adjustment is applied once across all 416 tests, including 285 zero overlaps [19, 20]. All adjusted probabilities are 1.00. No pathway meets the 0.05 criterion.

For GSE28, the strongest raw signal is the KEGG metabolic pathways map, with eight overlapping genes versus 3.27 expected and raw p = 0.00760. Seven runs tie on this result. For GSE13097, the strongest raw signal is yeast autophagy for scaled bat-only seed 211, with two genes versus 0.246 expected and raw p = 0.01834. Both adjusted probabilities equal 1.00. The overlaps describe annotation membership. Optimizer seeds supply repeat searches on the same measurements and do not supply independent biological samples or evidence of pathway activation. [Metabolic pathways map](https://www.kegg.jp/pathway/sce01100) · [Yeast autophagy map](https://www.kegg.jp/pathway/sce04138)

![Figure 4. GSE13097 pathway overlap ratios for the strongest nominal pathways. Point sizes scale with the number of overlapping genes. No point passes adjustment.](../results/optimizer_study/kegg_validation/gse13097_orf256_pathways.png)

## Chapter 5 Conclusions and future work

### 5.1 Conclusions

The project establishes a common binary encoder, objective, budget and artifact format for GA, BA, IGA, IBA and hybrid variants. Source-oriented configurations and declared deviations allow mechanisms from Wu et al. to be tested directly. Numerical parity between standalone and isolated hybrid phases verifies shared operators under matching settings, including partial final phases.

The selected hybrid fails the reserved comparison. Fixed-rate best-guided mutation explains much of the CDC15 development gap when tested in isolation. Scaling the probability permits the hybrid to approach original IBA there. With the scaled rule, IGA supplies few direct improvements and loses on some cases even at matched bat work. Removing it yields a bat-only candidate that fails to improve consistently in fresh validation. For this objective and budget, **original IBA remains the recommended baseline**, while the hybrid remains a documented experimental method. The KEGG analysis finds no adjusted enrichment signal across the fresh biological runs.

For the evaluated biclustering problem, we assess the paper's choice to run a full IGA generation after every IBA sweep as a poor allocation of the evaluation budget and unlikely to outperform pure IBA consistently. In the GSE4987 reconstruction with dimension-scaled mutation, its mean cost is 1.233 versus 0.936 for its bat-only counterpart at 10,000 evaluations across four paired seeds. This assessment concerns the reconstructed schedule and tested protocol. The authors' exact implementation remains unverified. [Schedule ablation results](../results/optimizer_study/gse4987_cause/wu_iga_pairs.csv)

### 5.2 Limitations

The method returns one bicluster and optimizes correlations and size penalties with fixed weights. Multiple overlapping biclusters and conventional partition metrics would require a separate protocol. The synthetic cases share a generator, dimensions and planted pattern type, and the real data use small yeast subsets. Results therefore describe these cases and do not establish performance across species or data modalities. The source authors' full data and executable MATLAB settings were unavailable. The Wu configurations reconstruct declared operators and use the common project objective, so the experiments are a mechanism comparison rather than an exact replication of the published empirical results.

The serial measurements cover two matrix shapes and a smaller cap. The KEGG tests use restricted eligible backgrounds with incomplete pathway annotation. Repeated optimal masks can give repeated nominal signals on one matrix. No biological replication follows from repeated optimizer seeds.

### 5.3 Future work

Further algorithm work can isolate changes to bat state from changes to RNG consumption by separating random streams and comparing matched bat proposals. A larger benchmark can vary the number of genes, the number of conditions, planted pattern types, and score weights under a predeclared grid. A multi-output extension should define redundancy, overlap and partition decisions before applying FMI, ARI, SC or DBI. Biological follow-up can use independent expression studies and a larger eligible gene set to test recurrent pathways.

## References

1. Cheng, Y., and Church, G. M. (2000). Biclustering of expression data. *Proceedings of the Eighth International Conference on Intelligent Systems for Molecular Biology*, 93–103. [Proceedings paper](https://cdn.aaai.org/ISMB/2000/ISMB00-010.pdf)
2. Madeira, S. C., and Oliveira, A. L. (2004). Biclustering algorithms for biological data analysis: a survey. *IEEE/ACM Transactions on Computational Biology and Bioinformatics*, 1(1), 24–45. [DOI](https://doi.org/10.1109/TCBB.2004.2)
3. Kluger, Y., Basri, R., Chang, J. T., and Gerstein, M. (2003). Spectral biclustering of microarray data: coclustering genes and conditions. *Genome Research*, 13, 703–716. [Paper](https://genome.cshlp.org/content/13/4/703)
4. Wu, Z., Wang, J., and Wang, X. (2025). Gene expression data mining by hybrid biclustering with improved GA and BA. *Scientific Reports*, 15, 33208. [Paper](https://www.nature.com/articles/s41598-025-18326-x)
5. Shehab, M., et al. (2023). A comprehensive review of bat inspired algorithm: variants, applications, and hybridization. *Archives of Computational Methods in Engineering*, 30, 765–797. [Paper](https://link.springer.com/article/10.1007/s11831-022-09817-5)
6. Al-Asadi, S. A., and Al-Mamory, S. O. (2023). An improved BAT algorithm using density-based clustering. *Inteligencia Artificial*, 26(72), 102–123. [Paper](https://journal.iberamia.org/index.php/intartif/article/view/1100)
7. Bi, J., Yuan, H. T., Zhai, J. H., Zhou, M. C., and Poor, H. V. (2022). Self-adaptive bat algorithm with genetic operations. *IEEE/CAA Journal of Automatica Sinica*, 9(7), 1284–1294. [Paper](https://www.ieee-jas.net/article/doi/10.1109/JAS.2022.105695)
8. Galindo-Hernández, R., et al. (2025). Online-adjusted evolutionary biclustering algorithm to identify significant modules in gene expression data. *Briefings in Bioinformatics*, 26(1), bbae681. [DOI](https://doi.org/10.1093/bib/bbae681)
9. scikit-learn. Fowlkes–Mallows score definition. [Documentation](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.fowlkes_mallows_score.html)
10. scikit-learn. Adjusted Rand score definition. [Documentation](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.adjusted_rand_score.html)
11. Rousseeuw, P. J. (1987). Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. *Journal of Computational and Applied Mathematics*, 20, 53–65. [Paper](https://doi.org/10.1016/0377-0427%2887%2990125-7)
12. scikit-learn. Davies–Bouldin score definition. [Documentation](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.davies_bouldin_score.html)
13. Yang, X.-S. (2010). A new metaheuristic bat-inspired algorithm. [arXiv:1004.4170](https://arxiv.org/abs/1004.4170)
14. MINE project. Gene expression data sets, Spellman CDC15 processed matrix. [Dataset](https://www.exploredata.net/Downloads/Gene-Expression-Data-Set)
15. NCBI Gene Expression Omnibus. Yeast cell-cycle expression series GSE4987. [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4987)
16. NCBI Gene Expression Omnibus. Yeast heat-shock expression series GSE15147. [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15147)
17. NCBI Gene Expression Omnibus. Yeast diauxic shift series GSE28. [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28)
18. NCBI Gene Expression Omnibus. Wild-type yeast osmotic stress series GSE13097. [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13097)
19. Kanehisa Laboratories. KEGG REST API and S288c organism record. [API](https://www.kegg.jp/kegg/rest/) · [Yeast reference](https://www.kegg.jp/kegg-bin/show_organism?org=sce)
20. Benjamini, Y., and Yekutieli, D. (2001). The control of the false discovery rate in multiple testing under dependency. *The Annals of Statistics*, 29(4), 1165–1188. [DOI](https://doi.org/10.1214/aos/1013699998)

## Appendices

### Appendix A Source code and reproduction

| Component | Location | Reproducible behavior |
| --- | --- | --- |
| Encoding and evaluation | [encoding.py](../src/iga_iba/encoding.py), [objectives.py](../src/iga_iba/objectives.py) | Two segments, minimum-size repair and one declared score. |
| Genetic phases | [ga.py](../src/iga_iba/algorithms/ga.py), [iga.py](../src/iga_iba/algorithms/iga.py) | Selection, crossover, mutation and finite evaluation allocation. |
| Bat phases | [ba.py](../src/iga_iba/algorithms/ba.py), [iba.py](../src/iga_iba/algorithms/iba.py) | Binary movement, acceptance, inertia and mutation. |
| Scheduling and handoff | [hybrid.py](../src/iga_iba/algorithms/hybrid.py), [hybrid_schedule.py](../src/iga_iba/hybrid_schedule.py) | Shared archive, phase schedule and population state transfer. |
| Data preparation | [prepare_geo_holdout.py](../scripts/prepare_geo_holdout.py), [prepare_geo_validation.py](../scripts/prepare_geo_validation.py) | Explicit sample and ORF filtering with provenance. |
| Validation and KEGG | [validate_scaled_iba.py](../scripts/validate_scaled_iba.py), [analyze_kegg.py](../scripts/analyze_kegg.py) | Frozen paired validation, annotated overlap and global adjustment. |

From the repository root, create a Python 3.11 or later virtual environment if one is not available. Install the local package and development dependencies. Run a small baseline into a fresh output directory.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e '.[dev]'
.\.venv\Scripts\python.exe -m pytest -q
.\.venv\Scripts\python.exe -m iga_iba run --config configs/ba_iba_comparison.toml --output results/report_baseline_rerun
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/report_baseline_rerun
```

The following commands rebuild the comparative reports from existing saved trials. The optimization runs and single-seed replay TOMLs remain in the study directories. The compilation and data acquisition steps for a new run are documented in the repository README and dataset notes. A fresh validation rerun relies on the frozen development-ablation configuration. KEGG recalculates its tests locally from the saved biological biclusters and cached annotation files.

```powershell
.\.venv\Scripts\python.exe -m scripts.final_optimizer_benchmark --report-only --output results/optimizer_study/final_holdout
.\.venv\Scripts\python.exe -m scripts.study_scaled_hybrid_ablation --report-only --output results/optimizer_study/scaled_hybrid_ablation
.\.venv\Scripts\python.exe -m scripts.validate_scaled_iba --report-only --output results/optimizer_study/scaled_iba_validation
.\.venv\Scripts\python.exe -m scripts.analyze_kegg --output results/optimizer_study/kegg_validation
```

The final verified baseline before report assembly contains 448 passing tests. Artifact audits check settings, dataset fingerprints and paired seeds. Replaying a saved report requires its run JSON, histories, saved matrices and manifest. Preparing the public data and KEGG annotation snapshot requires the source files listed in the [dataset notes](../data/README.md).

### Appendix B Detailed comparisons and artifacts

| Reserved matrix, 10,000 calls | Strongest standalone | Selected hybrid cost | Relative cost gain |
| --- | --- | ---: | ---: |
| Synthetic 2347 | Wu IBA | 1.621339 | −3.19% |
| Synthetic 3011 | Tuned IGA | 1.490035 | −6.97% |
| Synthetic 4513 | Tuned IBA | 1.538924 | +0.74% |
| Synthetic 5801 | Wu IBA with ordinary bit flips | 1.508729 | −1.19% |
| Synthetic 6619 | GA | 1.606480 | −3.38% |
| Synthetic 7919 | BA | 1.561187 | −8.05% |
| GSE4987 | Original IBA | 1.472207 | −42.69% |
| GSE15147 | Original IBA | 2.351387 | −28.13% |

| Study | Shared figures and discussion | Detailed numeric export |
| --- | --- | --- |
| Reserved 10,000 | [Primary report](../results/optimizer_study/final_holdout/primary/report.html) | [Comparison](../results/optimizer_study/final_holdout/primary/comparison.csv) · [448 runs](../results/optimizer_study/final_holdout/primary/summary.csv) |
| Reserved 20,000 | [Sensitivity report](../results/optimizer_study/final_holdout/sensitivity/report.html) | [Comparison](../results/optimizer_study/final_holdout/sensitivity/comparison.csv) · [176 runs](../results/optimizer_study/final_holdout/sensitivity/summary.csv) |
| Original IBA genetic refinement | [Refinement report](../results/optimizer_study/original_iba_refinement/report.html) | [84 runs](../results/optimizer_study/original_iba_refinement/summary.csv) |
| Add/remove mutation | [Novelty study](../results/optimizer_study/original_iba_novelty/report.html) | [84 runs](../results/optimizer_study/original_iba_novelty/summary.csv) |
| Dimension-scaled mutation | [Mutation study](../results/optimizer_study/hybrid_mutation_scaling/report.html) | [36 runs](../results/optimizer_study/hybrid_mutation_scaling/summary.csv) |
| Scaled hybrid IGA ablation | [Ablation report](../results/optimizer_study/scaled_hybrid_ablation/report.html) | [48 new or reused runs](../results/optimizer_study/scaled_hybrid_ablation/summary.csv) |
| Fresh validation | [Validation report](../results/optimizer_study/scaled_iba_validation/report.html) | [80 runs](../results/optimizer_study/scaled_iba_validation/summary.csv) · [Biological memberships](../results/optimizer_study/scaled_iba_validation/selected_memberships.csv) |
| KEGG | [Pathway report](../results/optimizer_study/kegg_validation/report.html) | [416 tests](../results/optimizer_study/kegg_validation/pathway_tests.csv) · [Mapping coverage](../results/optimizer_study/kegg_validation/mapping_coverage.csv) |

### Appendix C Selected heatmaps and convergence

The plotted heatmap contains only the genes and conditions in that run's selected bicluster. The full input still has 256 genes. A small heatmap is therefore evidence of a small selected subset. The eligible backgrounds and complete matrices remain available in the saved results.

![Figure C1. Expression heatmap for original IBA on GSE13097, optimizer seed 101. The axes show the selected gene and GEO sample IDs.](../results/optimizer_study/scaled_iba_validation/gse13097_orf256/original_iba/figures/iba_seed_101_heatmap.png)

![Figure C2. CDC15 optimizer seed 29 under the scaled hybrid, full bat-only, matched bat-only and original IBA. The matched run stops earlier at the hybrid's bat-work cutoff.](../results/optimizer_study/scaled_hybrid_ablation/spellman_cdc15_orf256_optimizer_seed_29_convergence.png)
