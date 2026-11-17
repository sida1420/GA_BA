# Cooperative IGA–IBA evaluation

The cooperative hybrid searches for one gene expression bicluster. It uses the existing gene and condition masks and minimizes the shared Pearson and size objective. The study asks whether the completed hybrid improves final bicluster quality over standalone IGA, standalone IBA, and independent runs of both methods.

## Method

Start an IBA population of 50 bats and an IGA population of 32 individuals. Each population has its own random stream and best evaluated mask. During the initial search they evolve independently. Exchange starts in the round after both components have recorded 50 complete steps without a significant best-cost improvement. A round contains 10 bat sweeps followed by five genetic generations. The bat mutation rate and the genetic base mutation rate each scale as `1 / (G + C)`.

After each bat block, offer the best bat mask to IGA. A distinct, valid candidate can replace the worst genetic individual if it has lower cost. After the genetic block, a better genetic mask can become IBA's guide. IBA keeps its population, velocities, loudness, and pulse rates during the transfer. Both components reuse the existing objective score for a transferred mask. The hybrid returns the best mask found by either component.

The hybrid checks for stagnation after complete cooperation rounds and uses patience of 10 rounds. Standalone IGA and IBA use their own complete generation or sweep as the unit of stopping. The exchange-disabled control runs the same two populations and returns the better completed result. This tests whether sending candidates helps beyond running both methods independently.

## Evaluation

The 240-run development screen found that immediate exchange could hurt final quality. The 160-run follow-up delayed exchange. Across its four development matrices, final cost fell by 3.58% relative to the selected standalone IGA and 4.55% relative to the selected standalone IBA. Exchange added a 0.19% mean gain over the independent control, with two matrix wins and two ties. These development results selected the candidate for confirmation. [Development report](../results/cooperative_hybrid/warmup/development/report.html)

The frozen confirmation study uses 12 new planted matrices and three previously unused yeast series. Each matrix uses 20 optimizer seeds for each of four arms. The synthetic cases vary pattern, matrix shape, and noise level. Recovery is measured by cell-Jaccard on planted cases. Real-data comparisons use the declared search cost and report each dataset individually. [Confirmation protocol](../results/cooperative_hybrid/warmup/confirmation/study.json) · [Yeast data provenance](../data/README.md)

For each comparison, first average final costs across seeds within a matrix. Compute the relative gain as the reference mean cost minus the hybrid mean cost, divided by the reference mean cost. Average these gains across matrices with equal weight. The study resamples whole matrices to estimate uncertainty. The three primary comparisons use simultaneous one-sided lower bounds with a Bonferroni adjustment. [Project design and decision criteria](archive/hybrid_redesign_design.md)

The longer-stopping development check doubled patience and the search horizons for two seeds each on synthetic 42 and GSE4987. Its synthetic mean favored the hybrid against all controls. On GSE4987, the hybrid tied standalone IBA and exchange disabled, and the IGA mean was lower by 0.005830. The confirmation study uses the original frozen stopping rules. [Stopping sensitivity results](../results/cooperative_hybrid/warmup/stopping_sensitivity/summary.json)

## Confirmation results

All 1,200 frozen trials stopped at their configured stagnation criterion. The cooperative hybrid met all three primary final-cost criteria and both planted-recovery margins. The adjusted lower bounds below are expressed in percentage points of relative gain. Dataset wins, ties, and losses use the mean final cost across the 20 optimizer seeds for each dataset. [Frozen trials](../results/cooperative_hybrid/warmup/confirmation/trials.json) · [Numerical analysis](../results/cooperative_hybrid/warmup/confirmation/analysis.json) · [Shared HTML report](../results/cooperative_hybrid/warmup/confirmation/report.html)

| Reference | Mean cost reduction | Adjusted lower bound | Datasets won / tied / lost | Paired seeds won / tied / lost |
| --- | ---: | ---: | ---: | ---: |
| Standalone IGA | 3.58% | 2.70% | 15 / 0 / 0 | 189 / 56 / 55 |
| Standalone IBA | 2.56% | 1.67% | 15 / 0 / 0 | 141 / 159 / 0 |
| Exchange disabled | 0.18% | 0.03% | 8 / 4 / 3 | 20 / 272 / 8 |

On planted cases, the mean cell-Jaccard difference was +0.0062 versus IGA and +0.0092 versus IBA. Both pass the −0.02 recovery margins. [Per-run costs and recovery](../results/cooperative_hybrid/warmup/confirmation/summary.csv)

| Yeast dataset | Cooperative hybrid | Standalone IGA | Standalone IBA | Exchange disabled |
| --- | ---: | ---: | ---: | ---: |
| GSE3431, metabolic cycle | 0.553999 | 0.567414 | 0.557565 | 0.553841 |
| GSE8825, nutrient-limited growth | 0.621732 | 0.645207 | 0.635882 | 0.623256 |
| GSE13232, cell cycle | 0.954622 | 0.974496 | 0.973840 | 0.955448 |

The transfer logs record 304 bat masks accepted into IGA and 107 genetic masks accepted as better bat guides. In seven of the 107 next blocks, IBA started from the imported guide and improved its archive again. These records describe observed sequences. The exchange-disabled comparison estimates the combined effect of allowing both transfer directions under the study's stopping rules. [Recorded transfers](../results/cooperative_hybrid/warmup/confirmation/contributions.csv)

The larger performance gains were against the standalone methods. The additional gain from solution exchange was small, with 272 of 300 paired runs tied. For this objective and the 15 tested matrices, the cooperative hybrid improved mean final quality over both standalone references and solution exchange contributed a measurable additional gain. The real-data evidence concerns the declared biclustering objective on these yeast subsets.
