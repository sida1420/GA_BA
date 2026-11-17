# Implementation overview: hybrid IGA-IBA biclustering

This document converts the supplied literature overview into guidance for implementing
the assignment in the existing Python scaffold. It is a development reference, not an
experimental report. No algorithm, configuration value, or result has been implemented
by creating this document.

**Recommended starting point:** implement the binary IGA-IBA method from Wu et al.
[R3], establish GA/BA/IGA/IBA comparisons, and then evaluate selected improvements
from the other papers individually.

Evidence labels used below:

- **Source:** directly supported by the cited paper, equation, figure, or section.
- **Project proposal:** an implementation choice recommended here; not a paper claim
  or a decision already approved by the group.
- **Open:** information missing or inconsistent enough to require an explicit decision.

Page references are one-based PDF page numbers. The pasted overview is a secondary
summary; the local papers take precedence where their methods provide more detail.

## 1. Sources and what each contributes

| ID | Source | Implementation contribution | Relevant evidence |
| --- | --- | --- | --- |
| R1 | Shehab et al. (2023), *A Comprehensive Review of Bat Inspired Algorithm: Variants, Applications, and Hybridization*. [PDF](../related_works/A%20Comprehensive%20Review%20of%20Bat%20Inspired%20Algorithm.pdf); [DOI](https://doi.org/10.1007/s11831-022-09817-5) | Motivation for binary adaptation, diversity monitoring, and explicit local/global search controls. A review supplies context, not a complete implementation specification. | pp. 3-5: BA formulation and binary variants; pp. 24-25: limitations and future directions. |
| R2 | Al-Asadi and Al-Mamory (2023), *An Improved BAT Algorithm Using Density-Based Clustering*. [PDF](../related_works/An%20Improved%20BAT%20Algorithm%20Using%20Density-Based%20Clustering.pdf); [DOI](https://doi.org/10.4114/intartif.vol26iss72pp102-123) | Optional density-informed initialization, Logistic/Tent local perturbation, and stagnation recovery. Requires adaptation from continuous search to binary biclustering. | pp. 6-10, Section 4; Algorithm 2 on p. 8. |
| R3 | Wu, Wang, and Wang (2025), *Gene expression data mining by hybrid biclustering with improved GA and BA*. [PDF](../related_works/Gene%20expression%20data%20mining%20hybrid%20biclustering%20improved%20GA%20and%20BA.pdf); [DOI](https://doi.org/10.1038/s41598-025-18326-x) | Primary method: gene/condition masks, chaotic initialization, improved BA updates, adaptive GA operators, weighted objective, and alternating hybrid loop. | pp. 4-9, Eqs. (1)-(16); Figs. 7-8 on pp. 10-11; experiments on pp. 13-17. |
| R4 | Bi et al. (2022), *Self-adaptive Bat Algorithm With Genetic Operations*. [PDF](../related_works/Self-adaptive+Bat+Algorithm+With+Genetic+Operations.pdf); [DOI](https://doi.org/10.1109/JAS.2022.105695) | Optional feedback architecture using genetically updated exemplars and stagnation-triggered tournament replacement. This is a different coupling mechanism from R3. | pp. 3-5, Section III and Algorithm 1. |
| R5 | Galindo-Hernández et al. (2025), *Online-adjusted evolutionary biclustering algorithm to identify significant modules in gene expression data*. [PDF](../related_works/evolutionary%20biclustering%20algorithm%20identify%20modules%20in%20gene%20expression%20data.pdf); [DOI](https://doi.org/10.1093/bib/bbae681) | Optional integer representation, adaptive evolutionary parameters, redundancy control, and overlap-aware evaluation. Useful for scalability and later extensions. | pp. 3-7: preprocessing and operators; p. 7: Algorithm 2; p. 8: evaluation and parameters. |

The exploration/exploitation roles depend on the variant. R1 and R4 discuss weak
exploration in standard BA; R3 assigns global exploration to its improved BA phase
and local refinement to IGA. Implement the stated operators and measure their effects
rather than treating these role descriptions as universal properties of GA or BA.

## 2. Corrections and clarifications to carry into implementation

| Topic | Reading of the sources | Consequence for the project |
| --- | --- | --- |
| Hybrid scheduling | R3 Fig. 8 runs IBA followed by IGA **inside each iteration**. Fig. 7 and the opening paragraph on p. 10 pass the BA population into GA. A later sentence on p. 10 reverses the direction. | **Project proposal:** follow Fig. 8, using repeated `IBA -> IGA` updates of one population. Record this interpretation in run metadata. A one-time cascade is a separate experimental variant. |
| Meaning of M1/M2 | R3 Eq. (16) uses two weights multiplying reciprocal gene and condition counts. Its grid is `{0.1, 1, 10, 100}` and its later setting is `M1=1, M2=10` (pp. 9, 13). | This is a scalar weighted minimization objective. The paper does not establish a golden-ratio constraint or two independent Pareto objectives. Any golden-ratio experiment must be labeled a project extension. |
| Separation between modules | The prose links M2 to separation, but Eq. (16) contains a within-bicluster correlation term and size penalties, with no explicit between-module distance. | Do not add a separation term under the name of exact reproduction. Measure separation separately or define an extension explicitly. |
| Single versus multiple biclusters | R3 Fig. 8 returns one best gene/condition subset. The scaffold permits a list of biclusters. | Start with one returned bicluster. An archive or repeated-extraction procedure for multiple modules needs its own selection and overlap policy. Population size is not the number of discovered biological modules. |
| OAEVOB fitness | R5 evaluates ACV with different similarity measurements and reports them separately. VEt guides mutation. | Do not invent a sum of Pearson, biweight, distance correlation, MI, and VEt and attribute it to R5. |
| Reported performance | R3 reports scores such as FMI 0.99, SC 1.0, DBI 0.2, and ARI 0.92, while Table 2 gives different values for its advanced-method comparison. | Keep results attached to their experimental setting. They are literature observations, not expected outputs or test thresholds for this code. |
| Pathway identifiers | R3 p. 16 discusses KEGG while also giving a GO identifier. | Keep GO terms and KEGG pathways separate in enrichment output and report captions. |

## 3. Data and representation contract

### 3.1 Input and output

Use `ExpressionData` from [types.py](../../src/iga_iba/types.py): a finite numeric matrix
`X` with shape `(G_total, C_total)`, genes in rows, conditions in columns, and aligned
gene/condition identifiers. Record preprocessing and identifier mappings so selected
indices can be traced back to original genes.

**Source:** R3 p. 13 describes quantile normalization, KNN imputation with `k=15`
for its stated missingness setting, and wavelet denoising. R5 pp. 3-4 uses
technology-dependent preprocessing, including a different treatment of sparse
single-cell data. These pipelines are not interchangeable defaults.

**Project proposal:** begin with a synthetic dataset and one traceable yeast dataset.
Select preprocessing after checking the actual input format, missingness, and existing
normalization. Preserve raw data; save the effective preprocessing settings and retained
IDs. Wavelet choice, threshold, axis, and boundary behavior remain open if following R3.

Return `OptimizationResult` containing decoded `Bicluster` indices, convergence
history, and metadata. In the initial reproduction-oriented version, its bicluster
list contains one best solution. Preserve the original expression values in extracted
submatrices; selection flags do not replace expression measurements.

### 3.2 Binary chromosome

**Source:** R3 pp. 8-9, Fig. 6, and Fig. 8 define a chromosome of length
`D = G_total + C_total`:

```text
z = [gene-selection bits | condition-selection bits]
rows = positions of 1 in z[:G_total]
cols = positions of 1 in z[G_total:]
bicluster_values = X[np.ix_(rows, cols)]  # Cartesian submatrix, with numpy as np
```

This is a mask over row and column choices, not a flattened `G_total * C_total`
matrix of expression values. For example, `[0,1,0,1 | 0,1,0,1]` selects zero-based
rows `(1,3)` and columns `(1,3)` in a 4-by-4 matrix.

Use Cartesian indexing explicitly: NumPy's `X[rows, cols]` with two index arrays
selects paired entries rather than the full selected row-by-column submatrix.

**Project proposal:** use Boolean population arrays of shape `(P, D)`, with floating
velocity arrays for BA. Implement encode/decode and feasibility in
[encoding.py](../../src/iga_iba/encoding.py). Require at least two genes and two
conditions to attempt pairwise correlation. Also define behavior for constant gene
profiles within the selected conditions, non-finite values, and duplicate candidates.
The minimum dimensions alone do not guarantee a meaningful correlation.

Any repair must use the run's seeded RNG, preserve chromosome length and segment
boundaries, and be logged. Specify whether infeasible candidates are repaired or
rejected; never assign them an apparently good finite score.

## 4. Objective function and numerical behavior

**Source:** R3 Eqs. (14)-(16), p. 9, define average pairwise gene correlation and a
cost to minimize. For selected rows `I`, selected conditions `J`, and
`g = |I|`, `c = |J|`:

$$
\bar\rho(B)=\frac{1}{\binom{g}{2}}
\sum_{i<j,\ i,j\in I}\rho(X_{i,J},X_{j,J}),
$$

$$
F(B)=(1-\bar\rho(B))+\sigma_\rho+\frac{M_1}{g}+\frac{M_2}{c}.
$$

Use Pearson correlation for the initial R3-oriented implementation. Increasing `g`
or `c` lowers the corresponding size penalty, while high positive correlation lowers
the coherence penalty. Replacing signed correlation with absolute correlation changes
which patterns are rewarded and must be a separate option.

**Open:** R3 introduces `sigma_rho` in Eq. (16) without a sufficiently explicit
definition in the accompanying method text. A plausible **project proposal** is the
population standard deviation of the same pairwise correlations (`ddof=0`), but this
must be recorded as an interpretation, not presented as a verified paper definition.

Implementation requirements for [objectives.py](../../src/iga_iba/objectives.py):

- Return the total cost and its separate components: mean correlation, dispersion,
  gene penalty, and condition penalty.
- Define constant-profile, NaN, empty-selection, and overflow handling before search.
- Use one cost direction across all optimizers: smaller is better.
- Keep GA selection utility separate from raw objective cost. R3 uses roulette-wheel
  selection; feeding raw minimizing costs into roulette would favor worse candidates.
  A proposed utility is `1 / (1 + F)` for valid nonnegative costs, normalized over
  eligible candidates, with explicit handling of a population having none.
- Use `M1=1, M2=10` as a paper-reported starting setting, not a validated optimum for
  a new dataset. Search the 16 weight pairs from the reported grid only under a
  declared tuning protocol. Costs under different weight pairs are different
  objectives; do not rank those runs solely by their own raw costs.

**Independent arithmetic check:** under the proposed dispersion interpretation, two
perfectly correlated genes over two conditions have `rho=1`, `sigma_rho=0` and cost
`1/2 + 10/2 = 5.5`. With four perfectly correlated conditions, the cost is
`1/2 + 10/4 = 3.0`. This is a small-case check of the proposed implementation,
not a biological performance target.

## 5. Algorithm components

### 5.1 Baselines: GA and BA

Implement [ga.py](../../src/iga_iba/algorithms/ga.py) with fixed-probability crossover
and mutation, and [ba.py](../../src/iga_iba/algorithms/ba.py) with a documented binary
adaptation. Use the same representation, objective, feasibility rules, data, and
evaluation accounting as their improved versions.

**Source:** R1 pp. 4-5 explains why continuous BA needs reformulated binary
operators. R2 pp. 4-6 describes the continuous BA state and update sequence.
**Project proposal:** use a shared binary transfer mechanism for BA and IBA so their
comparison isolates the additional IBA mechanisms. Call this comparator a binary BA
baseline; it is not unchanged continuous BA.

Freeze baseline operator definitions, parameter values, acceptance rules, and stopping
criteria before comparing against improved methods. An improvement attributed to
adaptive operators must not actually come from a different objective or data pipeline.

### 5.2 Logistic initialization

**Source:** R3 Eq. (12), p. 8:

$$
a_{i,j}=4a_{i-1,j}(1-a_{i-1,j}),\qquad
z_{i,j}=\mathbf{1}[a_{i,j}\geq 0.5].
$$

Generate initial coordinate seeds from the run RNG and record them or the generator
seed. R3 specifies seeds in `(0,1)` excluding `0.5`. **Project proposal:** detect
degenerate/repeating sequences and duplicate chromosomes, and declare any resampling
or repair policy. Finite-precision chaotic initialization does not guarantee distinct
candidates or uniform coverage. Compare it against uniform initialization in an ablation.

### 5.3 Improved BA

**Source:** R3 pp. 4-5, Eqs. (1)-(4), adds dynamic inertia, a V-shaped binary
transfer, and flip mutation. Implement these in [iba.py](../../src/iga_iba/algorithms/iba.py)
with explicit bat state: chromosome, velocity, frequency, loudness, and pulse rate.

The transfer function is:

$$
V(v)=\left|\frac{2}{\pi}\arctan\left(\frac{\pi}{2}v\right)\right|.
$$

Flip a bit with probability `V(v)` and otherwise retain it. Interpret the inverse-bit
notation in the paper as logical complement `1 - bit`, never numeric reciprocal.
Keep this velocity-driven flip separate from the additional mutation probability.

The inertia schedule printed in R3 Eq. (2) is:

$$
\omega(t)=\omega_{max}-(\omega_{max}-\omega_{min})\arctan(4t/T).
$$

**Open:** this expression is not normalized to end at `omega_min`. For example,
`omega_max=0.9`, `omega_min=0.4`, and `t=T` give approximately `0.2371`, below
the named minimum. These numbers illustrate the issue; they are not reported
parameter settings. Preserve the printed equation in a reproduction-oriented mode,
or identify normalization/clipping as a separate project modification.

Document velocity bounds, update order, the meaning of each iteration index,
local-search acceptance, and when loudness/pulse updates occur. The input matrix
and masks must remain unchanged when a rejected candidate is evaluated.

### 5.4 Improved GA

**Source:** R3 pp. 7-11, Eqs. (10)-(11), and Fig. 8 use adaptive crossover/mutation,
multi-point crossover, and roulette-wheel selection. Implement those mechanisms in
[iga.py](../../src/iga_iba/algorithms/iga.py), reusing the GA operators where possible.

Compute adaptive probabilities from a documented higher-is-better utility so the
paper's `f_max` and `f_avg` comparisons have consistent meaning. Specify `k1` through
`k4`, enforce probabilities in `[0,1]`, and define a fallback for the equal-fitness
case where `f_max - f_avg = 0`. These details are not settled by the pasted summary.

R3 Eq. (8) also refers to an optimum/target-based fitness expression. A true optimum
is not available for real gene-expression biclustering. Do not substitute evaluation
labels or an assumed optimum into this formula. Keep any use of Eq. (8) distinct
from the Eq. (16) biclustering objective and justify the available inputs first.

Mutation must preserve the row/condition segment contract. Define the exact bit-flip,
swap, or insertion operator; a name such as "mutation" is not enough to reproduce it.

## 6. Hybrid orchestration and population handoff

**Source:** the recommended schedule follows R3 Fig. 8 on p. 11. This is repeated
alternation, not a complete independent optimizer run inside every phase.

```text
initialize one population with Logistic mapping
repair/reject candidates and evaluate through a shared evaluator
initialize BA state and an independent best-so-far record

while the shared evaluation budget permits:
    perform one IBA update of the current population
    evaluate eligible candidates and update the best-so-far record
    perform one IGA update using that updated population
    evaluate offspring and update the best-so-far record
    reconcile BA state with the individuals retained after IGA
    record phase, objective components, elapsed time, and evaluations

decode and return the best feasible bicluster
```

**Project proposal:** implement the loop in
[hybrid.py](../../src/iga_iba/algorithms/hybrid.py). The existing public
`Optimizer.optimize(data, seed=...)` interface can remain the entry point, but it does
not expose a population handoff. Add internal single-step helpers and a shared state
contract before connecting IBA and IGA; do not merely call their independent
`optimize()` methods, which return final results and may reinitialize populations.

Proposed state contains masks `(P,D)`, raw costs `(P,)`, objective components,
velocities `(P,D)`, loudness/pulse arrays, RNG state, evaluation counters, and a copied
best solution. Keep bat state aligned when selection reorders individuals.

**Implemented project choices:** R3 does not fully specify how GA offspring inherit
BA velocity and acoustic state. The primary `retain_slots` policy keeps velocity,
loudness and pulse rate by bat index across genetic replacement. The optional
`retain_survivors_reset_new` policy preserves survivor state by source index and
resets every evaluated child, including equal masks. With zero elites the latter
resets all velocities between cycles. The
[execution record](hybrid_implementation_progress.md) documents the paper-aligned
operators, coefficients, and limitations.

Preserve best-so-far independently of population replacement. Enforce the objective
budget inside each phase, including initialization, restarts, and offspring scoring;
stopping only at the outer loop can overspend it.

## 7. Extensions informed by the other papers

Keep these optional and disabled in the initial R3-oriented implementation. Each
requires an ablation against the same core method.

| Source idea | Possible implementation | Adaptation needed before enabling |
| --- | --- | --- |
| R2 density-informed initialization | Generate uniform and cluster-informed candidate pools, evaluate both, and retain a population of the required size. R2 allocates more sampling to the two regions nearest each cluster center. | Decide what points are clustered: candidate masks, a continuous latent space, or data embeddings. Specify distance, DBSCAN settings, noise/all-noise handling, rounding of sample counts, and binary projection. Density clusters are not automatically gene biclusters. Count both pools' evaluations. |
| R2 chaotic local perturbation and stagnation recovery | Add a selected Logistic/Tent perturbation operator and a restart hook after a defined no-improvement interval. R2 partitions using cluster information and generates temporary populations. | Define how continuous perturbations become mask changes, the stagnation tolerance/window, and behavior when fewer than two clusters exist. Retain best-so-far and count restart evaluations. |
| R4 SBAGO exemplar feedback | Maintain historical candidate/exemplar state, generate exemplars with genetic operators, and use them to guide BA updates. Replace stalled exemplars with tournament-selected alternatives. | Define binary exemplar generation and guidance, history updates, tournament size, and stagnation threshold. This is an alternative coupling mode, not an extra name for R3's population handoff. |
| R5 redundancy control | Measure pairwise bicluster overlap and replace selected redundant candidates. R5 uses soft/hard thresholds `0.1/0.3`. | Define the overlap formula, replacement priority, and thresholds for this project. Biological modules may legitimately overlap; source thresholds are not universal defaults. |
| R5 online adaptation | Adjust exploration according to population-quality trends. R5 adjusts every `k=5` generations and uses mutation probabilities in `[1/30,0.1]`. | Decide how an ACV-maximizing rule translates to this minimizing cost. Do not reverse improvement/degradation logic. |
| R5 integer coding and SBX | Consider variable-length row/column index lists for a later representation experiment. R5 adapts SBX to integer indices and uses `eta_c` in `[2,30]`. | Define duplicate removal, bounds, list-length alignment, and operators. SBX's name does not mean it operates on binary masks. This would replace the initial encoding/operator design and requires a separate comparison. |
| R5 alternative similarities | Evaluate Pearson, biweight midcorrelation, distance correlation, or MI as separately configured similarity choices. | Define normalization, especially for MI, and computational cost. Do not directly substitute quantities with different scales into Eq. (16) without a new objective specification. |

For an explicit **project-proposed** overlap measure, treat a bicluster as the cell
set `I x J`. For two biclusters, let `h = |I1 intersect I2| * |J1 intersect J2|`:

$$
J_{cells}(B_1,B_2)=\frac{h}{|I_1||J_1|+|I_2||J_2|-h}.
$$

This formula avoids constructing all cell tuples. Record it as the chosen cell-based
definition rather than assuming that every paper's "Jaccard" uses the same objects.
When applying two replacement thresholds, check the hard threshold first. Handle
each unordered pair once and define how competing replacement decisions are resolved.

## 8. Map the work to the existing files

The names below are proposed responsibilities and helper APIs, not existing
implementations. Keep the current `src/` and `docs/` organization.

| Existing file | Responsibility / proposed helpers |
| --- | --- |
| [types.py](../../src/iga_iba/types.py) | Existing input/result dataclasses; add an internal population-state contract and validation rules. |
| [data.py](../../src/iga_iba/data.py) | `load_expression`, `preprocess_expression`, `make_synthetic`; preserve IDs, source information, planted biclusters, and effective preprocessing settings. |
| [encoding.py](../../src/iga_iba/encoding.py) | `encode`, `decode`, `validate_mask`, and a documented repair policy. |
| [objectives.py](../../src/iga_iba/objectives.py) | Pairwise correlations, separately named cost components, invalid-candidate handling, and one counted evaluator shared by all methods. |
| [algorithms/base.py](../../src/iga_iba/algorithms/base.py) | Public optimizer interface, shared budget/RNG conventions, and agreed internal step signatures. |
| [algorithms/ga.py](../../src/iga_iba/algorithms/ga.py), [algorithms/ba.py](../../src/iga_iba/algorithms/ba.py) | Documented baseline operators. |
| [algorithms/iga.py](../../src/iga_iba/algorithms/iga.py), [algorithms/iba.py](../../src/iga_iba/algorithms/iba.py) | Individual improved methods with mechanisms independently switchable for ablation. |
| [algorithms/hybrid.py](../../src/iga_iba/algorithms/hybrid.py) | Shared population, alternating schedule, state reconciliation, and best-so-far preservation. |
| [metrics.py](../../src/iga_iba/metrics.py) | Metric eligibility, label/overlap protocol, coverage and recovery/relevance summaries. |
| [experiments.py](../../src/iga_iba/experiments.py) | Configuration validation, runs across seeds, tuning, benchmark/ablation, runtime/memory, and persistence. |
| [plots.py](../../src/iga_iba/plots.py) | Heatmaps using expression values; convergence and uncertainty plots from stored histories. |
| [kegg.py](../../src/iga_iba/kegg.py) | Gene-ID mapping, background specification, enrichment calls, caching, and adjusted results. |

## 9. Evaluation protocol before reporting FMI, SC, DBI, or ARI

A set of overlapping biclusters is not automatically a partition of observations.
Neither a chromosome nor its objective score is a vector of predicted cluster labels.

| Measure | Required input and interpretation | Required handling |
| --- | --- | --- |
| FMI | Reference and predicted labels on the same observations; compare cluster memberships. Higher is better. | Specify gene-versus-condition observations and how a partition is obtained. Missing references mean unavailable, not zero. |
| ARI | Two aligned label assignments, adjusted for agreement by chance. Higher agreement is better. | A reference partition or a declared run-to-run comparison is required; distinguish accuracy from stability. |
| SC | A common feature matrix, one label per observation, and a declared distance. Higher is better. | Requires `2 <= n_labels <= n_samples - 1`; one returned bicluster alone does not define this evaluation. |
| DBI | Features and a partition; evaluates within-cluster dispersion relative to separation. Lower is better. | Requires a meaningful multi-cluster partition in one declared feature space; it is not the Eq. (16) objective. |

The API contracts are documented in the official scikit-learn references for
[FMI](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.fowlkes_mallows_score.html),
[ARI](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.adjusted_rand_score.html),
[SC](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.silhouette_score.html), and
[DBI](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.davies_bouldin_score.html).
Pin the actual installed version when running experiments.

**Project proposal:** first validate against planted synthetic biclusters with
overlap-aware matching, inspired by R5 p. 8. Define relevance as the average best
cell-Jaccard match from each predicted bicluster to a planted one, and recovery in
the reverse direction. Define empty-set behavior before use. Record gene coverage,
condition coverage, sizes, and duplicate/overlap distributions as well.

For real data without reference memberships, report coherence, coverage, cost
components, runtime, and biological enrichment. Include FMI/ARI only with an explicit
reference protocol. To add SC/DBI, first define a separately documented partition
evaluation. Do not force overlapping membership into arbitrary labels or use
incompatible condition subsets as if they were one common feature space.

Store each metric as a value with eligibility status and reason. Mark missing or
undefined values explicitly; never manufacture scores to fill the report outline.

## 10. Experiments, cost, and biological validation

### 10.1 Dataset progression

1. Small synthetic matrices: known row/condition masks, perfect correlation,
   anti-correlation, noise, missingness, and overlapping planted biclusters.
2. One identified yeast dataset: establish a reproducible run and validate IDs.
3. Additional yeast datasets and sizes: test robustness and scaling.
4. TCGA-BRCA or a cross-technology extension only after the earlier stages work.

**Source:** R3 Table 1 on p. 13 lists yeast data `(2981 genes, 18 conditions)`,
"Elustriation" `(935,15)`, and `cdc_15` `(1154,23)`. These are reported dimensions,
not sufficient dataset identifiers. Obtain exact accession/version, files, filtering,
and labels before claiming reproduction. R3's data-availability statement on p. 17
also refers to requesting datasets from the corresponding author. R5 supplies
additional cross-technology examples, not a reason to expand the first milestone.

### 10.2 Comparisons and ablations

Compare GA, binary BA, IGA, IBA, and the R3-oriented hybrid under common data and
objective definitions, with a shared maximum evaluation budget. The current
`config.toml` values are scaffold proposals; five seeds can support a smoke experiment
but are not an established statistical protocol. Choose and record the full repeated-run
design before drawing conclusions. R5's 36 independent runs are source-specific.

Suggested ablations: uniform versus Logistic initialization; fixed versus dynamic
inertia; extra flip mutation on/off; adaptive versus fixed GA probabilities; IBA
alone versus alternating hybrid. Evaluate R2/R4/R5 extensions in later, named runs.
Separate tuning data/protocol from final reporting, and compare selected settings
under common final evaluation measures.

Count initialization, local search, GA offspring, temporary populations, and restarts.
If caching is introduced, record both requested evaluations and actual objective
computations, and apply the same cache/budget policy to every method. Align convergence
plots by objective evaluations or elapsed time, not only by iterations with unequal work.

### 10.3 Runtime and scaling

**Project analysis:** population masks and velocities require storage proportional
to `P * (G_total + C_total)`, in addition to the expression matrix and temporary
calculations. A direct pairwise-correlation objective for a candidate of size `g x c`
has work on the order of `g^2 * c`. Objective evaluation can dominate the update rules.

Measure loading/preprocessing, optimization, and enrichment separately. Profile before
optimizing; cache identical masks only with the dataset, objective definition, and
weights included in the cache identity. Correlations computed across all conditions
cannot be reused as correlations for an arbitrary selected condition subset.
Do not inherit a claim of linear scalability from update-rule counts alone.

### 10.4 KEGG workflow

**Project proposal:** map selected gene identifiers to a declared organism/namespace,
record mapping failures, and use all eligible measured genes after preprocessing as
the enrichment background. Record pathway source/version or retrieval date, overlap
genes/counts, raw p-values, adjusted p-values, and the multiple-testing family.
Choose a multiple-testing procedure explicitly, such as Benjamini-Hochberg.

Keep GO and KEGG identifiers in separate fields. Use enrichment as biological
interpretation, not proof of causal or clinical effects. Preserve raw responses and
mapping tables so later changes to the online resource do not erase provenance.

### 10.5 Minimum run artifacts

Save the effective configuration, dataset fingerprint and IDs, preprocessing metadata,
algorithm/variant name, seed/RNG information, package versions, hardware, elapsed
optimization time, peak-memory measurement method, evaluation counts, decoded indices,
objective components, history, metric statuses, and optional enrichment results.
Record all deviations from the source method alongside the results.

## 11. Decisions to settle before implementation

| Decision | Recommended interpretation or next action | Status |
| --- | --- | --- |
| Hybrid loop | Repeated IBA then IGA, following R3 Fig. 8. | Project proposal; record the conflicting prose. |
| Objective dispersion | Define `sigma_rho`; proposed population SD of selected pairwise correlations. | Open; blocks a claim of exact Eq. (16) reproduction. |
| M1/M2 | Scalar weights; start from reported `1,10`; tune under a separate protocol. | Source setting available; project tuning protocol open. |
| Inertia | Choose printed Eq. (2) or a clearly named bounded variant. | Open. |
| Adaptive GA | Set `k1..k4`, utility mapping, equal-fitness fallback, and exact operators. | Open. |
| Feasibility | Minimum dimensions, constant-profile handling, repair/rejection, tie rules. | Open. |
| BA state after GA | Align survivor state and declare initialization for new offspring. | Open. |
| Number of returned modules | Start with one best bicluster; specify archive/extraction before producing many. | Project proposal. |
| Evaluation labels and overlap | Use synthetic membership matching first; define any partition protocol separately. | Open for real-data FMI/ARI/SC/DBI. |
| Dataset reproduction | Verify accession, version, preprocessing, retained IDs, and reference labels. | Open. |
| Optional enhancements | Keep R2 density search, R4 exemplars, and R5 representation/adaptation as distinct variants. | Project proposal. |

The existing `config.toml` is unchanged. Its `UNDECIDED` fields should be resolved
from this ledger when implementation begins, rather than silently converted to defaults.

## 12. Implementation order and acceptance checks

| Milestone | Deliverable | Acceptance evidence |
| --- | --- | --- |
| 1. Representation and input | Data loading, aligned IDs, masks, decode/encode, feasibility. | Small matrices round-trip correctly; decoded submatrices retain expression values; invalid selections follow the declared policy. |
| 2. Objective | Defined Eq. (16) interpretation and component-wise evaluator. | Hand-calculated correlation/size examples agree; constant profiles and NaNs are handled; cost direction and weight effects are correct. |
| 3. Baselines | GA and binary BA with fixed documented settings. | Same seed reproduces results in the same environment; outputs are feasible; objective budget is never exceeded. |
| 4. Individual improvements | IGA and IBA with separate mechanism switches. | Adaptive probabilities stay in range; equal-fitness populations do not divide by zero; the transfer function returns probabilities; mechanism ablations are possible. |
| 5. Hybrid | Alternating steps sharing one population and evaluator. | IGA receives the updated IBA population; state follows survivors; new offspring state is initialized; best-so-far cost never worsens under fixed weights. |
| 6. Experimental runner | Repeated runs, persistence, synthetic matching, eligibility-aware metrics. | Saved runs can be read back; claimed scores trace to outputs; unavailable metrics carry reasons; budget/seed settings are preserved. |
| 7. Real data and report | Traceable yeast runs, figures/tables, optional enrichment. | Dataset IDs, methods, uncertainty, runtime, and enrichment background are recorded; report claims use generated evidence. |
| 8. Extensions | One separately named R2/R4/R5-inspired variant at a time. | Matched-budget ablation isolates the proposed change; the report distinguishes source mechanisms from project adaptations. |

Completion of this document does not resolve the open research definitions or establish
the performance claims reported in the papers. It supplies the source trail, proposed
contracts, and checks needed to make those future implementation decisions explicit.
