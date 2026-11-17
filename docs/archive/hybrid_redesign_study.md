# Study for the next IGA–IBA hybrid project

16 November 2026

## Research objective

Develop a simple IGA–IBA combination that produces better final biclusters than the strongest available standalone IGA and IBA implementations. Evaluate completed searches using their own stopping rules. Solution quality, repeatability, and the contribution of cooperation are the main outcomes. Runtime and objective-call counts can remain ordinary run metadata. Matching evaluation caps, phase allocations, or runtime is unnecessary for this project's quality comparison.

The intended claim is an improvement over both standalone methods across the evaluated datasets. Confidence should come from independent datasets, repeated runs, and successful cooperation between the components. This study recommends directions for exploration. The proposed independent genetic population has yet to be tested.

## What our experiments establish

The latest interventions used GSE4987 with 256 genes, 25 conditions, optimizer seeds 7, 17, 37, and 47. Lower cost is better.

| Intervention | Mean final cost | What it establishes |
| --- | ---: | --- |
| Original IBA | 1.031764 | The original project configuration is a strong reference. |
| Original IBA with ordinary mutation disabled | 1.476520 | Its small additional mutations materially help this search. |
| Selected hybrid with fixed mutation probability | 1.472207 | The previously selected configuration transfers poorly to this matrix. |
| Same hybrid with dimension-scaled mutation | 0.983331 | Changing the mutation rate alone closes the large gap on this matrix. |
| Scaled hybrid with IGA disabled | 0.947091 | Its genetic phase and handoff can still reduce final quality. |
| Scaled hybrid preserving bats, shared RNG | 0.931289 | Genetic proposals can help when the bats retain their population and state. |
| Scaled hybrid preserving bats, separate genetic RNG | 0.938105 | The positive result also occurs when genetic draws use a separate stream. |

The scaled hybrid scored 2,137 genetic offspring across four runs. Of these, 1,938 repeated a previously evaluated mask and seven improved the archive immediately. An offspring may also help through later descendants, so direct improvements alone do not measure its entire contribution. [Mechanism summary](../../results/optimizer_study/gse4987_cause/summary.csv), [genetic contributions](../../results/optimizer_study/gse4987_cause/iga_pairs.csv), [handoff and RNG interventions](../../results/optimizer_study/gse4987_cause/handoff_pairs.csv)

The earlier dimension-scaled CDC15 experiment also found few direct genetic gains and a worse outcome after an unproductive burst. A later bat-only candidate then failed to improve consistently on fresh matrices. These results motivate preserving bat progress and obtaining genuinely different genetic parents. They also make GSE4987, CDC15, and all previously inspected matrices development data for the next project. [Earlier phase study](scaled_hybrid_ablation_plan.md), [fresh validation](scaled_iba_validation_plan.md)

## Ideas from the literature

### Genetic proposals can improve guidance

Bi et al.'s SBAGO constructs genetically modified exemplars from previous search information and uses them to guide bats. Section III and Algorithm 1 distinguish genetic exemplar updates from bat position updates. This supports transferring useful genetic information while preserving ongoing bat search. Its full mechanism includes personal bests, one exemplar per bat, tournament replacement, and continuous arithmetic. A binary adaptation using one shared archive would be a simpler project method. The transferable idea is guidance informed by genetic search. [Bi et al., 2022](https://www.ieee-jas.net/article/doi/10.1109/JAS.2022.105695)

### Genetic parents need useful differences

Glover, Laguna, and Martí maintain a small reference set selected for quality and diversity. Their combination and path-relinking procedures use differences between good solutions to construct further candidates. This motivates selecting distinct, good masks and checking whether recombination creates a useful new mask. Our first use can be a small donor pool and an existing crossover operator. Full path relinking is a separate candidate with additional decisions about which intermediate masks to visit. [Fundamentals of Scatter Search and Path Relinking, Sections 3–4](https://www.uv.es/~rmarti/paper/docs/ss1.pdf)

### Exploration and refinement should change different things

Lourenço, Martin, and Stützle describe a simple pattern of perturbation followed by local improvement. Sections 3.2 and 5 explain that a perturbation which is immediately undone offers little diversification, while excessive disturbance can resemble restarting. For this project, IGA can generate different subsets and IBA can refine them through small edits. Their account motivates treating the relationship between these operations as the design problem. Our IBA remains a stochastic population search, so applying it in this role does not establish a local optimum. [Iterated Local Search](https://arxiv.org/html/math/0102188v1)

### Gene and condition membership deserve explicit attention

OAEVOB mutates biclusters through gene or condition addition, replacement, and removal. Its full method uses integer lists, virtual expression measures, online adaptation, and multiple biclusters. A small binary membership edit is one transferable idea. We already tested a random add/remove branch, which increased novelty without a consistent quality gain. That branch has lower priority than fixing how parents are supplied and useful offspring are transferred. [Galindo-Hernández et al., 2025, crossover and mutation](https://doi.org/10.1093/bib/bbae681), [our novelty study](original_iba_novelty_plan.md)

Wu et al.'s Fig. 8 supplies the existing alternating reference. Its one-sweep/one-generation structure, incomplete state-transfer specification, and unsuccessful reconstruction motivate exploring a different interaction. The next method should retain credit for the inherited encoding, objective, and operators while explaining its new cooperation rule. [Wu et al., 2025, Fig. 8](https://www.nature.com/articles/s41598-025-18326-x.pdf)

## Three promising approaches

| Approach | Interaction | Why it may work | Additional implementation |
| --- | --- | --- | --- |
| Preserve bats and use a small donor pool | Occasionally recombine distinct good masks from a short history. Useful children update the shared best archive. | Builds directly on the positive state-preservation result and avoids population-wide reset. | A short list of masks and scores, with ordinary duplicate checks. |
| Persistent IGA and IBA with sparse exchange | Each method keeps its population. Occasionally send a distinct IBA elite into IGA and let IGA's evaluated children improve the shared archive. | Gives IGA a source of parents beyond the latest converged bat population and lets both searches accumulate progress. | A second existing Population object and one exchange operation. |
| IGA followed by seeded IBA refinement | Let IGA explore, seed IBA with several distinct genetic outputs, then finish refinement. | Provides a clear division of work and a simple explanation in the report. | A way to initialize IBA from supplied masks and preserve the best stage output. |

The first approach is the smallest change. Its donor history can still become a list of near-identical masks. The second has the strongest rationale for sustained cooperation because the genetic population has its own history. The third is easy to implement and explain, but cooperation ends after initialization and genetic diversity can disappear during refinement.

## Recommended direction

Prioritize persistent IBA with a small persistent IGA population and occasional exchange. Use the donor-pool approach as the first, smaller prototype. Keep the sequential pipeline as the alternative if maintaining the extra population brings little benefit.

IBA already demonstrates effective refinement through small edits. IGA needs parents that retain alternatives beyond IBA's current neighborhood. Keeping separate populations gives each method that role without inventing another optimizer. The initial transfer can be conservative and use the same rule supported by the recent experiment. Evaluated genetic children may improve the best archive, while existing bats keep their positions, velocities, loudness, and pulse rates. A better archive mask can then guide subsequent bat proposals.

The core interaction would be

```text
Initialize IBA and a small IGA population using separate random streams.
Keep the best valid mask found by either method.

Repeat complete cooperation rounds:
    Advance the existing IBA population for a short block of sweeps.
    Offer its best distinct mask to IGA, replacing a worse genetic member.
    Evolve the existing IGA population for a short block of generations.
    Update the shared best mask from evaluated genetic offspring.
    Continue IBA with its existing population and state.

Finish when cooperation has stopped producing meaningful improvements.
Return the best recorded mask.
```

IGA uses the existing adaptive crossover and mutation machinery. Initial exploration should reuse working binary operators and dimension-scaled bat mutation. A separate genetic RNG is two seeded generator objects and allows the bat stream to continue without genetic draws shifting it. Execution can stay sequential in the current Python process.

Archive-only transfer has a specific limitation. A child with worse immediate cost cannot introduce a new bat search region directly. If that limits the first prototype, test replacing one weak bat with a distinct, good genetic child and initialize state only for that new bat. This permits a potentially promising region to be explored while most bats continue their existing trajectories. It is a second transfer hypothesis to test after the archive-only version.

## Small changes worth exploring

### Parent selection before new mutation operators

Exact duplicate checks already have a simple representation through mask bytes. Start by choosing genetically distinct parents. If duplicates remain common, compare a few good candidate donors and choose the one with the most different gene and condition membership. The existing cell-Jaccard machinery can help describe how different their selected submatrices are. Distinctness alone does not establish that a parent is useful, so retain selection pressure toward good cost.

### Recombination that respects the matrix structure

Gene order in a CSV generally supplies identifiers and storage order. The current two-point crossover can exchange a slice based on that order. A small alternative treats the gene and condition segments separately and recombines their differing bits. Another simple probe pairs parent A's gene mask with parent B's condition mask, and vice versa. Both are project hypotheses. Gene coherence depends on selected conditions, so a new combination needs evaluation even when both parents are good.

Try one segment-aware crossover only if distinct-parent exchange remains weak. It should be available to the standalone IGA comparison as well, so the improved genetic component has a meaningful standalone reference.

### Seed refinement from several distinct solutions

The sequential approach should seed IBA with several different genetic masks. Copying one best genetic mask into every bat discards much of the information IGA found. The existing shared best archive can preserve every stage's strongest result. With that archive, subsequent refinement cannot worsen the best score already found within that run. Strict improvement over a separately run IBA remains an experimental outcome.

## Keep the implementation small

Reuse Population, BatState, genetic_step, bat_step, repair, the objective, and the existing result and plot formats. The main addition is a controller for two persistent populations and their exchange. Use one fixed exchange interval in the first prototype. A brief pilot can set it before the final evaluation.

The initial version needs a clear transfer rule and the second population. More elaborate mechanisms such as per-bat learned exemplars, an operator-selection model, or a complex archive-management system would substantially expand the project. The donor pool and the sequential pipeline offer simpler alternatives if cooperation remains weak.

An exchange event only needs to record the incoming child's score, whether it improved the archive, and the best score reached after the following bat block. Those records can show immediate genetic gains and subsequent improvements with genetic ancestry. Preserve both parents' provenance for descendants. A small comparison with exchange disabled can establish whether interaction helps beyond running two searches alongside each other.

## A quality-focused experimental project

### Allow each method to finish its search

Use the strongest standalone IGA and IBA configurations as comparators. Let each finish under its own declared stagnation rule and a generous safety limit. For the hybrid, assess stagnation after complete cooperation rounds so both components have an opportunity to contribute. Choose these rules during development and inspect the tails of convergence curves before freezing them. Limits may differ among algorithms. The primary tables compare the final bicluster outcomes from completed runs.

### Keep development separate from confirmation

All matrices already inspected in the current project belong to development. Use them to reject weak cooperation rules quickly. Freeze one simple hybrid before opening the next independent confirmation set. Evaluate several synthetic pattern types, noise levels, and matrix shapes alongside multiple real expression datasets. A practical starting proposal is 20 runs per dataset, with the final dataset count and run count set after a short pilot.

The original standalone IBA, the strongest available IGA, and any strengthened standalone components used in the new hybrid should be included. Each method can have its own population size and stopping settings. Use the same expression data and declared scoring interpretation to make the meaning of better bicluster quality consistent.

### Support the eventual claim directly

For each dataset, show final cost, variation across runs, selected dimensions, correlation, and dispersion. On planted cases, add cell-Jaccard recovery. Real-data heatmaps and annotation analysis can describe the selected biology. Synthetic recovery and biological coherence deserve attention because lowering the search objective alone answers a narrower question.

Compare the hybrid separately with IGA and IBA. Report dataset-level wins, ties, and losses and uncertainty across independent matrices. Repeated optimizer seeds quantify search variability within a matrix. The final conclusion should identify the datasets and outcome measures on which the hybrid improves.

Three simple comparisons are enough for the cooperation argument. Evaluate the complete hybrid, IBA by itself, and IGA by itself. For the chosen candidate, add one exchange-disabled check to test the contribution of cooperation. A pipeline can additionally record its score before and after IBA refinement. These measurements connect the method's design to its quality gains.

The intended report narrative is that IGA contributes alternative subsets, IBA refines them, and cooperation produces consistently better biclusters on independent cases. A successful project earns that statement through completed-run quality and evidence of useful exchange.

## Exploration order

1. Reproduce the state-preserving scaled hybrid and establish strong completed-run IGA and IBA references on development data.
2. Try the small donor pool and archive-only genetic transfer.
3. Add a persistent genetic population if donor collapse persists. Keep the bat state and transfer rule simple.
4. Compare the IGA-to-IBA pipeline as the simpler alternative.
5. Test one weak-bat replacement or one segment-aware crossover only when an observed failure gives it a clear purpose.
6. Select the smallest convincing candidate, freeze its settings, and evaluate it on independent cases with shared final-quality figures.

This ordering follows the measured state-preservation result while addressing the largely redundant genetic proposals. It keeps new behavior tied to an observed search problem.
