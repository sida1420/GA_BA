# Cooperative IGA–IBA project design

16 November 2026

## Intended outcome

Build a small cooperative IGA–IBA method whose final biclusters improve on the strongest standalone IGA and IBA configurations. Establish that exchanging solutions contributes to the improvement. Each method runs under its own stopping settings. Final solution quality and repeatability drive the study.

The user prioritizes a useful hybrid, a simple implementation, shared visualizations, and an understandable report. The proposed controller is the principal addition. The existing binary encoding, objective, bat steps, genetic steps, result files, and visualization stack supply its components.

The [research study](hybrid_redesign_study.md) supplies the supporting literature and experiment links. On GSE4987, the scaled hybrid preserving bats reached mean cost 0.931289, compared with 0.947091 for its bat-only counterpart. Maintaining a separate genetic RNG gave 0.938105. A persistent independent genetic population is the next hypothesis to test.

## Approach selection

| Approach considered | Strength | Assessment |
| --- | --- | --- |
| Short history of good donor masks | Smallest change to the current hybrid. | Useful prototype, but historical donors can become very similar and supply little continuing genetic exploration. |
| Two persistent populations with sparse exchange | Preserves bat state and gives IGA its own evolving alternatives. | Recommended implementation for this project. |
| IGA followed by seeded IBA | Clear two-stage structure. | Simpler fallback if persistent cooperation fails to justify the second population. |

The recommended approach follows the preceding design discussion. Its initial numerical settings below are implementation proposals to pilot on development data.

## Algorithm

Maintain an IBA population with velocities and acoustic state, an independent IGA population, and a recorded best solution from either component. Each component has its own random generator and its own best archive. A controller advances the components and offers solutions between them. The combined output archive records results without silently changing a component's search.

One cooperation round proceeds as follows.

1. Advance the persistent IBA population through a block of bat sweeps.
2. Offer the best valid IBA mask to the genetic population. A valid, distinct migrant replaces the worst genetic member only if it improves that member's score. Update the genetic archive if it improves that archive as well.
3. Advance the persistent IGA population through a block of genetic generations, including its existing adaptive operator rules.
4. Offer the best valid IGA mask to IBA's best archive. Copy it only on a strict improvement. The bat population, velocities, loudness, and pulse rates continue from their previous state.
5. Record the combined best mask and assess stopping after the complete round.

Offer the other component's best evaluated mask even when it is absent from its current population. Reuse its already computed score because both components use the same matrix and objective. Copy transferred masks so the sender, receiver, and recorded output cannot overwrite each other's state. Invalid scores are ineligible. Exact duplicates do not trigger population replacement. A tied best score retains the earlier archive mask.

In IGA, retain the configured elites and otherwise use its normal genetic selection. In IBA, a transferred superior archive mask becomes an ordinary guide for the next bat sweep. The first version transfers genetic information through guidance. It preserves all bat state across exchange.

```mermaid
flowchart LR
    B[Persistent IBA population] -->|Good distinct mask| G[Persistent IGA population]
    G -->|Improved guide| B
    B --> A[Best recorded bicluster]
    G --> A
```

### Initial development settings

| Setting | Starting proposal |
| --- | --- |
| Bat population | 50, using the original IBA operator configuration as the first foundation. |
| Genetic population | 32, using the existing tuned IGA operator family with dimension-scaled bit mutation. |
| Bat work per round | 10 sweeps. |
| Genetic work per round | 5 generations. |
| Exchange | One best candidate in each direction per round. |
| Bat mutation | Ordinary bit flips with probability `1 / (G + C)`. |
| IGA mutation | The configured adaptive rule, with base per-bit probability `1 / (G + C)`. |
| Objective | `pearson_size_v1`, `m1=1`, `m2=10`, `variance_epsilon=1e-12`. |
| RNG streams | `default_rng(SeedSequence([seed, 0]))` for IBA and `default_rng(SeedSequence([seed, 1]))` for IGA. |

These rates resolve separately for every matrix shape. The same component configurations also run as standalone comparators. The development screen additionally includes the original and tuned standalone references so the final competitors are chosen from credible alternatives.

### Stopping

Add an optional stagnation setting to the existing standalone run paths. It is checked after complete IBA sweeps or IGA generations. A starting standalone patience of 50 steps is a development proposal.

For cooperation, assess the best cost after complete rounds. Start with patience of 10 rounds. Improvement is significant for stopping when it exceeds `1e-6 * max(1, abs(anchor_cost))` relative to the last significant improvement. Small gains accumulate against that anchor. The first valid score establishes the anchor. Repeated invalid output alone supplies no evidence of convergence and leaves the failure to a safety stop.

The development follow-up adds optional `warmup_patience`. With a positive value, both components first evolve independently until each has reached that many stagnant complete steps. Their populations and RNG streams continue running. Exchanges begin in the next round, with a fresh round-level stagnation tracker. The selected development candidate uses 50 warm-up steps. A value of zero retains immediate exchange.

Retain a generous maximum of 500 cooperation rounds during development and explicit search safety limits. The controller clips a step to its remaining safety allowance using the existing evaluator mechanism. A round interrupted by a safety limit is recorded as interrupted and supplies no stagnation observation. The saved stop reason distinguishes stagnation, generation or round limits, and evaluation safety stops. A run reaching its safety limit remains visible in the report.

For bounded bat inertia, resolve the cooperative bat-sweep horizon as `max_generations * iba_sweeps_per_round` and keep it fixed through exchange. Resolve the genetic generation bound as `max_generations * iga_generations_per_round`. These bounds are stored in the respective component settings. A pilot must inspect tail behavior and repeat representative cases with longer patience and a larger horizon before selecting the final stopping configuration. The experiment driver gives each method its own settings. Final comparisons use each run's actual endpoint.

## What establishes useful hybridization

Four experimental arms answer the central question.

| Arm | Behavior | Purpose |
| --- | --- | --- |
| Cooperative hybrid | Both populations and both exchange directions. | Candidate method. |
| Standalone IBA | Selected IBA configuration running independently. | Measures whether IGA improves the final result achievable by bat search. |
| Standalone IGA | Selected IGA configuration running independently. | Measures whether bat refinement improves the genetic result. |
| Exchange disabled | Same cooperative controller and component settings, with both transfers disabled. Return the better completed component result. | Measures the value of interaction beyond obtaining two independent answers. |

The exchange-disabled arm keeps component archives private. Merely recording the combined best must never make it a guide. This arm has its own completed-round stagnation behavior. Standalone component settings and stronger development-selected standalone references are retained in the study manifest. If those settings differ, evaluate the stronger references as additional comparison arms.

Direct genetic archive improvements and later bat improvements after an imported guide are descriptive evidence of contribution. A later bat improvement can be associated with a transferred guide without proving a counterfactual cause. The exchange-disabled experiment supplies the stronger evidence for the benefit of interaction.

## Lightweight contribution records

Store one record per exchange with round number, direction, candidate fingerprint, sender score, receiver best before and after, and whether the migration was accepted. Record whether an IBA-to-IGA transfer entered the population, improved the archive, both, or neither.

For genetic-to-bat transfers, record the incoming guide fingerprint and the best score before the next bat block and after it. A matching fingerprint shows that the block started with the imported guide. Label subsequent gains as block-level associations. Fingerprints connect evaluated genetic candidates to successful transfers. The exchange intervention supplies the main scientific comparison.

## Code design and entry points

Keep the public `hybrid` algorithm name and introduce `schedule="cooperative"`, with variant ID `cooperative_iga_iba_v1`. Route this schedule from `HybridIGAIBA.optimize()` to a small implementation in `src/iga_iba/algorithms/cooperative.py`. Give this schedule its own configuration and result validation paths because it owns two populations and can stop naturally.

The starting TOML uses the existing `[search]` and component sections. `[search].population_size` is the bat population size. The cooperative `[hybrid]` section contains `schedule`, `iga_population_size`, `iba_sweeps_per_round`, `iga_generations_per_round`, `patience_rounds`, and `exchange_enabled`. `max_generations` bounds cooperation rounds. Each resolved component dictionary has its own population size and an explicit bat inertia horizon where applicable. Cooperative validation checks shared data conventions and objective parameters without requiring equal population sizes.

The optional `[search].stagnation_patience` is used by standalone IGA and IBA. Its absence preserves the existing configured stopping behavior. The stopping tolerance is the fixed convention above. Cooperative stopping uses `patience_rounds`.

Use two existing SearchContext objects. Keep component counters and best archives private. Aggregate counters and a monotone combined history in the controller's result. Track the selected component, round, and completed bat and genetic steps in history. Combined evaluation counts are the sum of actual component evaluations. Score reuse during exchange does not increment those counters. Protect the overall configured safety cap by temporarily limiting the active context to the remaining allowance. This is an execution guard.

For population summaries, each cooperative checkpoint contains both populations and uses their combined population capacity. Save a `population_capacity` field for cooperative result validation. A completed-run history always ends at the returned combined best score and actual evaluation total.

The normal entry points remain

```powershell
.\.venv\Scripts\python.exe -m iga_iba run --config configs/hybrid_cooperative.toml --output results/cooperative_demo
.\.venv\Scripts\python.exe -m iga_iba visualize --results results/cooperative_demo
```

### Files

| File | Responsibility |
| --- | --- |
| `src/iga_iba/algorithms/cooperative.py` | Persistent-population controller, the two transfer operations, and exchange records. |
| Existing `base.py`, `ga.py`, `ba.py`, `iba.py`, `iga.py` | Optional stagnation support and reuse of existing step functions. |
| Existing `hybrid.py`, `config.py`, `experiments.py`, `results.py` | Schedule routing, independent component settings, normal execution, and saved-result validation. |
| Existing `plots.py` and report renderer | Endpoint-aware figures and cooperative contribution display. |
| `configs/hybrid_cooperative.toml` | Runnable initial candidate. |
| `scripts/study_cooperative_hybrid.py` | Development, frozen confirmation, resumed runs, and report rebuilding. |
| `configs/cooperative_study.toml` | Study datasets, seeds, configurations, and decision settings. |
| `tests/test_cooperative.py`, `tests/test_cooperative_study.py` | Regression checks for cooperation and the experimental comparisons. |

The new controller and study script are the two substantive implementation additions. Changes to the shared modules make them accessible through the normal workflow.

## Development and confirmation

First develop on already inspected synthetic matrices, CDC15, GSE4987, GSE15147, GSE28, and GSE13097. They are development cases. Use five optimizer seeds per case for initial rejection of weak designs. Compare the full method, exchange disabled, its standalone components, and the original or tuned standalone references. Inspect duplicated genetic proposals and actual exchange acceptance.

Keep the first screen small. Compare the proposed 10/5 round with 5/5 and 10/10. Select an interval using development outcomes. If the basic interaction remains weak, test exactly one observed failure's remedy. A pool of four distinct donor masks addresses genetic parent collapse. A single genetic immigrant replacing the worst bat addresses cases where useful alternatives never enter bat search. Give a new bat fresh state while preserving all other state. A segment-aware crossover is a later alternative if parent differences are repeatedly lost. Each candidate is a named configuration with its own recorded settings.

Freeze one hybrid candidate and one primary comparator from each standalone family after development. Rank standalone configurations by their mean completed-run cost within each development dataset, then select the configuration with the lowest average rank across datasets. Break a tie by lower average cost normalized to the best family mean on each dataset, then by configuration ID. This selects one frozen IGA reference and one frozen IBA reference for the primary comparisons. Component configurations that differ from these references remain supporting controls.

Development eligibility requires a positive average cost gain with no dataset-level losses in all three primary comparisons, passing recovery margins, and completed primary runs. The confirmation confidence criteria below remain the final success decision. This permits a promising pilot to proceed to independent evaluation while its confidence interval still includes a tie. Freeze this distinction before confirmation outcomes are observed.

Prepare 12 new synthetic matrices using three positive-correlation pattern families, two matrix shapes, and two noise levels. The shapes are 40 by 12 and 128 by 20, with noise standard deviations 0.05 and 0.20. Generate independent standard-normal background entries. Each block selects `round(0.2 * G)` distinct genes and `C // 2` distinct conditions at random. On its selected conditions, use `u = linspace(0, 1, C // 2)` and either the linear profile `2*u - 1` or nonlinear profile `sin(2*pi*u)`. Each selected gene receives an independent scale from `Uniform(0.5, 2)`, a standard-normal offset, and independent Gaussian measurement noise. Replace only the selected cells with those values. Sort selected condition indices before assigning the profile.

The three families contain one linear block, one nonlinear block, and two competing blocks respectively. In the competing case, use one profile of each type with disjoint gene sets and independently selected condition sets. Measure recovery against the better-matching planted block using the same rule for every method. Store truth in the study's evaluation sidecar and keep it outside solver inputs. Final matrix seeds and checksums are recorded before the candidate is run.

Add three previously unused yeast GEO series with at least 10 declared samples and at least 256 complete uniquely mapped genes. Select accessions through source metadata, save sample and gene-selection rules and source hashes, and freeze the prepared matrices before evaluating candidate outcomes. The preparation task chooses and records the exact accessions using these criteria.

The starting confirmation proposal is 20 optimizer seeds per dataset. Run the complete hybrid, exchange disabled, and the two frozen standalone references. Include distinct component configurations as supporting controls. A resumed study validates input and configuration fingerprints before reusing a completed result.

### Success decision

The thresholds below are project proposals to freeze after the pilot and before confirmation outcomes.

- For each frozen standalone comparator, compute relative cost gain per dataset from the mean completed-run cost, then average those gains with equal dataset weight. Require at least 1% average gain and a positive adjusted matrix-bootstrap lower bound. Require a win on a majority of datasets against each comparator. Report biological cases individually as well.
- Require positive average cost gain over exchange disabled with a positive adjusted matrix-bootstrap lower bound. This supports the contribution of cooperation.
- On planted cases, require the mean hybrid-minus-reference cell-Jaccard difference to be at least -0.02 against each frozen standalone reference separately. Average within each matrix before averaging matrices. Report recovery by pattern family and selected dimensions, so the quality claim remains interpretable.
- Confirm that representative cases retain their conclusion after longer stopping patience. A safety-limited run triggers follow-up completion before a completed-search claim.

Bootstrap independent matrices rather than treating optimizer seeds as independent biological datasets. Freeze exactly three primary comparisons, against the selected IGA reference, selected IBA reference, and exchange-disabled arm. Use 10,000 matrix-bootstrap draws with seed 1207. For simultaneous nominal 95% coverage, take each one-sided lower bound at quantile `0.05 / 3`, using the Bonferroni correction. Also show ordinary two-sided 95% descriptive intervals. Supporting controls do not expand the primary success family. A success statement names the measured objective, recovery results, and evaluated datasets.

## Shared results

Produce one offline HTML report and its supporting CSV files. Show final-cost distributions, dataset-level gains against IGA and IBA, seed wins/ties/losses, recovery, correlation components, dimensions, and representative heatmaps. Show each method's own convergence history and mark its actual endpoint. Separate plots for the methods can share one figure without forcing their horizontal axes to match. Do not extend a stopped run as if it continued searching.

Show accepted genetic guides and the subsequent bat block's improvement in a small contribution table. Distinguish direct genetic improvements from subsequent refinement. Rebuild the report entirely from saved artifacts.

## Deliverables

The project delivers a runnable cooperative hybrid, natural stopping for the standalone comparators, a reproducible confirmation study, a shared results report, and a concise method description explaining the exchange mechanism. The implementation plan follows in [hybrid_redesign_plan.md](hybrid_redesign_plan.md).
