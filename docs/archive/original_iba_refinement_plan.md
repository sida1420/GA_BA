# Original IBA genetic-refinement implementation plan

> Execute inline with Superpowers executing-plans and test-driven-development.

**Specification:** Continue the approved parity foundation by enabling IGA
on original IBA and measuring its contribution at equal total work, while
controlling bounded inertia's denominator. Use existing development data.

## Design and constraints

Extend the optional inertia_horizon to bounded arctangent inertia. An absent
value retains every legacy interpretation. A supplied positive integer is
the denominator in both standalone and hybrid bat callbacks. Reject horizons
shorter than the reachable bat-sweep count, including the stagnation bound.
Fixed-inertia searches still reject a meaningless horizon.

The original parity configuration and old final artifacts remain unchanged.
Work in the current authorized checkout and preserve prior uncommitted work.

Freeze three full arms before evaluating outcomes, population 50 and 10,000
evaluations. The IBA-only control uses original uniform initialization,
ordinary automatic mutation, acoustics and a bounded horizon of 199. Enable
the existing archive-roulette IGA operator with eight stagnant bat sweeps,
four-sweep cooldown, 5–30% genetic share and reset-new-bat handoff. Compare
this bundle at horizon 199 against the same bundle's reachable horizon
(190 at the full cap). No tuning or automatic default promotion.

The enabled-versus-disabled contrast includes genetic work, handoff, RNG
consumption and displaced bat work. The horizon-only contrast holds the
enabled hybrid configuration fixed apart from its denominator policy. Exact
phase controls freeze each full run's actual denominator when isolating its
bat workload; recalculating that denominator would invalidate the control.

Use synthetic development matrices 42/73/607 and CDC15, seeds 0/11/29.
Three full arms yield 36 runs; two phase controls for each enabled arm yield
48 additional runs. Compare cost, recovery, dimensions, objective components,
phase improvements, novelty/duplicates and shared convergence. Report matrix
effects separately, with equal matrix weighting for descriptive aggregates.
These are development measurements, not a new holdout or causal isolation of
one genetic operator. The mutation-scaling study remains the next experiment.

## Tasks

1. Add failing regression tests for explicit bounded horizons, actual bat
   callback denominators, short-horizon rejection, saved results and legacy
   parity. Extend config.py, algorithms/iba.py and hybrid_schedule.py minimally.
2. Add tests for a development-only frozen grid and matched-control horizon
   preservation. Implement scripts/study_original_iba_refinement.py using the
   existing experiment, diagnostic, result, plotting and resume helpers.
3. Run the 84-trial study. Save manifests, configs, per-run data, numerical
   comparison and an offline shared report. Rebuild reports without optimizers.
4. Run the full suite, Ruff, formatting, compilation, whitespace checks and
   one independent review. Document the measured outcome and limitations.

## Review focus

- Absent horizons preserve old bounded and paper behavior exactly.
- Explicit horizons affect the callback and recorded schedule consistently.
- Short horizons fail before invalid sweeps; partial phases remain counted.
- Bat controls keep the full run's denominator and initial population.
- No holdout cases, unpaired means, post-outcome tuning or superiority claims.

## Ledger

Baseline: 416 tests passed in the preceding parity task. The original
standalone and IBA-only hybrid matched every proposal on 12 full-budget pairs.
Ruling: continue in the current checkout without commits because Git metadata
is read-only and this preserves the existing authorized work. Cost: shared diff.

Task 1 complete: the bounded-horizon test first failed because validation
only allowed the paper schedule. Explicit clocks now work for either
arctangent formula and both schedulers; absent values keep legacy behavior.
133 focused IBA/hybrid/parity tests passed. The clock override reaches the
actual bat callback and survives a saved-result round trip.

Task 2 complete: the new study-grid test first failed on the missing module,
then all three study tests passed. The matched bat control explicitly freezes
the full run's denominator before changing its workload. The 59 combined
new and parity checks passed. The 84-run development study has started with
its configurations, dataset fingerprints, protocol hash and source hash frozen.

Task 3 complete: all 84 trials finished (36 equal-budget full runs and 48
exact phase controls). All 12 IBA-only controls replay the preceding parity
proof's complete 200-checkpoint numerical histories and selected masks.
The explicit horizon therefore preserves the original bat search at this cap.

At fixed horizon 199, mean synthetic cost gain is −0.1243%, and CDC15 gain
is −0.6922%. The enabled hybrid ties on synthetic 73 and loses on synthetic
42/607 and CDC15. The reachable-horizon variant gives +0.0355% mean synthetic
gain and −0.7382% CDC15 gain. No new default is promoted.

IGA repeats 97.3–97.6% of evaluated masks on the three synthetic matrices
and 90.1% on CDC15 in the fixed-horizon comparison. Its direct archive gains
are sparse. The fixed-horizon hybrid also fails to improve over independent
matched-work phases on all four matrices (three losses and one tie). These
diagnostics support weak genetic contribution under this tested bundle;
they do not separately identify mating, mutation, state reset or RNG effects.

Review fix: independent review found that saved-only reports checked
consistency between arms but did not compare each run against its frozen
job. Added validation of dataset shape/fingerprint, seed coverage, settings,
algorithm and budget before writing any report. Four negative cases failed
before the helper existed, then passed both helper and report-entry checks.
All 17 clock/study checks passed after this fix. The pre-fix suite passed
429 tests; the post-fix full suite passed 433 tests in 288.22 seconds.
No other review findings.

Task 4 complete: Ruff, formatting (61 files), compilation and whitespace
checks pass. The report rebuilds with every optimizer entry point blocked.
All seven embedded PNGs are valid, and four convergence figures have PNG/SVG
exports. The CDC15 shared plot was visually inspected. The artifact audit
checks every frozen job, four input fingerprints, scored initialization for
every case/seed, phase work and clock, genetic-share bounds and reconstructed
objective components. Two saved paper-hybrid fixtures replay numerically
after the clock extension; all twelve original-IBA control replays match.

[Shared development report](../../results/optimizer_study/original_iba_refinement/report.html)
[Artifact audit](../../results/optimizer_study/original_iba_refinement/artifact_audit.json)

The tested genetic bundle remains experimental. The next mutation-scaling
or genetic-novelty study needs its own frozen development contrast; this
comparison does not retune either phase or reuse the final holdout.
