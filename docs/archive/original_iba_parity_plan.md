# Original IBA parity implementation plan

> Execute inline using Superpowers executing-plans and test-driven-development.

**Specification:** The approved next task is a runnable IBA-only hybrid that
reproduces original standalone IBA, with a regression test proving parity.
This establishes the control for the subsequent genetic-refinement study.

## Constraints

- Preserve existing optimizer code and all frozen final benchmark artifacts.
- Use original IBA from configs/ba_iba_comparison.toml: population 50,
  uniform initialization, bounded arctangent inertia and automatic ordinary
  bit-flip mutation. Disable IGA explicitly.
- Use development cases only. Do not retune or claim an improvement.
- Work in the existing authorized checkout; retain unrelated local changes.

## Review focus

- Resolved bat settings must match the original configuration on every shape.
- Initialization-only, partial-sweep and iteration-limited searches must agree.
- Equality must cover proposals, checkpoint populations, RNG state, history,
  selected mask, objective components, work and stopping reason.
- Saved configurations must preserve dimension-dependent automatic mutation.
- Proof reports must compare the intended methods and identify development data.

## Task 1: Runnable parity configuration and regression coverage

Files: configs/hybrid_original_iba_parity.toml; tests/test_original_iba_parity.py.

1. Write tests loading the new configuration and comparing both optimizers
   on 40 × 12, 64 × 6 and 64 × 25 matrices, seeds 0/11/29, and boundary budgets.
2. Run them; expect failure because the new configuration does not exist.
3. Add the TOML with both methods and original IBA settings. Keep IGA
   settings present for schema validation, with its phase disabled.
4. Run the regression tests and a saved-result round trip; expect exact equality.

## Task 2: Full-budget development proof and shared visualization

Reuse the normal experiment and report APIs. Run synthetic development
matrices 42/73/607 and the CDC15 development pilot, seeds 0/11/29, at
10,000 evaluations. Save configurations, results and a numerical parity
audit under results/optimizer_study/original_iba_parity. Generate shared
convergence and normal offline reports. Expect 12 identical method pairs.

## Task 3: Verification, review and handoff

Run pytest, Ruff, formatting, compilation and diff checks. Rebuild a saved
report with optimizer entry points blocked. Request one independent review
of the new configuration, tests and proof artifacts. Document the normal
Windows run command and the exact scope of the proof.

## Execution ledger

Baseline: final benchmark verified 370 tests in the preceding task. The
existing shared bat phase provides the implementation; this task needs a
new configuration and regression coverage, not an optimizer rewrite.

Workspace ruling: retain the current checkout and uncommitted work, as in
the preceding authorized stages. Git metadata is read-only, so this task
does not create a worktree or commit. Cost: changes share the existing diff.

Task 1 complete: the new test failed on the missing configuration, then
passed all 46 cases after adding it. A test-fixture constructor omitted
required gene/condition IDs; the fixture was corrected before the green run.
No optimizer code changed. Command: python -m pytest -q
tests/test_original_iba_parity.py → 46 passed in 6.71 seconds.

Task 2 running: the saved proof runner observes proposals and checkpoint
populations with SHA-256 and saves the final RNG state without drawing
randomness. All nine pairs on synthetic 42/73/607 match at 10,000 evaluations.
The CDC15 development pilot is running. The proof runner and individual
dataset TOMLs are saved beside the results for reproduction.

Task 2 complete: all 12 pairs (24 runs) match on synthetic 42/73/607 and
the 256 × 23 CDC15 development matrix. Every run spent 10,000 evaluations
and saved 200 checkpoints. Both methods agree on proposal and checkpoint
population hashes, final RNG state, objective components, numerical history,
selected bicluster and stopping reason. The hybrid used 50 initialization
and 9,950 bat evaluations, with zero genetic evaluations and inertia
denominator 199. The original algorithms were unchanged.

Task 3 verification: python -m pytest -q → 416 passed in 221.21 seconds.
Ruff, formatting (58 files), compilation and diff whitespace checks passed.
The independent review found no issues; its previously pending CDC15 and
full-suite checks are now confirmed by the execution evidence.

[Combined shared report](../../results/optimizer_study/original_iba_parity/report.html)
[Numerical parity audit](../../results/optimizer_study/original_iba_parity/parity_audit.json)

Rebuild the saved proof and all reports without repeating optimization:

```powershell
.\.venv\Scripts\python.exe results/optimizer_study/original_iba_parity/proof_runner.py --report-only
```

Task 3 complete: the proof and five offline reports rebuilt with both
optimizer entry points patched to raise on invocation. All embedded PNGs
were decoded and verified. The shared convergence plot was visually
inspected. The optimizer-source SHA-256 still matches the frozen final
holdout study. The saved verification.json records report hashes and test
evidence. No default algorithm or frozen benchmark artifact changed.

Independent review: no Critical, Important or Minor findings. The reviewer
independently checked all nine completed synthetic pairs. Its approval is
conditional on the remaining CDC15 proof and full-suite verification.
The reviewer excluded unrelated earlier changes and future IGA-enabled work.

Next-study constraint: bounded inertia currently uses the reachable bat
sweep count. Enabling IGA can change that denominator even with identical
IBA parameter values. A later IGA contribution experiment must control or
separately measure that clock effect; parity alone makes no claim about it.
