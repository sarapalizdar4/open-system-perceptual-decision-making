# Changelog

## 2026-12-22 · Bounded predictive recovery

Added [one fixed two-model simulation](studies/2026-12-22_predictive-recovery/README.md) with 32 datasets per generating vector and 350 assumed choices per condition. Commit 70e361f froze the 128 single-only fits and scoring rule before transfer. Added six-order scores, Wilson intervals, an optimizer audit, one figure and read-only regression checks. Retained all 64 datasets, including one finite BASE estimate with a convergence warning. Historical analyses and architectures are unchanged.

## 2026-12-22 · One controlled order-sensitive Markov comparison

Added [central relaxation](studies/2026-12-22_central-relaxation/README.md) in a new study directory. Commit 801562b records the protocol, bounded single-only fit, all 88 starts, 10 refinements and the frozen model before the comparison. The following commit adds all six predictions, the independent BASE comparison, C00327 on a separate exploratory page, local sensitivity and boundary diagnostics, numerical validation by uniformization and regression tests. No previous archive changed.

## 2026-12-22 · Initial verified research archive

This entry records the import date. The five stages retain their original numerical records and provenance. Their order reflects the analysis sequence.

1. **Model and original fit.** Implemented the 41-state open system with coherence-dependent upward and downward classical rates. Fitted all five original parameters to five digitized Kiani single-pulse accuracies using 120 ms pulses. Checked the equivalent rate families and sparse generator.
2. **Frozen independent prediction.** Transferred the exact BASE vector to all six unequal orders. Preserved the state between pulses. Compared zero-gap predictions with published means pooled across gaps and checked the solution using DOP853.
3. **Exploratory analysis.** Preserved the refits, Sobol survey and neighborhoods, the hashed set of 36,394 candidates and all six predictions per candidate. Distinguished the primary ranked near miss C31194 from the post hoc example C00327. Retained the unsuccessful full-pattern search, numerical audits and offline explorer.
4. **Hamiltonian ablation.** Refit the two effective classical rates using only the five single observations, checked commutation analytically and propagated both orders numerically. Archived the full-model comparators without refitting them.
5. **Parameter recovery.** Preserved 512 simulations, the four generating vectors, two trial-count scenarios, three initial solver starts and subsequent checks, coverage assessments, likelihood profiles, correlation matrices, 2,873 prediction rows including diagnostics, and failures. Included the extended optimizer audit.
6. **Repository checks.** Added a per-file digest manifest, a clean-directory replay, a NumPy cross-check independent of the archived solvers, privacy checks and offline tests of the guarded GitHub upload. The original snapshots are immutable. Later analyses receive their own directory and commit.
