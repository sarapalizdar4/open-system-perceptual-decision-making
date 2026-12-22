# Can six pulse orders recover the generating model?

**Recovery was asymmetric.** With 350 simulated choices per condition, the Markov model won 30 of its 32 datasets. BASE won 19 of its 32. The 95% Wilson interval for BASE includes 50%. In 13 cases the classical model predicted the held-out choices more accurately even though the open system generated them. The protocol therefore provides limited evidence for reliably identifying BASE.

![Winner counts and Wilson intervals](results/Kiani_Predictive_Recovery.png)

| Generating model | BASE wins | Markov wins | Correct | 95% Wilson interval | Ties | Unscorable |
|---|---:|---:|---:|---:|---:|---:|
| BASE | 19 | 13 | 59.38% | 42.26–74.48% | 0 | 0 |
| Markov | 2 | 30 | 93.75% | 79.85–98.27% | 0 | 0 |

These are Monte Carlo intervals for the probability of correct classification, each using 32 independent datasets. A 50% reference represents an even random choice. There is no assumption that the fitted procedures have equal preferences under ambiguity. The two rows describe these two fixed generating vectors and these bounded estimators. Their search budgets differ, and each estimator has only five single-pulse proportions to constrain transfer. The results cannot establish global separation of the architectures or a uniquely quantum mechanism in human data.

## Data and provenance

- Only the two original frozen vectors below supplied generating probabilities. The simulation assumes **350 independent binary choices for every condition**. Each dataset contains 3,850 choices represented by 11 binomial success counts. This count is hypothetical. No observed gap-pooled double-pulse means, participant records, response times or confidence ratings entered this study.
- BASE uses the original [selected vector](../../analyses/single/summary.json), cross-checked against [the BASE entry](../../analyses/recovery/generators.json). Its six ordered probabilities come from the row named BASE in the [zero-gap transfer archive](../../analyses/recovery/predictions.csv). In the order μQ, σQ², μM, σM², α the vector is (533.3059584602619, 537.0182402652702, 14.604443011826564, 60.212203978450475, 0.5183796422476019).
- Markov uses the [frozen parameters](../2026-12-22_central-relaxation/results/frozen.json) and [linked transfer](../2026-12-22_central-relaxation/results/markov_prediction.json) divided by 100 for probability units. Its (m, d, λ) is (2.904880308391957, 2.904880308391957, 12.19855496987707). This generating vector lies on m = d. The classical refits allow m and d to differ.
- Both archived 41-state architectures are unchanged. Each trial starts from the original Gaussian initialization. Single pulses last 120 ms. Each pair uses 120 ms + 0 ms gap + 120 ms, with the full density matrix or probability vector carried forward. The half-neutral readout is applied for the final choice. The three first-pulse diagnostics agree with the corresponding fitted single probabilities within 1e-10 for every transfer.
- The five coherence levels are 3.2%, 6.4%, 12.8%, 25.6% and 51.2%. Ordered doubles in all arrays are 3.2→6.4, 6.4→3.2, 3.2→12.8, 12.8→3.2, 6.4→12.8 and 12.8→6.4 in percent coherence.
- NumPy PCG64 uses entropy [20261222, g, i, b]. The generator index g is 0 for BASE and 1 for Markov. Replicate i runs from 0 to 31, with dataset ID 2i + g. Separate streams use b = 0 for training and b = 1 for testing. The [design](results/design.json) records every seed and population probability.

## Fitting, freeze and prediction

[Protocol](PROTOCOL.md) · [Single counts](results/singles.json) · [Frozen estimates](results/freeze.json) · [Predictions](results/predictions.json) · [Test counts](results/heldout.json) · [All 64 paired scores](results/scores.csv) · [Summary](results/summary.json)

Only the ID, n and five single counts for each dataset enter the fitting workers. The ID seeds the archived BASE starts. Training workspaces contain the archived solver inputs without held-out data or generating vectors. The Markov worker replaces the archived response vector with the five simulated proportions before its first objective call for each dataset. Both procedures minimize the single-pulse binomial deviance up to constant scaling. All 128 selected losses were independently recomputed from the synthetic single counts.

- BASE uses the archived solver, polishing and selection routines. The effective products (1−α)μQ, (1−α)σQ², αμM and ασM² parameterize the search. Five-component representatives are preserved. The mixing coefficient is structurally redundant given these products. The original seed [21937, ID] partitions the bank into three disjoint groups, selecting a single-only start from each. Two BOBYQA searches receive 86 calls each and one Nelder–Mead search receives 118. Trust-region polishing has 20 evaluations, with an optional 14 for a competing basin and 75 BOBYQA calls under the archived conditional rule. Convergence is preferred within 1e-8 deviance of the minimum.
- Markov uses its original 88 projected starts with scrambled Sobol seed 61037 for λT, the archived bounds and 925 or 720 Nelder–Mead calls. Failed starts receive the original bounded L-BFGS-B refinement with at most 55 iterations. The selection rule requires convergence within 1e-7 of the minimum scaled KL score, preferring the original stage and then the lowest start ID.
- Commit `70e361f46be67efe0870fdd0af7ca08d49b4944d` locks both selections, logs, simulation inputs and scoring rule before prediction. The [freeze digest](results/freeze_hash.json) binds the selection and training sources. The transfer workers receive only the frozen endpoints and fixed orders. Both complete prediction arrays were saved and hashed before scoring accessed the six test counts.
- For each model and dataset, the score in percentage points is 100 times the square root of the mean of the six squared differences between predicted probability and simulated success count divided by 350. Lower RMSE wins. Absolute score differences at most 1e-8 pp count as ties. Ties and unusable results remain in the denominator of 32. Neither fitting nor selection used held-out performance.

## Convergence and limitations

All 128 fits returned usable estimates and all 128 six-order transfers succeeded. Of the 128 estimates, 127 reported convergence. The archived rule retained a finite BASE trust-region endpoint at its evaluation limit on **dataset 11**, generated by Markov. Markov won that row with 2.2642 pp RMSE versus 7.5505 pp for BASE. The row remains in the matrix.

| Procedure | Attempts | Did not converge | Recorded reason |
|---|---:|---:|---|
| BASE BOBYQA | 128 | 81 | Evaluation cap |
| BASE Nelder–Mead | 64 | 58 | Evaluation cap |
| BASE trust region | 93 | 3 | Evaluation cap |
| Markov Nelder–Mead | 5,632 | 18 | Evaluation cap |
| Markov L-BFGS-B | 18 | 1 | Abnormal termination |

These counts describe individual optimizer calls including refinement. The winning estimates come from the complete per-dataset selection rules. All attempts and stop codes are in [BASE_search.jsonl](results/BASE_search.jsonl) and [Markov_search.jsonl](results/Markov_search.jsonl). Convergence of a bounded optimizer does not guarantee a global optimum. With 32 replicates per vector, the intervals remain wide, especially for BASE.

## Reproduction

Use the repository layout and [pinned packages](../../requirements.txt) with CPython 3.12, Linux x86-64, a POSIX shell and g++ with C++17 support. The archived native build uses host CPU optimizations. Floating-point details and search paths may differ across platforms. Run from this directory. The following check verifies files, selections, all scores and intervals without simulating data, refitting or propagating any model.

```sh
python -B validate.py results
```

For a full independent reproduction, the following commands recreate the same fixed design in a new directory. They refuse to overwrite the archived results. Search logs may arrive in different worker order, so compare estimates and scores by dataset ID. The freeze binds the actual file bytes within each run.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out="$(mktemp -d)/reproduction"
python generate.py "$out"
python train.py "$out" BASE
python train.py "$out" Markov
python freeze.py "$out"
python predict.py "$out"
python score.py "$out"
python validate.py "$out"
python figure.py "$out"
```
