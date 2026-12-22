# A fixed classical comparator for 41-state pulse-order predictions

**The frozen full model has the lower six-order RMSE.** BASE scored 4.3682 percentage points and the central-relaxation Markov model scored 11.1527 pp. The 6.7845 pp difference is descriptive. Model predictions use a zero gap. The six [Kiani et al. (2013)](https://doi.org/10.1523/JNEUROSCI.2094-13.2013) Figure 3 means pool subjects and 0, 120, 360 and 1,080 ms gaps.

[Three-panel plots](results/Kiani_Markov_Comparison.pdf) · [Single-only protocol](PROTOCOL.md) · [Fit](results/frozen.json) · [All starts](results/search.json) · [Checks](results/validation.json)

## Fixed dynamics

For column probabilities, let U and D denote one-step upward and downward jump generators with forbidden outward jumps omitted. Define x = j − 21 for j = 1,…,41. With coherence c measured in percentage points,

$$
A = \tfrac12(d+m)U+\tfrac12(d-m)D,\qquad K(c)=cA,\qquad Q(c)=cA+\lambda R .
$$

For x ≠ 0, the off-diagonal entry of R at row j − sign(x), column j equals |x|, and its diagonal is −|x|. At x = 0 the entire column vanishes. The unit relaxation is fixed. It gives linear mean reversion since $R^\top x=-x$. The classical evidence coefficients satisfy $0\leq m\leq d$ and $\lambda\geq0$. Off-diagonal rates are nonnegative, the diagonal cancels total allowed exit rates, and every column sums to zero. The classical initial population equals the diagonal of the full model's original pure state, proportional to $\exp[-(x/20)^2/2]$. It sums to one. The readout vector r has entries 0 below center, 1/2 at center and 1 above. Each pulse lasts T = 0.120 s. For a first pulse a and second pulse b, accuracy is $r^\top e^{TQ(b)} e^{TQ(a)}p_0$. There is no intervening measurement, reset or delay.

For strong s and weak w,

$$
[Q(s),Q(w)]=\lambda(s-w)[A,R].
$$

For the symmetric initial distribution, write $p_k$ for its mass at offset k. Direct multiplication at the center gives $r^\top[A,R]p_0^{\rm vector}=m(p_0+p_1+p_2)/2$. Here the subscript 0 on the right denotes the central mass. Thus the leading term of the weak-first minus strong-first accuracy difference is $T^2\lambda(s-w)m(p_0+p_1+p_2)/2$. Noncommutation alone need not imply an observable difference. Both orders were calculated independently at the actual duration. For these three pairs the final population L1 distances are 0.2811, 0.7256 and 0.4379. [Numerical diagnostics](results/markov_prediction.json) include the commutator norms and probability-conservation checks.

## Single-only fit and identification

Five Fig. 2A marker means and the original effective classical starting coordinates were extracted from the single-pulse archive. All 88 original starts were used with the same per-start budgets, tolerances, equal weights and scaled Bernoulli KL objective. The new coordinate Tλ has the prespecified bounds [0,5]. The [protocol](PROTOCOL.md) gives the seed and tie rule. The fit reads only single_inputs.json. The two effective coefficients m and d absorb the classical weight. There is no separately identifiable α in this comparator.

| Parameter | Estimate | Units |
|---|---:|---|
| m | 2.904880308391957 | per second per percentage point |
| d | 2.904880308391957 | per second per percentage point |
| λ | 12.19855496987707 | per second |

The fitted reverse evidence rate is zero because m = d. Relaxation still drives downward jumps above the center. Tλ = 1.46383 is interior, corresponding to a mean-reversion time of 81.98 ms. Of 88 starts, 78 met the Nelder–Mead stopping criterion. All 10 remaining starts reported convergence after bounded refinement. There were 67 converged ties within 10⁻⁷ scaled loss. Their λ values range from 12.19821 to 12.19881 per second. These are optimizer ties, not confidence limits.

The single-pulse Jacobian in log rates has singular values 0.43170, 0.03805 and 0.001425, giving rank three and condition number about 303. This is a local sensitivity calculation, with only one-sided feasible changes at m = d. Repeated convergence supports a reproducible constrained fit. Five digitized means give limited assurance about separate rate precision or uniqueness. No double condition was used to address that limitation.

## Results

| Source | Scaled loss | Single RMSE (pp) | Single MAE (pp) | Single R² | Six-order RMSE (pp) |
|---|---:|---:|---:|---:|---:|
| Original BASE | 11.33783 | 2.91170 | 2.37369 | 0.96879 | 4.36818 |
| Markov | 11.51352 | 3.05524 | 2.30480 | 0.96564 | 11.15270 |

The following columns are accuracies in percent and weak-first minus strong-first recency in percentage points. WS denotes weak → strong. SW denotes strong → weak.

| Pair (%) | Kiani WS | Kiani SW | Kiani Δ | BASE WS | BASE SW | BASE Δ | Markov WS | Markov SW | Markov Δ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3.2 / 6.4 | 66.67 | 69.33 | −2.66 | 67.06 | 61.54 | +5.52 | 82.70 | 74.69 | +8.01 |
| 3.2 / 12.8 | 79.50 | 74.43 | +5.07 | 79.54 | 67.21 | +12.33 | 94.02 | 80.25 | +13.77 |
| 6.4 / 12.8 | 82.83 | 80.04 | +2.79 | 83.20 | 78.87 | +4.34 | 94.87 | 88.47 | +6.40 |

Contrasts and errors are calculated before rounding. See [singles](results/singles.csv), [ordered accuracies](results/orders.csv), [effects](results/recency.csv) and [metrics](results/metrics.csv). Both independent predictions put the best performance at 6.4 → 12.8 and the largest recency at 3.2 / 12.8. Both miss the sign of the first contrast. The classical alternative overpredicts accuracy in all six orders. This comparison shows that classical relaxation can generate recency and that BASE predicts these six mean accuracies more accurately. It does not establish a unique mechanism or a statistical preference over the class of classical models.

### Exploratory result kept separate

C00327 was highlighted after inspecting the empirical double-pulse outcomes in prior work. Its single RMSE is 2.93044 pp. Its descriptive double RMSE is 2.10993 pp. The contrasts are +2.30, +5.07 and +1.46 pp. This vector is excluded from the independent ranking. It appears on page 3 of the figure PDF.

## Reproduction and data lineage

The Git history records the single-only freeze at commit 801562b3fd3eaa77fd8d0b9af91c5e362a204960, before the comparison code and benchmark extract. The parent research snapshot is 353bdf51a03204fb7abe293ea59a3b07b78b8ce2. The individual order means had been seen in historical work. This is a controlled comparison with no changes based on the new predictions. It is not a prospective preregistration.

- prepare.py reads the original single summary table and start coordinates only. The included single_inputs.json records source checksums. The source markers, y-axis reference positions and transformations are embedded in prepare.py.
- fit.py records the bounded optimizer paths' starting and terminal values. The hashed estimate, protocol and sources are checked before and after each prediction. No RT, confidence or participant records are used.
- compare.py writes the six predictions before reading benchmarks.json. The latter preserves the original independent accuracy table, pooled order means and archived single probabilities for BASE and C00327, with source checksums. Running the extraction code requires the original repository. The replay uses the included extracts.
- validate.py independently reconstructs the same birth–death rates in a row convention and sums a Poisson mixture of stochastic matrix powers. Maximum discrepancy was 1.45 × 10⁻¹⁵ for singles or less and 1.00 × 10⁻¹⁵ for doubles or less, in probability units.

Use Python 3.12 and the packages pinned in requirements.txt. Run from this directory. The standard replay verifies and regenerates outputs in temporary storage without repeating the search.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python test_freeze.py
python replay.py
```

For direct replication from the original single inputs, copy PROTOCOL.md, fit.py, model.py, single_inputs.json, test_freeze.py, compare.py, benchmarks.json, validate.py and plot.py to an empty folder. Run the following in that folder with the same thread settings. The command that fits the model refuses to overwrite an existing output directory.

```sh
python fit.py results
python test_freeze.py
python compare.py results
python validate.py
python plot.py results
```
