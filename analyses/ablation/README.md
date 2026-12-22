# Hamiltonian ablation in the 41-state open-system model

Removing H leaves a strong single-pulse fit (RMSE 2.93935 pp). The model predicts equal accuracy for either order of each unequal pair. The largest measured difference was 1.11 × 10⁻¹⁴ pp. The model overpredicted the pooled observed accuracy in each of the six orders. This is a structural consequence of the proportional generator assumption and the absence of an intervening operation.

## Model and fit

The only structural change was H = 0. Coherence c is entered as 3.2, 6.4, etc. in percentage points. Time is in seconds. As before, amplitudes at j = 1,…,41 are proportional to exp(−((j−21)/20)²/4), the initial density is the normalized outer product, and the decision readout sums j = 22,…,41 plus half the mass at 21. Jumps outside the 41 states are omitted.

The two free effective parameters are m = αμ_M and d = ασ_M², with 0 ≤ m ≤ d. Rates in the effective generator are c(d+m)/2 in the increasing direction and c(d−m)/2 in the decreasing direction. Their fitted coefficients are 16.97442881677 and 10.09197520106 per second per percentage point of coherence. Scaling the two underlying classical parameters inversely with α leaves the dynamics invariant. No separate α is identified or required.

The diagonal populations form a closed subsystem when H = 0. For a jump J = |i⟩⟨j|, JρJ† adds ρⱼⱼ to the destination and −{J†J,ρ}/2 removes ρⱼⱼ at the source. Off-diagonal entries do not feed back into the populations. The fit therefore uses the exact 41 × 41 population exponential. A full 1,681-component sparse density calculation then reproduces all five single-pulse probabilities within 7 × 10⁻¹⁵.

Only the five nonzero digitized Fig. 2A means enter the archived model.py loss, 1,000 times summed Bernoulli KL divergence from observations to predictions with equal weights. No trial counts were assumed. The search used 32 scrambled Sobol starts and two-dimensional Nelder–Mead followed by a gradient refinement using Fréchet derivatives of the matrix exponential. All 32 runs agreed within 10⁻⁷ scaled loss. The raw fits are in single_search.json. Full-precision single-pulse parameters and diagnostics are in frozen_H0.json. Its checksum was saved before the ablation predictions and checked before and after propagation.

## Order test

If U and D are fixed up- and down-jump generators with the stated endpoints, then K_eff(c) = c K₀ with K₀ = ((d+m)U + (d−m)D)/2. This also holds for the full dissipative superoperator L(c) = c L₀, with unit jump generators replaced by Lindblad dissipators. Hence [L(c₁),L(c₂)] = c₁c₂[L₀,L₀] = 0. For two T = 0.120 s pulses with zero gap, exp(T L(c₂)) exp(T L(c₁)) = exp(T(c₁+c₂)L₀), invariant to exchange. This is an identity for the whole final state and any fixed readout.

The actual prediction evaluates each order separately, passing the full unmeasured complex density matrix directly into pulse 2. A separate dense population calculation checks both orders. The summed-coherence expression is checked only after ordered propagation. All generator commutator norms, trace errors, minimum eigenvalues, raw probabilities and residuals are in numerical_checks.json. No order effects were assigned by hand. The result is specific to these proportional generators and this protocol. Other classical models can show order dependence.

## Data and comparisons

Kiani, Churchland & Shadlen (2013), [Integration of Direction Cues Is Invariant to the Temporal Gap between Them](https://doi.org/10.1523/JNEUROSCI.2094-13.2013), Figs. 2A and 3. The Fig. 3 bars pool 0, 120, 360 and 1080 ms gaps. Model predictions use a zero gap. All comparisons with those bars are descriptive. Digitization limits the precision of the observed values.

The independent full model BASE and the exploratory C00327 vector and predictions are exact copies from Kiani_Frozen_Analysis.zip. Neither was refitted. C00327 was highlighted after seeing order data. Model comparisons using that choice require independent validation. The numerical fit and prediction errors are descriptive, with no hypothesis test. The additional parameter recovery study is outside this analysis.

The paired-bar figure appears in Kiani_H0_Comparison.png. The PDF contains the combined summary followed by separate three-panel comparisons with Kiani for H = 0, BASE and C00327. The corresponding tables are singles.csv, orders.csv, recency.csv and scores.csv. Single and double accuracy columns are percentages. Order effects are percentage points, weak then strong minus strong then weak. The single_points.csv file from the earlier project contains the original baseline and observation columns only.

## Reproduction

Run in a working copy on Linux with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and g++ 14. The archived model.py loads its original compiled solver, so build it before importing the loss. To check the saved estimates and regenerate all figures and tables, use these commands.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sh build.sh
sha256sum -c frozen_H0.sha256
python predict.py
python compare.py
python plot.py
```

To repeat the optimization, copy the source files and data to a new directory without the two frozen_H0 files. After building, run python fit_singles.py before the checksum and prediction steps. The fit script refuses to overwrite an existing frozen file. To verify the original comparator extraction from a separate copy of the preceding analysis archive, use python read_archive.py /path/to/Kiani_Frozen_Analysis.zip. Its extracted inputs are already present.
