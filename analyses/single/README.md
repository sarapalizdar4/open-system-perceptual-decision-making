# Kiani single-pulse analysis

The model starts from the same pure state on every evaluation. Its inputs are five observed nonzero means and one physical pulse length of 0.120 seconds. All output probabilities are for one pulse. The figure, fit records and verification use this same convention.

## Data

Kiani, Churchland & Shadlen (2013), Fig. 2A, DOI 10.1523/JNEUROSCI.2094-13.2013. The five 3.2, 6.4, 12.8, 25.6 and 51.2% markers have y coordinates 388.5, 387, 240.5, 166.5 and 113 pixels in the embedded figure in the project PDF. The y coordinates at 50% and 100% are 453 and 111.5. This gives a resolution of about 0.146 percentage points per pixel. The code stores all five coordinates. Full digits in the CSV allow exact computations without implying greater empirical precision.

The five means are equally weighted. No raw denominators are assumed. No points from a smooth psychometric curve, intermediate coherence levels or zeros are fit. The line in the plot is obtained by evaluating the fitted single-pulse model for visualization after selection.

## Specification

Kvam et al. (2015), PNAS 112, 10645–10650, Eqs. 1–9, DOI 10.1073/pnas.1500688112, supplies the drift and diffusion conventions. The generator and endpoint structure use Kvam et al. (2021), Scientific Reports 11, 8169, Eq. 2 and pp. 12–13, DOI 10.1038/s41598-021-87659-0. The proposed change scales the classical diffusion contribution with coherence. The project uses a fixed 41-state grid.

- States j = 1,…,41 have x_j = (j − 21)/20. The fixed Gaussian scale is 1 on [−1,1]. Probability p_j is proportional to exp(−x_j²/2). The amplitude is sqrt(p_j), so rho(0) = psi psi†. This gives exactly 0.5 expected accuracy before any stimulus.
- Coherence c is a positive number in percentage points. H_jj = mu_Q c j/41 and H_{j±1,j} = D_Q. D_Q and D_M denote sigma_Q² and sigma_M² themselves. No additional multiplier or squaring is applied.
- The allowed unit jumps |i><j| have rates k± = c(D_M ± mu_M)/2. Each end has only its inward jump. The classical generator's diagonal equals minus the sum of rates out of the corresponding state. Only allowed directed jump rates enter the Lindblad sum.
- The generator is −i(1−alpha)[H,rho] + alpha times the sum of rate-weighted Lindblad dissipators. Evolution uses exp(0.120 G). In single.cpp the 0.120 seconds are absorbed into the integrator inputs, once each. The four integrated coefficients in the search logs are 0.120 times the physical effective rates with a factor of one half on the two classical terms.
- Choice probability is the total mass above j = 21 plus half the mass at j = 21. Neither the initial state, nor the endpoint behavior, nor the readout contains a fitted parameter.

## Estimation

The five optimization coordinates are log(mu_Q), log(D_Q), log(D_M), mu_M/D_M and alpha. The first three give positive rates. For evidence oriented toward the correct response, mu_M/D_M lies in [0,1] and alpha lies in [0,1]. The upper limit on the ratio keeps the downward rate nonnegative. Every initial simplex has full rank five, and alpha is a free coordinate. The start constructor spans multiple scales and mixture values, then the optimizer varies the five coordinates independently. The forward solver receives all five physical values.

The loss is 1,000 times the sum of Bernoulli KL divergences from the observed means to their fitted probabilities. Its minimizer is the equal-weight Bernoulli cross-entropy minimizer. The factor 1,000 provides numeric scaling only. No trial counts or statistical test are inferred. RMSE and MAE are expressed in percentage points. Descriptive R² is 1 − SSE/SST.

The search includes 64 five-dimensional Sobol starts and 24 further starts from a broader 2,048-point screen. The latter include candidates with weak dissipation, high quantum rates and the lowest remaining objectives. Each uses adaptive Nelder–Mead. Budget-limited searches receive a five-variable L-BFGS-B refinement. Search guards in optimize.py avoid extreme numerical stiffness. The reported solution lies strictly inside those limits. No proof of a global minimum is implied.

Scores within 1e−7 of the lowest scaled score are treated as tied, corresponding to 1e−10 in summed KL. Among converged ties we use the first by stage, then start number. The mixture value does not enter selection. All starts and endpoints are retained. The selected vector is one member of a continuous family.

## Non-identifiability and validation

The generator contains only (1−alpha)mu_Q, (1−alpha)D_Q, alpha mu_M and alpha D_M. Replacing alpha by a value b strictly between 0 and 1 while multiplying both quantum coefficients by (1−alpha)/(1−b) and both classical coefficients by alpha/b keeps G identical. The initial density matrix and readout are fixed. The same probabilities follow exactly at all five strengths. The observed spread of alpha among tied runs is a numerical diagnostic, not an uncertainty interval. The results include an analytic rescaling check at five distinct weights and a finite-difference Jacobian in log-rate, logit-alpha coordinates.

The fast Taylor integrator is checked against an independently constructed sparse 1,681 × 1,681 Lindblad generator with all 80 allowed directed jumps. The reference reports trace and Hermiticity errors, smallest eigenvalue, and maximum probability discrepancy. The reference.py file has no dependency on the C++ solver and accepts unrounded probabilities for validation.

## Files and reproduction

Single-point targets and fitted percentages are in single_points.csv. The raw optimizer vector and its effective products are in parameters.csv. See summary.json for the selected run, fit scores and diagnostics. The figure is supplied as a vector PDF and a PNG. The 241 evaluations in curve.csv are for displaying the fitted single-pulse curve only.

The tested environment uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and g++ 14 on Linux. For x86 machines without AVX512 the compiler can select the available instruction set. Remove the vector-width preference on other architectures. Run these commands in the directory containing this file.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sh build.sh
python summarize.py
python plot.py
```

This verifies the archived search results and rebuilds the figure. For a fresh optimization in a separate copy of the directory, run the commands below after building the solver. Floating-point variation may change the representative vector along the equivalent family.

```sh
python optimize.py
python screen.py
python extra.py
python refine.py
python summarize.py
python plot.py
```

Optional data verification uses PyMuPDF and Pillow. Supply the original project edition of the published paper to `python markers.py Kiani_2013.pdf`. The paper is not included.
