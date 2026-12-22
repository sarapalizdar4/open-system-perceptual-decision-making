# Zero-gap predictions with the frozen single-pulse fit

The only model inputs are from Kiani_41state_120ms_analysis.zip. Its summary.json, parameters.csv and reference.py are included unchanged. The full-precision parameter vector is loaded from selected_run.theta and tested for exact equality with both stored parameter tables. No estimate, initial state or model structure was updated.

Every sequence starts at the same pure 41-state density matrix. For j = 1,…,41 and x_j = (j−21)/20 the initial amplitudes are the square roots of normalized exp(−x_j²/2) probabilities. Each pulse uses coherence c in percentage points and physical seconds. The Hamiltonian has diagonal mu_Q c j/41 and neighboring entries sigma_Q². The classical rates are c(sigma_M² ± mu_M)/2 with only valid inward transitions at each end. The Hamiltonian commutator has weight 1−alpha and the dissipative term has weight alpha.

The six predictions use exp(0.120 G_second) exp(0.120 G_first) applied to the vectorized initial density matrix. The full state propagates across the pulse boundary without measurement, delay, projection or reset. Readout sums states 22–41 and half of state 21. The first-pulse check in predict.py is calculated separately after all six predictions. A second implementation uses DOP853 direct integration of the complex density matrix. Numerical checks are in numerical_checks.json.

The data source is Kiani, Churchland & Shadlen (2013), Journal of Neuroscience 33, Fig. 3, p. 16486, DOI 10.1523/JNEUROSCI.2094-13.2013. The order-specific bars pool subjects and all four interpulse intervals (0, 120, 360, 1080 ms). They are a descriptive comparison for the predictions at zero gap. The paper's six plotted means were digitized from the embedded image on PDF page 4. The y axis runs from 50% at pixel 792.5 to 90% at pixel 11.5. One pixel is about 0.051 percentage points. Values to two decimals allow order differences to be checked, with no claim of raw-trial precision. Digitized means and pixel positions are in kiani_fig3.csv. Only bar heights are shown.

WS means weak then strong and SW means strong then weak. The contrast is 100 × (P_WS − P_SW) in percentage points, calculated before rounding. ordered_accuracy.csv gives six rows and pair_comparison.csv gives three paired rows.

## Reproduction

Use Python 3.12 with NumPy, SciPy and Matplotlib. The observed data are already included. Run from this directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python compare.py
python plot.py
```

The optional command `python observations.py path/to/Kiani_2013.pdf` uses PyMuPDF and Pillow to recover the six bar heights from the same PDF edition before running compare.py. No fitting or ablation procedures are included.
