# Open-system perceptual decision making

**Private research archive · 41 states · 120 ms per pulse**

How much can five single-pulse accuracies tell us about the order of two unequal pulses? The full model can produce a recency effect. Its magnitude is poorly constrained by these five observations. Removing the Hamiltonian makes the revised generators proportional across coherences and removes the order effect in this protocol.

[Model equations](docs/Model_reference.md) · [Data and seeds](docs/Provenance.md) · [Reproduction](docs/Reproduction.md) · [Change history](CHANGELOG.md)

## Read the results in this order

| Stage | What was estimated or selected | Original result |
|---|---|---|
| 1. [Single-pulse estimation](analyses/single/README.md) | Five physical parameters on five equally weighted, digitized Fig. 2A means. The independent solution is BASE. | [Fit and residuals](analyses/single/Kiani_41state_120ms.pdf) · [Parameters](analyses/single/parameters.csv) |
| 2. [Independent transfer](analyses/double/README.md) | The exact BASE vector predicted six ordered, zero-gap conditions. The entire density matrix continues into the second pulse. | [Predictions](analyses/double/ordered_accuracy.csv) · [Figure](analyses/double/Kiani_Double_Pulse_0ms.pdf) |
| 3. [Exploratory comparison](analyses/exploration/methods.md) | 36,394 single-pulse candidates including BASE were frozen before prediction. Inspection of double-pulse outcomes informed subsequent highlighting and ranking. | [Trade-off](analyses/exploration/Kiani_Tradeoff.pdf) · [Audited examples](analyses/exploration/comparisons.csv) · [Offline explorer](analyses/exploration/Kiani_Explorer.html) |
| 4. [Hamiltonian ablation](analyses/ablation/README.md) | Set H to zero, refit two effective classical rates using singles, freeze and propagate both orders independently. | [Comparison](analyses/ablation/Kiani_H0_Comparison.pdf) · [Checks](analyses/ablation/numerical_checks.json) |
| 5. [Parameter recovery](analyses/recovery/README.md) | Four known generating vectors, two hypothetical trial counts, 64 replicates per cell. All 512 estimates retained. | [17-page study](analyses/recovery/Kiani_Recovery.pdf) · [Rates](analyses/recovery/rates.csv) · [Prediction uncertainty](analyses/recovery/uncertainty.csv) |

## Controlled comparison added after the original archive

[Single order-sensitive Markov comparator](studies/2026-12-22_central-relaxation/README.md) · [Paired-order figures](studies/2026-12-22_central-relaxation/results/Kiani_Markov_Comparison.pdf) · [Frozen estimate](studies/2026-12-22_central-relaxation/results/frozen.json)

A coherence-independent return toward the center allows classical order effects. On all six ordered accuracies, BASE scored 4.37 pp RMSE and the new classical fit scored 11.15 pp against Kiani’s gap-pooled means. Both missed primacy in the weakest pair. The classical estimate was on the zero reverse evidence rate boundary. C00327 remains exploratory. Use the study’s own replay instructions to regenerate these results separately from the five original snapshots.

## Bounded predictive model recovery

[Design, results and replay](studies/2026-12-22_predictive-recovery/README.md) · [Summary figure](studies/2026-12-22_predictive-recovery/results/Kiani_Predictive_Recovery.png) · [Paired RMSE scores](studies/2026-12-22_predictive-recovery/results/scores.csv)

With 350 assumed trials per condition and zero gap throughout, six held-out orders recovered BASE on 19 of 32 synthetic datasets and Markov on 30 of 32. Recovery was asymmetric at the two original fitted vectors. All 64 datasets remained in the comparison.

## What was independently predicted?

The recency contrast is weak → strong accuracy minus strong → weak accuracy, in percentage points. Single RMSE is in percentage points. Model predictions use a zero gap. The observed comparison bars pool **0, 120, 360 and 1,080 ms gaps** and subjects.

| Source | Status | Single RMSE | 3.2 / 6.4 | 3.2 / 12.8 | 6.4 / 12.8 |
|---|---|---:|---:|---:|---:|
| Kiani et al., Fig. 3 | Digitized pooled observations | — | −2.66 | +5.07 | +2.79 |
| BASE | Independent full-model transfer | 2.912 | +5.52 | +12.33 | +4.34 |
| C00327 | Exploratory, selected after seeing the doubles | 2.930 | +2.30 | +5.07 | +1.46 |
| H = 0 | Separate single-only refit and frozen transfer | 2.939 | 0.00 | 0.00 | 0.00 |

[Exact contrasts](analyses/ablation/recency.csv) · [All six orders](analyses/ablation/orders.csv) · [Descriptive fit metrics](analyses/ablation/scores.csv)

**C00327 is a post hoc illustration.** Its 3.2% / 12.8% recency rounds to the observed +5.07 pp. It misses the negative first contrast. C31194 was the primary ranked near miss under the exploratory rules. No sampled candidate satisfied all four pattern conditions and the 5 pp order-error limit. Results selected with the observed order effects require independent validation.

![Single-pulse and ordered-pulse comparison, including the Hamiltonian ablation](analyses/ablation/Kiani_H0_Comparison.png)

## Recovery and limitations

Only four effective rate products enter the generator. Rescaling the rates can compensate exactly for a change in the mixing coefficient. The five physical parameters are retained in the simulator. The project makes no individual recovery claim for α.

For C00327, the generating middle-pair effect is +5.0664 pp. Median recovered effects were +13.70 and +11.06 pp at 350 and 3,500 choices per coherence. These trial counts are scenarios. The numerical audit demonstrated at least four search misses among 512 synthetic fits. The primary analysis retained them. See the [failure diagnostics](analyses/recovery/diagnostics.csv), [extended independent optimizer check](analyses/recovery/extended_check.csv) and [likelihood profiles](analyses/recovery/likelihood_profiles.csv).

![Recency uncertainty following simulated single-pulse fits](analyses/recovery/Kiani_Recency_Uncertainty.png)

## Verify a checkout

Use CPython 3.12. The fast checks require NumPy. Full reproduction also requires the pinned packages, GNU C++ and Node.js described in [Reproduction](docs/Reproduction.md).

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make check
make replay
make full
```

All replays work in isolated directories. The original snapshots stay unchanged. Download the HTML explorer and open it locally to interact with the candidate table. It needs no server.

## Scope and stewardship

The archive contains digitized published aggregates, model outputs and synthetic counts. It excludes raw participant records, private manuscripts, the source papers and credentials. See [Provenance](docs/Provenance.md) for precise extraction details and limitations. The [contribution rules](AGENTS.md) require future completed analyses to be documented, tested and committed separately. Keep this repository private.
