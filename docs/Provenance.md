# Data provenance and frozen parameters

The five original project archives are listed with their exact SHA-256 digests in [archive_sources.tsv](archive_sources.tsv). Their contents are extracted into five study folders, with the original enclosing ZIP directory removed. All 168 original members and the separately generated HTML explorer are covered by [snapshot.sha256](snapshot.sha256). Repeated source files allow each stage to run with its original solver. The copies are intentional.

## Data boundary

[Kiani, Churchland & Shadlen (2013)](https://doi.org/10.1523/JNEUROSCI.2094-13.2013), *Integration of Direction Cues Is Invariant to the Temporal Gap between Them*, is the source of the aggregate measurements. The original paper and the embedded figure images are excluded.

| Data | Source and transformation | Permitted role in this analysis |
|---|---|---|
| [Single-pulse points](../analyses/single/single_points.csv) | Fig. 2A markers at 3.2, 6.4, 12.8, 25.6 and 51.2 percent. Pixel centers 388.5, 387, 240.5, 166.5 and 113. Accuracy (%) = 50 + 50 × (453 − y) / (453 − 111.5). | Equal-weight single-pulse estimation. The curve in the graph is a model evaluation. |
| [Order means](../analyses/double/kiani_fig3.csv) | Fig. 3, p. 16486. Accuracy (%) = 50 + 40 × (792.5 − y) / (792.5 − 11.5). Six bar heights pool subjects and all four gaps. | Descriptive checks after the independent prediction, plus the explicitly exploratory comparison. |
| [Simulated counts](../analyses/recovery/datasets.json) | Five independent binomial counts per replicate. Each of four fixed generators has 64 replicates at each of two sample sizes. | Recovery of effective products, followed by prediction against the known generating model. |

The marker scales are approximately 0.146 and 0.051 percentage points per pixel respectively. Retaining full precision makes the calculations repeatable. It does not confer raw-trial measurement precision. The five nonzero counts could not be verified individually. The published overall design of five participants and 2,400–3,300 trials each over 42 trial types motivates a hypothetical n = 350 per condition. A second scenario uses n = 3,500. Both assume homogeneous observers. No individual choice records were used.

Optional digitization scripts are [markers.py](../analyses/single/markers.py) and [observations.py](../analyses/double/observations.py). They require a separately obtained matching edition of the published paper. The arrays used in the original estimators are in [model.py](../analyses/single/model.py). All replays work without the paper.

## Exact vectors

The order is μQ, σQ², μM, σM², α. Coherence is in percentage points, time in seconds. Use the machine-readable files as the source for calculations.

| Parameter | BASE | C00327 |
|---|---:|---:|
| μQ | 533.3059584602619 | 150.34669657076523 |
| σQ² | 537.0182402652702 | 847.8462926038992 |
| μM | 14.604443011826564 | 9.27912023217772 |
| σM² | 60.212203978450475 | 41.78194301529944 |
| α | 0.5183796422476019 | 0.7901912588998676 |

- [Original fit](../analyses/single/summary.json) contains the unrounded selected run and diagnostics. [Comparator extract](../analyses/ablation/archived_full_models.json) contains both full vectors and their six ordered probabilities. [All 36,394 candidates](../analyses/exploration/frozen.json) are protected by a [manifest](../analyses/exploration/manifest.json) that also identifies the comparison rules.
- The [H = 0 fit](../analyses/ablation/frozen_H0.json) estimates αμM = 6.8824536157084095 and ασM² = 27.066404017831548. There is no unique separate α.
- [Recovery generators](../analyses/recovery/generators.json) and [truths.csv](../analyses/recovery/truths.csv) contain BASE, C00327, LOW and HIGH. The [frozen fits](../analyses/recovery/frozen.json) precede sequence transfer. LOW and HIGH were selected in contrasting regions using single-pulse criteria only. C00327 remains an exploratory historical choice even when used as a simulation truth.

## Randomness

| Stage | Generator and seeds |
|---|---|
| Original fit | Scrambled Sobol 61037 for 64 starts and 12041 for 2,048 screening points. A further 24 starts came from the screen. |
| Single-only refits | Scrambled Sobol 40937 for 32 starts, plus the exact BASE start. |
| Exploration | Sobol 15473 + k for six strata k = 0…5, and 21771 + i for neighborhoods of 33 endpoints i = 0…32. |
| Ablation | Scrambled Sobol 1337 for 32 starts. |
| Synthetic counts | NumPy default_rng with [954082, n, generator index, replicate]. Indices 0…3 map to BASE, C00327, LOW, HIGH. Replicate indices are 0…63. |
| Recovery starts | default_rng([21937, dataset ID]). Three disjoint portions of the single-pulse search bank supply starting points. The four noise-free controls use IDs 2000…2003. |
| Plot jitter | default_rng(8149). This affects display only. |

The exploratory labels are bound to this frozen list. Changing the search hardware or solver can change a candidate's numeric ID. Never reuse the C00327 label for a new fit based solely on a row number.
