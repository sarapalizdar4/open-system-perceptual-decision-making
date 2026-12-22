# Recovering four effective products in a five-parameter open system

This is a repeated-sampling study of binomial choices at five single-pulse coherences. All empirical double-pulse outcomes were excluded from fitting, selection and evaluation. The targets for the transfer analysis are only the generating models’ probabilities. The study does not fit the authors’ own experiments. Read Kiani_Recovery.pdf first.

## Model and identifiability

For physical parameters (μQ, DQ, μM, DM, α), DQ and DM already denote σ². Define Qμ = (1−α)μQ, QD = (1−α)DQ, Mμ = αμM and MD = αDM. The only parameter combinations entering the master equation are these four. Qμ, Mμ and MD are per second per percentage point of coherence. QD is per second. Products determine every evolution. Varying α in (0,1) and dividing each effective product by its new weight preserves the generator exactly. The raw parameter vector remains part of the simulator. The starting representative α is randomized for each run, but α is not an estimand. Its estimated value is not interpreted.

The integrated coordinates in the search records are (b,h,v,u) = (0.120 Qμ, 0.120 QD, 0.060 Mμ, 0.060 MD). For c in percentage-point units, the Hamiltonian after mixing has diagonal Qμ c j/41 and neighbors QD. The effective jump rates are c(MD ± Mμ)/2 with invalid endpoint jumps omitted. States are indexed 1 to 41. Initial amplitudes are proportional to exp(−((j−21)/20)²/4), so the probability is a sampled truncated unit-scale normal. The initial density matrix is the pure outer product. The readout sums mass above 21 with half the neutral mass. Every pulse lasts 120 ms.

A central difference of step 10⁻⁵ in each log physical coordinate checks the null direction. A change of log α by one unit has compensating log-coordinate tangent (α/(1−α), α/(1−α), −1, −1, 1). The four rate columns with α held at its representative value give the local log-product Jacobian. Numerical full rank at four selected points does not ensure uniqueness elsewhere. The previous generator conventions follow Kvam et al. (2015), doi:10.1073/pnas.1500688112, and Kvam et al. (2021), doi:10.1038/s41598-021-87659-0, with both classical rates depending on coherence as specified in this model.

## Generator design, counts and simulation

The four fixed targets are BASE, historical C00327, LOW and HIGH. The first two were explicitly requested. The second was selected exploratorily in historical work. LOW and HIGH are contrasting, single-only parameter draws with original five-mean RMSE ≤ 3.35 pp and 1,000 × summed KL ≤ 22. Among archived Sobol points satisfying (h < 5, u < 1.1, 1 < b < 20) or (b > 52, h > 32, u > 2.65), respectively, the lowest single-only loss was used. All generators are within 0.25 pp of the historical BASE RMSE. The four targets do not constitute a random population of true parameters.

Kiani, Churchland & Shadlen (2013), Journal of Neuroscience 33, p. 16484, https://doi.org/10.1523/JNEUROSCI.2094-13.2013, report five participants with 2,400–3,300 trials each across 42 types. The five individual nonzero single-pulse denominators could not be verified. Equal allocation would suggest 286–393 pooled trials per type. Both n = 350 and n = 3,500 per level are hypothetical scenarios. There are 64 independent repeats per vector per n. A replicate has five independent binomial counts with probability p(c) determined by the true 41-state model. Counts are sufficient statistics for independent binary choices. No participant-level heterogeneity or additional lapses are assumed. All-correct observations are retained. The PCG64 seed is a vector [954082, n, generator index, replicate index].

## Estimation protocol

The objective is 2n times the summed Bernoulli KL divergence between the simulated proportions and the five predictions. Since n is constant within each dataset this is 2n/1,000 times the original scaled objective. The calculation uses stable xlogy terms, so that a zero count contributes zero. No regularization or probability pseudocounts are added. The reported objective is deviance relative to a saturated five-probability model.

The archived broad survey provides a computational bank of 57,342 single-only vectors, with the two LOW and HIGH generating records withheld. No empirical score threshold is applied to this optimizing bank. Entries with invalid probabilities are skipped. Three disjoint, independently randomized subsets for each dataset supply one leading single-likelihood seed apiece. The first two seeds are refined using NLopt BOBYQA (86 calls each), the third using SciPy Nelder–Mead (118 calls). The starts are distinct. Within each start the four search coordinates are log b, log h, log v, log(u/v). The classical ratio enforces nonnegative jump rates. Original upper computational guards remain b ≤ 80, h ≤ 240, v ≤ 5, u ≤ 25. Log-coordinate working floors are 10⁻⁸ for b, h and 10⁻⁹ for v, u. The polishing step allows the zero-drift boundary. Guard hits strongly affect recovery, especially Qμ. Treat rate errors as conditional on this search region.

SciPy trust-region least squares refines the leading point using signed square-root binomial deviances in log b, log h, v/u and log u, with at most 20 function evaluations excluding Jacobian differences. A separate basin within 0.5 deviance and more than 0.5 maximum log-product distance is also polished when present, for up to 14 evaluations. If no convergence is reported within 0.01 deviance of the best point, a local BOBYQA restart receives up to 75 further calls. The winner minimizes the original loss, preferring reported convergence within 10⁻⁸ deviance ties. Every fit is retained even with warnings.

The search uses a larger Taylor step and 2 × 10⁻¹³ stopping tolerance to accelerate the identical generator action. The original implementation with 2 × 10⁻¹⁶ tolerance re-evaluates each endpoint before ranking. Four noise-free controls use exact generating probabilities at scale n = 3,500 with identical solvers and no generating-vector starts. No truth, constrained fits, empirical double data or cross-replicate endpoints enter final selection. The complete JSON list was written, checksummed and made read-only before new sequence predictions. The checks are in frozen.sha256.

## Confidence sets and optimization diagnostics

Marginal profile-likelihood coverage is assessed at each known generating product. For fixed product t the approximate nominal 95% LR set is {t : min over nuisance products D(t) − D_best ≤ 3.841459}. It can be disconnected. Checking membership at the true product is sufficient for empirical coverage, so we do not claim exact endpoints for all 2,048 sets. The joint four-product comparison uses 9.487729. These chi-square reference values are nominal in this weakly identified, bounded problem.

A feasible nuisance combination with sufficiently small deviance certifies inclusion relative to the frozen denominator. The generating point and, when needed, the fitted vector with the product reset to truth and the classical ratio made feasible, are tried before optimization. A deviance ≤ 3.841459 certifies inclusion even relative to a perfect fit. For harder cases, up to two constrained BOBYQA starts with 77 calls and one Nelder–Mead check with 125 calls reoptimize the other three products. The search stops when the available feasible point is at least 0.2 inside the LR cutoff. Apparent exclusions remain approximate. Supplementary checks for unresolved exclusions are described in the file guide. The stored upper bound is the smallest evaluated conditional deviance. The code flags exclusions without a converged conditional solution within 0.01 deviance. The truth is used only for simulation and diagnostic assessment after selection. The expected profiles have no influence on the main simulated fits.

Representative full curves use replicate index 0 from each of the eight cells. For each of four products, the remaining three are reoptimized at 13 or 14 fixed values, including the true product, from two starts with at most 68 evaluations per start. The expected profiles use exact probabilities with n = 3,500. Their LR costs scale linearly with n, so division by ten gives n = 350. In the expected profiles the best known deviance is zero. Actual profiles use the frozen estimate as denominator. A negative change in a simulated profile is retained as evidence that the unconstrained search missed a better feasible point. Minima can be underestimated in quality by local fits. Expected profiles are used to diagnose practical identifiability independently of the noise in any dataset.

An explicit audit compares frozen deviances with all single-only endpoints, known generating points and simulated profile probes for that dataset. A gap > 0.01 demonstrates a search miss. This is a lower bound on failure frequency because a better point could exist unseen. The strict sensitivity subset additionally requires at least one solver convergence within 0.01 of the retained best and a difference ≤ 0.1 in the first two methods' best deviances. Cases outside this subset are not automatically failures. The screen does not replace the primary distribution across all fits. A guard hit includes b ≥ 79.99, h ≥ 239.99, v ≥ 4.999 or u ≥ 24.999. The separate flags include v/u within 0.0001 of either boundary and b, h or u below 0.001. An effective coefficient close to zero is never reset as an ablation.

## Long-run independent optimizer check

The strict 118-call Nelder–Mead budget gave only 24 successful stops in 512 initial checks. As an additional diagnostic after freezing, the same independent initial simplex was run for up to 900 calls in replicates 0–7 in every cell, 64 datasets altogether, and the four noise-free controls. The indices were chosen to give equal allocation across all cells and did not depend on any pulse-order result. The results are in extended_nm.jsonl and extended_check.csv. The longer runs do not replace the original estimator. The feasible endpoints join the audit pool to improve detection of search misses. The miss_before_extension field and the final demonstrable_miss field distinguish the two audits. The agreement criterion for the screened subset uses the original optimizers to treat all datasets consistently.

## Frozen transfer and repeat-sample uncertainty

The entire complex density matrix evolves under each of two consecutive unequal 120 ms pulses with zero gap, without measurement or reset at the pulse boundary. The primary outcome is calculated independently for each generator and frozen fit. Separate predictions for the stored optimizer endpoints are diagnostic only. A 1,681 × 1,681 sparse matrix-exponential implementation checks the four truths and the first retained estimate in each cell. No data from Kiani’s double-pulse figure are required.

The three pairs are 3.2/6.4, 3.2/12.8 and 6.4/12.8 percent. WS denotes weak then strong and SW strong then weak. R1, R2 and R3 equal 100 × (P_WS − P_SW), in percentage points. All prediction targets are the known generating models. The 2.5th–97.5th percentiles are pointwise empirical sampling ranges across independent single-pulse datasets. They are neither new binomial observation intervals nor individual-dataset confidence intervals. With 64 replicates per cell, tail quantiles depend on very few cases. The parameter intervals are evaluated by Monte Carlo coverage, independently of these prediction ranges. Recovery is conditional on the generating model, design, finite search budget and rate guards.

## File guide

* generators.json, truths.csv and datasets.json contain the generating vectors, numerical rank and invariance checks, predictions and simulated sufficient statistics. Physical values in the output are representatives of the same four-product families.
* bank.npz contains only integrated rates and single probabilities from the wide discovery design. It excludes the LOW and HIGH generating records and contains no double outcomes.
* multistart.jsonl, polished.jsonl, controls.jsonl and noiseless.csv record optimizer diagnostics. Status codes follow NLopt for B, SciPy minimize for NM and SciPy least_squares for TRF. Always use each record’s ok flag to interpret successful termination.
* frozen.json stores 512 winners. predictions.csv stores fractions for each pulse order and percentage points for contrasts. Numeric IDs are frozen fits. The four named rows are generating vectors. Other rows are controls and endpoint checks.
* replicates.csv uses percentages for WS/SW and points for R1–R3. Columns prefixed p_ are single-pulse fractions. Coefficient truth columns carry the true_ prefix. Rates, errors, limiting conditions and audit flags appear together on each row.
* rates.csv reports bias, RMSE, estimation spread, coverage counts, Wilson Monte Carlo intervals and numerical audit flags. Its pooled true-versus-estimated Pearson r is over repeated samples from four fixed vectors. Monte Carlo standard errors use the sample variance of errors or the delta method for RMSE. The pooled summaries weight each simulated dataset equally.
* correlations.csv reports within-generator Pearson and Spearman coefficients among estimated products. Pooled coefficients use estimates centered within each generator. diagnostics.csv tallies solver agreement and failure. uncertainty.csv includes repeat-fit ranges and bias for all nine predictions by cell. Subset all is primary and screened is a sensitivity analysis.
* coverage.jsonl contains individual confidence-set tests and witnesses. Eleven initial apparent exclusions lacked a solver convergence within 0.01 deviance of the best constrained value. For each of these, exclusion_audit.jsonl adds up to 290 Nelder–Mead and 170 BOBYQA evaluations. The tables include these supplementary checks. No estimate was reselected. expected_profiles.jsonl and sim_profiles.jsonl contain both nuisance optimizer records. likelihood_profiles.csv gives each numerical profile point, including signed changes and convergence flags. sparse_checks.json contains independent numerical validation.

## Reproduction

The tested Linux environment uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0, NLopt 2.11.0, pandas 2.2.3, matplotlib 3.10.8, ReportLab and g++ 14. Set DEJAVU_DIR if your DejaVu Sans font files are installed outside /usr/share/fonts/truetype/dejavu. The source compiled with the vector-width preference on an x86-64 CPU. Remove that compiler preference if required by a different architecture.

To verify the freeze and rebuild the summary from the included records, use the commands below from the extracted directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c frozen.sha256
python distinguish.py
python analyze.py
python quality.py
python figures.py
python report.py
```

For a fresh estimation run, copy all Python scripts, build.sh, single.cpp, generators.json and bank.npz into an empty working directory. Inputs with reserved output names are intentionally protected. Use the same thread settings, then run these commands.

```sh
sh build.sh
python fast_build.py
python simulate.py
python fit.py
python polish.py
python controls.py
python freeze.py
python make_sequence.py
python transfer.py
python validate.py
python uncertainty.py
python refine_exclusions.py
python extended_nm.py
python profiles.py expected 8
python profiles.py sim 8
python distinguish.py
python analyze.py
python quality.py
python figures.py
python report.py
```

Floating-point or solver changes can alter which optimum wins on flat likelihood surfaces. To repeat only prediction, run make_sequence.py, transfer.py and validate.py on a working copy with the original frozen files. To independently reextract the bank and verify the symmetry directly from the prior archive, run python setup_study.py /path/to/Kiani_Frozen_Analysis.zip after building the archived solver in a fresh directory. It only opens source code and pre-transfer single-pulse files.
