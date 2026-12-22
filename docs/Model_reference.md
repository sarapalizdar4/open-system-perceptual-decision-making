# The 41-state open-system model

The archived computation uses five physical parameters in the order $\theta=(\mu_Q,D_Q,\mu_M,D_M,\alpha)$, where $D_Q=\sigma_Q^2$ and $D_M=\sigma_M^2$. Both diffusion entries already equal the coefficients used in the generator. Squaring either input again changes the model.

## Source conventions and project choices

- [Kvam et al. (2015), equations 1–9](https://doi.org/10.1073/pnas.1500688112) provide the classical and quantum drift and diffusion conventions.
- [Kvam et al. (2021), equation 2 and pp. 12–13](https://doi.org/10.1038/s41598-021-87659-0) provide the open-system formulation, mixing convention and endpoint treatment.
- The project fixes 41 states, the initial distribution and the choice readout below. Its revised classical generator scales **both** directed rates with stimulus coherence. In particular, classical diffusion scales with coherence.
- [Kiani, Churchland & Shadlen (2013)](https://doi.org/10.1523/JNEUROSCI.2094-13.2013) supply the psychometric and ordered-pulse comparison points. Coherence $c$ is measured in percentage points, so 3.2% enters the code as 3.2. Each physical pulse lasts $T=0.120$ seconds.

## Initial state and readout

For state indices $j=1,\ldots,41$, define

$$
x_j=\frac{j-21}{20},\qquad
\psi_j=\frac{\exp(-x_j^2/4)}{\sqrt{\sum_{k=1}^{41}\exp(-x_k^2/2)}},
\qquad \rho_0=\psi\psi^\dagger.
$$

The initial probabilities sample a unit-scale Gaussian on $[-1,1]$ and are renormalized on this finite grid. The scale refers to the Gaussian before truncation. Taking the square roots as amplitudes gives a pure state with off-diagonal entries. Evidence is oriented so that larger state indices favor a correct response. The half-neutral readout is

$$
P(\rho)=\tfrac12\rho_{21,21}+\sum_{j=22}^{41}\rho_{jj}.
$$

Symmetry gives $P(\rho_0)=0.5$. The half weight belongs to the readout.

## Generator

The real symmetric Hamiltonian is tridiagonal. Its only nonzero entries can occur at

$$
H_{jj}(c)=\mu_Q c\frac{j}{41},\qquad
H_{j+1,j}(c)=H_{j,j+1}(c)=D_Q\quad(1\leq j<41).
$$

For $s\in\{-1,+1\}$, let $J_{js}=|j+s\rangle\langle j|$ only when $1\leq j+s\leq 41$. The rate for that directed transition is

$$
k_s(c)=\frac{c}{2}(D_M+s\mu_M).
$$

The fitting convention $0\leq\mu_M\leq D_M$ ensures nonnegative rates. In the column convention $K_{j+s,j}=k_s(c)$ and $K_{jj}=-\sum_{s\,\mathrm{allowed}}k_s(c)$. Endpoints have only an inward jump. The 80 directed jumps enter the master equation, with the loss represented once by the anticommutator.

$$
\mathcal L_c(\rho)=-i(1-\alpha)[H(c),\rho]
+\alpha\sum_{(j,s)\,\mathrm{allowed}} k_s(c)
\left(J_{js}\rho J_{js}^\dagger-\tfrac12\{J_{js}^\dagger J_{js},\rho\}\right).
$$

Here $0\leq\alpha\leq1$ weights the classical term. The units of $D_Q$ are inverse seconds. The units of $\mu_Q$, $\mu_M$ and $D_M$ are inverse seconds per percentage point of coherence.

## Estimation and transfer

The five fitted observations $y_i$ are the digitized fractions in Figure 2A for $c_i\in\{3.2,6.4,12.8,25.6,51.2\}$. Define $p_i=P(e^{T\mathcal L_{c_i}}\rho_0)$. The single-pulse estimator minimizes

$$
F=1000\sum_i\left[y_i\log\frac{y_i}{p_i}
+(1-y_i)\log\frac{1-y_i}{1-p_i}\right].
$$

The factor 1,000 is a numerical scale. Each coherence has equal weight. For simulated choices with equal count $n$ per level and $y_i$ equal to the simulated fraction correct, the binomial deviance is $2nF/1000$. Zero-count contributions use the continuous limit.

Each frozen two-pulse prediction uses

$$
p(a\to b)=P\left(e^{T\mathcal L_b}e^{T\mathcal L_a}\rho_0\right),
\qquad
R(w,s)=100\,[p(w\to s)-p(s\to w)],\quad w<s.
$$

The second pulse starts from the complete unmeasured state after the first. There is no intervening gap, projection or reset. Positive $R$ indicates recency in percentage points. Negative $R$ indicates primacy. Kiani's Figure 3 averages across 0, 120, 360 and 1,080 ms gaps, so comparison to that figure is descriptive.

[BASE](../analyses/single/summary.json) was selected using the five single-pulse means alone. [C00327](../analyses/exploration/methods.md) was highlighted after observing the double-pulse comparison. Its agreement with the 3.2% / 12.8% contrast is exploratory. The [recovery design](../analyses/recovery/generators.json) uses both as known generating vectors.

## Identifiability and solver coordinates

The generator depends on four products

$$
(q,h,m,d)=((1-\alpha)\mu_Q,(1-\alpha)D_Q,\alpha\mu_M,\alpha D_M).
$$

For any $0<a<1$, the five-vector $(q/(1-a),h/(1-a),m/a,d/a,a)$ reproduces the same generator at every coherence. All pulse sequences and readouts are invariant to this rescaling. No choice experiment using only this generator can distinguish these representatives. At the endpoints one component drops out entirely.

The original single-pulse fit varied all five parameters. Recovery evaluates the four effective products. The Jacobian of the five single-pulse probabilities with respect to the four log products has numerical rank four at the tested generating vectors. This local result permits broad likelihood profiles and gives no guarantee of global uniqueness.

The archived integrated coordinates are $(b,h_{\rm int},v,u)=(Tq,Th,Tm/2,Td/2)$. In [single.cpp](../analyses/single/single.cpp), the call to `run(U,V,B,H,tol)` uses $(U,V,B,H)=(cu,cv,cb/41,h_{\rm int})$. The Taylor action already includes the physical duration.

## Why the Hamiltonian ablation has zero order effect

At $H=0$ the populations form a closed 41-state chain. Every incoming term depends only on the source population. With fixed endpoints and both rates proportional to $c$, the population generator satisfies $K_{\rm eff}(c)=cK_0$ and the entire dissipative superoperator satisfies $\mathcal L_c=c\mathcal L_0$. Thus

$$
[\mathcal L_a,\mathcal L_b]=ab[\mathcal L_0,\mathcal L_0]=0,
\qquad
e^{T\mathcal L_b}e^{T\mathcal L_a}
=e^{T(a+b)\mathcal L_0}
=e^{T\mathcal L_a}e^{T\mathcal L_b}.
$$

The ablation refits only $m,d$ using single pulses. The order identity holds for any admissible values. It depends on proportional generators and the absence of an intervening operation. It does not extend to all classical models. The full model also contains a coherence-independent Hamiltonian coupling, so the proportionality argument no longer applies in general.

## Archived numerical checks

| Calculation | Independent check | Largest absolute discrepancy |
|---|---|---:|
| [Single-pulse BASE](../analyses/single/summary.json) | Taylor action against a sparse 1,681-dimensional matrix exponential | $3.58\times10^{-14}$ in probability |
| [Frozen double-pulse BASE](../analyses/double/numerical_checks.json) | Sparse propagation against DOP853 integration | $5.11\times10^{-15}$ in probability |
| [Ablation](../analyses/ablation/numerical_checks.json) | Independently propagated orders, checked against a dense population exponential | $1.11\times10^{-14}$ percentage points between orders |
| [Recovery](../analyses/recovery/sparse_checks.json) | Four generators and the first fit in each of eight cells against sparse propagation | $8.23\times10^{-14}$ single and $2.50\times10^{-14}$ double in probability |

The sparse reference stacks columns of the density matrix and checks trace preservation, Hermiticity and minimum eigenvalue. The discrepancies above describe numerical agreement. Estimation errors, coverage and optimizer failures are assessed separately in the [recovery study](../analyses/recovery/README.md).
