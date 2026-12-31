# T38 · What can a stationary modular clock tell another observer?

**R1 · [A41](../assumptions/).** Use finite matrix algebras and natural logarithms. Let $\rho$ denote the actual mean state of the system being read. Use its support if necessary. Put $K=-\log\rho$ and $U(s)=\rho^{is}=e^{-isK}$. All parameters here are dimensionless. Reversing the sign convention reverses the labeling.

**Passive obstruction.** Every measurement on $U(s)\rho U(s)^\dagger$ has constant statistics, including a joint measurement of all accessible records in this algebra. Products of jointly transformed observables also have constant expectation. In particular a full-state modular transformation cannot by itself leave a new internal record. Applying it to just one side of a purification can change joint correlations. Choosing its parameter would then be an additional operation.

Change the experiment. In one stationary state, let a reference measurement yield a uniform label $t=0,\ldots,N-1$, $N\ge2$. A second subsystem holds conditional states $\sigma_t$ and must guess the label by one POVM, without access to the reference. Require the conditional states to follow the modular flow of their **own** marginal, at spacing $\delta>0$,

$$
\rho=N^{-1}\sum_t\sigma_t,\qquad
\sigma_t=U(\delta)^t\sigma_0 U(\delta)^{-t}.
$$

These conditions can be checked on repeated preparations by tomography. They define a specific relational reading test. They do not require applying modular pulses or imply that one reading causes the next. The observer factors, access to measurements, choice of record and finite label set are supplied. A clock label can be an outcome in a classical register. The marginal alone specifies no particular ensemble.

## 1 · Sharp limit for arbitrary finite dimension

**Claim.** Even for mixed records and arbitrary degeneracies, the optimal average probability of guessing the tick satisfies

$$
\boxed{P_{\rm guess}\le
\frac{\tanh(\pi/(2\delta))}{N\tanh(\pi/(2N\delta))}<1 .}
$$

The bound is attained in dimension $N$. Thus every fixed modular interval leaves a nonzero error, even with more underlying levels. This concerns one joint encoding with the stated marginal constraint. Independently repeating a conditional preparation with a common label generally changes the modular generator of the joint marginal.

**Forced return.** Write $U=U(\delta)$. Invariance of the average implies $\sigma_N=\sigma_0$ by telescoping. Every record commutes with $U^N$. Work separately on its eigenspaces, dropping coherences of the reader between them. Average the reader over cyclic shifts and conjugation to get a covariant POVM $U^t M U^{-t}$ of the same success. On each block $U^N$ is scalar. Distinct phases of $U$ there are separated by multiples of $2\pi/N$. Label these phase spaces by $a$. Twirling $\sigma_0$ and summing the POVM give

$$
(\sigma_0)_{aa}=\rho_a,\qquad NM_{aa}=1_a .
$$

**Spectral formula.** For each phase $a$ list eigenvalues $p_{aj}$ of $\rho_a$ in decreasing order, padding with zeros. Within the block the contribution to success is at most

$$
\frac1N\sum_j\left(\sum_a\sqrt{p_{aj}}\right)^2 .
$$

Indeed positivity of each two-by-two block gives $(\sigma_0)_{ab}=\sqrt{\rho_a}X_{ab}\sqrt{\rho_b}$ and $NM_{ba}=Y_{ba}$ for contractions $X,Y$ (use the Schur complement). The absolute trace of their product after this scaling is bounded by $\sum_j\sqrt{p_{aj}p_{bj}}$ by the singular value trace inequality, since multiplying on either side by a contraction cannot increase any singular value. Sum the terms of $\mathrm{Tr}(\sigma_0 M)$.

This is also the best possible over ensembles for that fixed marginal. Within each block, for each rank $j$ take the outer product of the vector with amplitudes $\sqrt{p_{aj}}$ on the existing eigenvectors $(a,j)$. Sum these outer products to form the seed state. Use amplitudes $1/\sqrt N$ instead for the measurement seed. The phase averages give exactly the required diagonal blocks, and the success attains the formula. A loss of access to the appropriate reference measurement can reduce it.

**Winding cannot improve the formula.** For one such row $j$ sort its nonzero eigenvalues in descending order. Their log gaps are at least $b=2\pi/(N\delta)$ by the phase condition, including any extra windings. Pad to $N$ with zeros. Set $x_i$ to the square roots of these values and $y_i=e^{-bi/2}$, $0\le i<N$. The ratios $x_i/y_i$ are nonincreasing. Hence for either $r=x$ or $r=y$,

$$
(\sum x)(\sum yr)\le(\sum y)(\sum xr)
$$

by summing $(x_i y_k-x_k y_i)(r_i-r_k)\ge0$ over all pairs. Combining the two inequalities gives $(\sum x)^2\sum y^2\le(\sum y)^2\sum x^2$. Sum across rows and blocks using total trace one. The resulting upper bound $(\sum y)^2/(N\sum y^2)$ gives the claimed formula by geometric summation, strictly below one by Cauchy.

**Selection test for a given state.** A nonconstant orbit is possible precisely when some pair of log eigenvalues differs by a nonzero multiple of $2\pi/(N\delta)$ that is not a multiple of $2\pi/\delta$. This follows from the block decomposition and the coherent seed above. For a simple spectrum with all distinct unordered gaps of $\log\rho$ pairwise incommensurate, at most one pair can meet this resonance at any step. This hypothesis holds almost everywhere for continuous generic eigenvalue distributions, since violations lie on countably many hypersurfaces. Even optimizing the spacing gives exactly
$(1+2\sqrt{p_1p_2})/N$ where $p_1>p_2$ are the two largest eigenvalues. Choose $\delta=2\pi/[N\log(p_1/p_2)]$ and use one coherent pair and singleton rows. Thus accurate exact clocks with many labels select special spectra. Arbitrarily close resonances can matter for approximate clocks.

## 2 · A clock made from correlations

Take $p_j=e^{-bj}/\sum_k e^{-bk}$ and the static state $|\Omega\rangle=\sum_{j=0}^{N-1}\sqrt{p_j}|j\rangle_T|j\rangle_S$. Both marginal generators have these gaps. Their difference annihilates the joint state. Measuring $T$ with Fourier bras $\langle t|j\rangle=e^{-2\pi i tj/N}/\sqrt N$ prepares the normalized record

$$
|\psi_t\rangle=\sum_j\sqrt{p_j}e^{-2\pi i tj/N}|j\rangle_S .
$$

The phases follow $U(\delta)$ up to a common phase. Reading $S$ in the conjugate basis predicts $t$ at the bound. A diagonal classical mixture with the same populations on $|jj\rangle$ and the same Fourier readout yields identical conditional records for all $t$ and success $1/N$. Choosing the Schmidt basis on the pure example yields perfect static correlations with nonuniform labels that fail the modular-step condition. Correlation, modular covariance and distinguishability are separate tests.

| Labels | $\delta=1$ | 3 | 10 | 100 |
|---|---:|---:|---:|---:|
| 2 | .699268 | .938505 | .993894 | .999938 |
| 3 | .636285 | .926934 | .992762 | .999927 |
| 16 | .585752 | .917963 | .991888 | .999918 |

At fixed $N$, optimal error is $\pi^2(1-N^{-2})/(12\delta^2)+O(\delta^{-4})$. More accurate examples have smaller log gaps and larger modular steps. In the exactly flat limit the flow freezes. The construction uses two $N$-level systems, a shared phase convention and two Fourier measurements. No battery cost or physical seconds per step can be read off from this model.

## 3 · Stability without exact orbits

Let $\epsilon$ be the error of any reader and $\gamma=N^{-1}\sum_t D(U\sigma_t U^\dagger,\sigma_{t+1\bmod N})$ the mean cyclic defect in trace distance, keeping the exact ensemble average. A weaker bound that requires no gap or exact periodicity is

$$
1-\epsilon-\gamma\le
\big(1+2\sqrt{2+4\delta^2}\big)^2\epsilon .
$$

Dilate the reader to orthogonal projections $P_t$ and embed the states by the same isometry. Extend $U$ as identity on the kernel. Define $Q_t=\rho^{-1/2}\sigma_t\rho^{-1/2}/N$ on the support, zero elsewhere. These effects sum to the support. Apply Hilbert–Schmidt Cauchy to the lists $\rho^{1/4}P_t\rho^{1/4}$ and $\rho^{1/4}Q_t\rho^{1/4}$. Their inner product is $1-\epsilon$ and the squared norm of the second list is at most $\sum_t\mathrm{Tr}(\rho Q_t)=1$ using $0\le Q_t\le1$. Thus

$$
\sum_t\|[P_t,\sqrt\rho]\|_2^2
=2-2\sum_t\mathrm{Tr}(P_t\sqrt\rho P_t\sqrt\rho)\le4\epsilon .
$$

For eigenvalues $a,b$ of $\sqrt\rho$,
$(a^2+b^2)|a^{2i\delta}-b^{2i\delta}|^2\le(4+8\delta^2)(a-b)^2$.
Use $a^2+b^2=(a-b)^2+2ab$, $\sqrt{ab}|\log(a/b)|\le |a-b|$, and the trivial phase bound at zero. Pairing matrix entries gives
$\sum_t\|[U,P_t]\sqrt\rho\|_2^2\le (2+4\delta^2)4\epsilon$.
Apply the triangle inequality to the stacked amplitudes $(1-P_t)U\sqrt{\sigma_t/N}$ using $(1-P_t)U=U(1-P_t)+[U,P_t]$ and $\sigma_t/N\le\rho$. The squared norm is bounded by the claimed right side. It is at least $1-\epsilon-\gamma$ since after advancement the next, different, label is accepted with at least that average probability. This also explains the obstruction to a perfectly legible self-generated sweep.

## Verification and prior work

[modular_clock.py](../simulations/modular_clock.py) checks the Schmidt experiment against explicit dual discrimination certificates, 10,902 finite winding lists, a mixed two-block example and noisy ensembles (seed 41581). [Lean](../formal-proofs/ObserverGravity/ModularClock.lean) checks telescoping and the integer ordered-sum argument. The operator analysis is analytic.

[Connes and Rovelli](https://arxiv.org/abs/gr-qc/9406019) motivate modular time. [Menicucci, Olson and Milburn](https://arxiv.org/abs/1108.0883) discuss relational thermal clocks. Compare [conditional time experiments](https://arxiv.org/abs/1310.4691), [covariant mixed-state detection](https://arxiv.org/abs/quant-ph/0211111) and [Eldar and Forney](https://arxiv.org/abs/quant-ph/0005132) on optimal symmetric-state discrimination. The question for review here is optimization under the additional condition that the mean itself generates the orbit. No priority claim. [T39](modular-route.md) tests this requirement on the same state that supplies an operator for routing records.
