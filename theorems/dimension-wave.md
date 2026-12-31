# T66 · Which dimensions admit a finite-cost permanent record?

**R3g under [A69](../assumptions/).** Fix the same experiment before varying dimension. Change a compact source between two fixed strengths. Count its excess static spring energy and ask whether one ground preparation can be read with vanishing error using only the field arbitrarily far away.

**Conditional answer.** With a canonical massless scalar wave on a cubic graph, **only $d=3$** passes both tests. One fixed-ratio annulus retains finite imperfect contrast. A growing number of nested annuli permits perfect limiting discrimination despite correlated readings. Changing one kinetic term leaves the static law intact and lets $d=4$ pass too. Neither the demand for a permanent record nor the choice of dynamics has been derived from observers.

## 1 · Freeze the experiment

Use lattice spacing, stiffness and $\hbar$ equal to one, cubic Dirichlet box of radius $L$, positive nearest-neighbor Laplacian $\Delta$ and one canonical pair $q_x,p_x$ per site. Compare the ground fields at fixed $f=0,1$ of

$$
H_{z,f}=\tfrac12 p^T\Delta^{z-1}p+\tfrac12 q^T\Delta q-fq_0,\qquad z=1,2.
$$

The source, clock and graph are supplied. Every finite Hamiltonian is bounded below. For eigenvalue $\lambda$ the frequency is $\lambda^{z/2}$. Only $z=1$ has nonzero limiting wave speed at long wavelength. Both Hamiltonians are local. Let $G=\Delta^{-1}$, $\beta=2-z$ and $\mu=G\delta_0$. Completing squares gives

$$
\langle q\rangle_f=f\mu,\quad C_{qq}=\tfrac12\Delta^{-\beta/2},\quad
W=\tfrac12 G_{00},\quad
-\log|\langle\Psi_0,\Psi_1\rangle|=\tfrac14(\Delta^{-1-z/2})_{00}.
$$

$W$ is the increase in the **spring term** above the unchanged vacuum. The interaction decreases by $2W$ so the total change is $-W$. No positive mass identification is made. The ultraviolet cutoff is fixed.

The centered Dirichlet sine weights are $1/(L+1)$ per odd mode in each direction and zero otherwise. Near zero $\lambda\asymp|k|^2$, so shell comparison gives diagonal inverse moment $(\Delta^{-s})_{00}$ of order $1,\log L,L^{2s-d}$ according as $d>2s,d=2s,d<2s$. The static cost stays finite exactly when $d>2$. For $d>2+z$ even the full ground fields retain positive overlap. Vanishing full overlap alone would leave the location of the record unclear.

## 2 · Optimal exterior scaling

Assume $d\ge3$, $1\ll r$, and let the accessible annulus be $r\le |x|\le S$, with $S\ge 8r$ below a sufficiently small fixed fraction of $L$. Use the Euclidean norm. Let $P_{\rm err}$ be minimum equal-prior error over all measurements there. Put

$$
a=2+z-d,\qquad I(r,S)=\sum_{j\ge0:\,4^jr\le S} (4^jr)^a .
$$

There are positive constants independent of the radii and box such that

$$
\tfrac14 e^{-C I}\le P_{\rm err}\le \tfrac12 e^{-c I},\qquad
1-2P_{\rm err}=\Theta(\min(1,\sqrt I)).
$$

The same bounds hold up to constants for the entire exterior $|x|\ge r$ with $S=L$ if $L/r$ is sufficiently large.

**Lower bound on information using positions alone.** The Dirichlet Green function obeys $0\le\mu_x\le C(1+|x|)^{2-d}$ everywhere and $\mu_x\asymp|x|^{2-d}$ well inside the box. Use the [free lattice Green asymptotic](https://www.math.uchicago.edu/~lawler/srwbook.pdf) and harmonic maximum principle with boundary correction $O(L^{2-d})$. For $\beta=1$ the nonnegative covariance kernel is bounded by $C(1+|x-y|)^{1-d}$. Dominate the Dirichlet heat integral by the free one. For the free Fourier symbol $\lambda^{-1/2}$ use a smooth dyadic partition near zero. On frequency radius $h$ the inverse transform is bounded by $C_N h^{d-1}(1+h|x-y|)^{-N}$ by rescaling and integration by parts. Summing proves the claim. For $\beta=0$ the covariance is diagonal.

On disjoint shells $R\le|x|<2R$ with $R=4^jr$ take the average of $q_x$ divided by the average of $\mu_x$. Denote this Gaussian reading by $X_R$. Keep shells inside the accessible region and well inside the box. Their powers $R^a$ still sum to order $I$. Each mean is $f$. The covariance row sum for the original positions in one shell is $O(R^\beta)$, giving $\operatorname{Var}X_R\le C R^{-a}$. For $R<T$ the shells are separated by order $T$. The covariance between readings is bounded in magnitude by

$$
C R^{d-2}T^{\beta-2}
= C(RT)^{-a/2}(R/T)^{(d-\beta)/2}.
$$

This includes the zero cross term for $\beta=0$. The covariance matrix of $R^{a/2}X_R$ has bounded row sums on this geometric sequence. The estimator $\sum R^a X_R/\sum R^a$ has variance at most $C/I$. Thresholding at $1/2$ and using the Gaussian tail gives the error upper bound and contrast lower bound, including small $I$. No independent-shell premise enters.

**Upper bound on all measurements.** Choose a smooth spatial mask $\chi$ equal to one on the accessible set, vanishing below $r/2$ and beyond $2S$ for a finite annulus. For the entire exterior extend it to the box wall. A shifted vacuum with mean $h=\chi\mu$ has exactly the desired restricted state because the position translations on inaccessible sites cancel in the partial trace. Its full overlap with the unshifted vacuum is

$$
\exp[-h^T\Delta^{\beta/2} h/4].
$$

We claim $h^T\Delta^{\beta/2} h\le C I$. Decompose $h$ by a smooth dyadic partition into $h_R=\chi_R\mu$ at radii comparable to $R$ with bounded overlap, $|\nabla\chi_R|\le C/R$, and masks vanishing at the origin. Use zero extension at the wall for $\mu$. Then $\|h_R\|^2\le C R^{4-d}$. Discrete summation by parts gives

$$
h_R^T\Delta h_R=\langle \chi_R^2\mu,\Delta\mu\rangle+
\sum_{\{x,y\}}\mu_x\mu_y(\chi_R(x)-\chi_R(y))^2\le C R^{2-d}.
$$

The first term vanishes by the source support. For $\beta=1$ use $h_R^T\sqrt\Delta h_R\le\|h_R\|\|\Delta^{1/2}h_R\|$. For $\beta=0$ use the squared norm directly. Either bound is $C R^a$. These add with a fixed multiplicative constant. Indeed $\sqrt\Delta$ is an integral of $I-e^{-t\Delta}$ against $t^{-3/2}dt/(2\sqrt\pi)$. Each integrand's form is a nonnegative weighted sum of squared differences and squared site values, since the heat matrix is symmetric and substochastic. At a pair of sites only a bounded number of partition terms contribute, so Cauchy–Schwarz applies before integration. Dyadic and factor-four sums are comparable. Trace distance contracts under restriction and the pure-state distance is the square root of one minus squared overlap. This proves the remaining bounds.

## 3 · Decision and counterexample

| Dynamics | Finite $W$ and arbitrarily reliable exterior | Information scale per fixed-ratio annulus |
|---|---|---|
| $z=1$, linear waves at small momentum | $d=3$ | $R^{3-d}$ |
| $z=2$, quadratic dispersion | $d=3,4$ | $R^{4-d}$ |

In both critical cases $d=2+z$ the information scale is $\Theta(\log(S/r))$. A receiver with access to one annulus of bounded radius ratio cannot get perfect discrimination, even with unrestricted quantum measurements. For $d>2+z$ the **entire exterior** loses contrast as $r\to\infty$. For $d=3,z=2$ a single thick annulus suffices, as in the more difficult [T62b](permanent-record.md) operator example. This experiment grants arbitrary area, time, quadrature reference and processing. Nothing about ordinary finite observation forces its asymptotic demand.

The infrared singularity of static sources is classic [van Hove model territory](https://www.mat.uniroma1.it/ricerca/rendiconti/ARCHIVIO/2018%282%29/217-228.pdf), and the lower dimensional threshold is the familiar transience test. See [T53](harmonic-binding.md), [T58b](wave-shell.md) and [T60](deadline.md). The contribution attempted here is the explicit two-sided exterior discrimination test and kinetic counterexample. No priority claim. A constraint tying energy to flux could change the result.

## 4 · Checks

Run **python3 check.py dimension_wave**. [dimension_wave.py](../simulations/dimension_wave.py) uses separable heat integrals with $L+1$ from 64 to 4096 in dimensions 1–5 and an independent small sine sum. The final doubling gives log slopes .07957747 for $W$ in two dimensions and .01266515, .00316629 for negative log overlap at the two critical dimensions, consistent with $1/(4\pi),1/(8\pi^2),1/(32\pi^2)$.

A separate infinite-lattice check for $z=1,d=3$ uses $R$ times a normalized smooth product-weight average on $[R,2R)^3$, $R=2,4,\ldots,2048$. These cubes have comparable signal, without the exact unit calibration of §2. Variance .62243 for the largest cube falls to .05522 for the average over eleven cubes. The average signal is only .03164. This is far from a reliable single-shot detector at these scales. The largest two readings have covariance .00762. Heat integration uses log panels of width at most 3 and a seven-term large-time Bessel correction. Varying Gauss orders 16 to 24 in boxes and 12 to 16 for shells changes the former by less than $10^{-10}$ relatively and the latter by less than $10^{-8}$ absolutely. No interval certification or Lean proof of the scaling theorem is claimed.
