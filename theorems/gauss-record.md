# T67 · A constrained field changes the dimension test

**P09d.10 and R3h under [A70](../assumptions/).** Fix the point source and the long-wave speed of [T66](dimension-wave.md). Replace its directly forced scalar by a noncompact Abelian gauge field. Does finite excess field energy plus arbitrarily reliable distant discrimination still select three large dimensions? **No. Every integer $d\ge3$ passes with an exact closed surface.** With fixed independent Gaussian errors on the individual links, even the whole receding exterior fails in all those dimensions. The two statements grant different measurements.

We also obtain a test for arbitrary incomplete surfaces. On the specified data channel the criterion is divergence of an effective resistance built from the *measurement precision*, distinct from the resistance determining the source energy. It accounts for adversarial finite-energy preparations, including quantum fluctuations. [T68](flux-reader.md) gives a different, coherent instrument. [T69](neutral-energy.md) tests what the boundary can learn about energy.

## 1 · Which charge is present?

Take the lattice cube $[-L,L]^d$ in unit spacing with $d\ge2$, $\hbar=1$, unit electric and magnetic coefficients. Keep every link incident to the interior, wiring exterior endpoints to a grounded sink. Choose one orientation per edge. Let $D$ be divergence (outgoing minus incoming, sink row removed), $C$ oriented plaquette circulation and $\Delta=DD^T$ the Dirichlet Laplacian. Use also the boundary plaquettes with exterior-only links zero. Then $CD^T=0$ and the cycle space is spanned by the plaquette boundaries. Indeed a path closing through the sink can be joined on the connected exterior layer and filled by squares of the enlarged box before grounding.

For link variables $[A_e,E_f]=i\delta_{ef}$ impose

$$
H=\tfrac12 E^TE+\tfrac12\|CA\|^2,\qquad DE=\rho.
$$

Static matter has prescribed charge vector $\rho$ and the sink carries $-\sum\rho$. Work on the reduced physical Hilbert space, avoiding delta-function longitudinal states. With $G=\Delta^{-1}$,

$$
E=f_\rho+E_T,\qquad f_\rho=D^TG\rho,\qquad DE_T=0.
$$

$A_T,E_T$ are canonical pairs in an orthonormal basis of $\ker D$. The matrix $C^TC$ is positive there. Its square root gives mode frequencies bounded above by a dimension-dependent constant. The bulk transverse symbol is $\sqrt{\sum_j(2-2\cos k_j)}$ on divergence-free vectors by expanding the curl square. Hence linear waves coexist with the constraint. The source changes only the longitudinal field. The scalar cutoff trick in T66 cannot screen the exterior longitudinal field here. A finite-support change of electric field has zero integrated divergence, whereas a unit charge demands unit flux on every enclosing surface. Orthogonality gives the minimum excess energy above the common transverse vacuum,

$$
W(\rho)=\tfrac12\|f_\rho\|^2=\tfrac12\rho^TG\rho .
$$

For a unit source at zero this coincides exactly with the static cost in T66. The low momentum integral is $\int_{1/L}^1 k^{d-3}\,dk$. It diverges logarithmically in two dimensions. In three and higher dimensions it converges at fixed ultraviolet cutoff.

Let $s=D^T\mathbf 1_V$ for any enclosing vertex set $V$ away from the sink. A measurement of the commuting gauge-invariant electric fields gives

$$
s^TE=\mathbf 1_V^T\rho .
$$

It has **zero variance** for sharp enclosed charge, even in excited transverse states. No measurement of the matter label enters. This result follows from imposing Gauss's law. Charge cannot be added with a gauge-invariant operation confined strictly inside this cut because such an operation commutes with its flux. A compensating charge, a line reaching the boundary or a current crossing the cut is needed. Preparation of the two sectors is an input.

A neutral pair $\rho=\delta_i-\delta_j$ has zero enclosing flux yet strictly positive energy. For adjacent sites $W\le1/2$ by the one-link trial flow. Translate the positive charge alone or add such a pair at fixed total charge. The flux stays fixed. Individual ground field means generally change, but one may also make them **exactly identical outside** by shifting the field along an interior path from $i$ to $j$. The path flow has the desired divergence, and its difference from the new minimum is a transverse coherent displacement of finite energy. This is an instantaneous comparison. Generic path fields radiate. Equality of flux is weaker than equality of the exterior.

## 2 · The smallest detector failure

On a single square with source and sink opposite, the two outgoing electric readings in the transverse vacuum are $Q/2+x,Q/2-x$ for $Q=0,1$. The normalized circulation has entries $\pm1/2$ and oscillator frequency 2, so $x$ is Gaussian with variance $1/4$. Both links give perfect discrimination. With only one, the optimal error using its electric reading is $\Phi_{\rm N}(-1/2)=0.30854$, where $\Phi_{\rm N}$ is the standard normal CDF. For two independent additive errors of standard deviation $\sigma$, the optimal error becomes $\Phi_{\rm N}(-1/(2\sqrt2\sigma))$. The orthogonal difference channel contains no signal here.

For general cuts, removing even a single edge can let all the flux pass through the hole. Whether that can be achieved at a bounded energy cost is the key issue.

## 3 · A necessary and sufficient criterion for arbitrary masks

Compare $\rho=Q\delta_0$, $Q=0,1$, with equal priors. In each sector admit **every** state with mean transverse excitation energy at most a fixed $K>0$ above that sector's ground. This includes mixtures and coherent states. At one instant the data are the measured components of $Y=E+\xi$, with independent classical centered Gaussian errors of variances $\sigma_e^2$ independent of the state. Their precisions $p_e$ are zero on absent links and infinite on exact ones. All processing of this classical data is allowed. The observer knows the graph and precisions. Define

$$
\mathcal R=\min_{Df=\delta_0}\sum_e(1+p_e) f_e^2.
$$

Exact links require $f_e=0$ in this minimization. If removal of the exact links disconnects the source from ground, set $\mathcal R=\infty$. This is a unit-current resistance with conductances $1/(1+p_e)$. Numerical units fix the reference variance to one. Multiplication by fixed positive calibration factors does not change divergence.

**Theorem.** Along a sequence in $d\ge3$, the infimum over decision rules of the worst equal-prior error tends to zero **if and only if** $\mathcal R\to\infty$. For exact and missing links alone that error is $\Theta_K(1/\mathcal R)$ for finite resistance, and zero at disconnection. These are bounds for one field snapshot with a fixed nonzero excitation allowance. They need not be optimal for known vacuum preparations.

**Sufficiency.** At disconnection the component containing the source has an all-exact cut. Otherwise let $f$ minimize the functional and $u$ be the voltage solving the weighted Poisson equation grounded at the sink. Set the potential on detached source-free components to zero. On finite-precision edges $(D^Tu)_e=(1+p_e) f_e$. On exact links the voltage drop is determined by the endpoint potentials, with zero flow. Put $a=D^Tu-f$. Then $a$ vanishes on unmeasured edges and

$$
u_0=\mathcal R,\quad
\widehat Q=\frac{a^TY}{\mathcal R},\quad
\widehat Q-Q=\frac{-f^TE+a^T\xi}{\mathcal R},\quad
\|f\|^2+\operatorname{Var}(a^T\xi)=\mathcal R .
$$

These follow by pairing the gradient with the unit flow and with the actual electric field. For any real $h$, $\langle(h^TE)^2\rangle\le C_K\|h\|^2$ uniformly in the box. The longitudinal mean is bounded by §1. In transverse normal coordinates the annihilation part of $h^TE_T$ has coefficients of modulus $|h_j|\sqrt{\omega_j/2}$. Cauchy–Schwarz bounds its squared norm on a state by $\|h\|^2 K/2$. The creation part adds at most $\omega_{\max}\|h\|^2/2$ by the commutator. The same bounds hold on mixtures. The estimation mean squared error is at most $C'_K/\mathcal R$. Thresholding at $1/2$ proves the upper bound. This controls vacuum fluctuations without charging their extensive zero-point energy to the adversary.

**Necessity.** Let $f_0=D^TG\delta_0$. In the unit-charge sector a transverse coherent displacement $f-f_0$ has excess energy $J=\|f-f_0\|^2/2\le\mathcal R/2$. Mix this preparation into the unit-charge vacuum with probability $\alpha=\min(1,K/J)$, taking $\alpha=1$ at zero cost. The zero-charge state is vacuum. On the displaced component the measured laws share the same field fluctuations and differ by the shift $f$. Before convolving with the common field noise, the detector noise alone gives error

$$
\Phi_{\rm N}\left(-\tfrac12\sqrt{\sum_{0<p_e<\infty}p_e f_e^2}\right).
$$

Exact links have zero shift. The formula follows by projecting whitened Gaussian data onto the shift. Adding common noise cannot reduce error. The equal-prior error against the mixture is at least $\alpha$ times this expression by the overlap integral of the laws. It stays positive along any bounded-resistance subsequence. With only exact or absent links the expression is $1/2$, giving the matching inverse-resistance rate. The rare high-cost component is allowed by a **mean** energy bound. A hard energy support condition would require a new converse.

## 4 · What a puncture or noise costs

Take $w$ nested cube cuts at radii $j=R,\ldots,R+w-1$ with $1\le w\le R$, $L\ge 4R$. There are $A_j=2d(2j+1)^{d-1}$ links in cut $j$. Measure cut links only. Omit $m$ parallel straight lanes on one face, at the same transverse coordinates each time, within half the face width. All other readings have common error $\sigma$ (allow zero). Then

$$
\mathcal R\asymp 1+\frac{w}{m+R^{d-1}\sigma^2/(1+\sigma^2)}
$$

with zero denominator meaning disconnection. This formula also covers no holes. For arbitrary hole placements the corresponding cut argument gives a lower bound, and the network criterion remains exact.

For the lower bound each cut carries unit flow. Weighted Cauchy–Schwarz gives cost at least the reciprocal of its total conductance. Sum over disjoint cuts and include the constant cost at the source. For an upper bound send equal shares along the $m$ open lanes at cost $w/m$, or use order $R^{d-1}$ parallel lanes on the opposite face at cost $O(w(1+\sigma^{-2})/R^{d-1})$. Take the cheaper available route. To feed the lanes, resistances between any two vertices of the inner cube with free walls are bounded uniformly in its size for fixed $d>2$. The normalized path cosine basis on a cube of side $n$ has entries bounded by $(2/n)^{d/2}$, with nonzero eigenvalues comparable to $|k|^2/n^2$. Sum the squared differences divided by eigenvalues. Average unit flows to the chosen entrances and use convexity. The exits can drain inside an exterior cube of side of order $L$ touching the sink, entirely beyond the last measured cut. Averaging again costs a constant.

Consequences in dimensions above two

* One hole on one cut spoils uniformly perfect recovery even with all remaining readings exact. One aligned hole per layer over growing depth instead gives worst-case error of order $1/w$. Hiding the signal now requires an extended high-energy flow.
* With $w=R$, vanishing error requires and suffices that $m=o(R)$ and $\sigma=o(R^{-(d-2)/2})$. For example root-mean-square error per link of order $1/R$ passes in three dimensions and saturates in four. This dimensional filter depends on the detector scaling.
* On complete cuts with independent noise, keeping only the **sums** gives exact Gaussian information $\mathcal I=\sum_j 1/(\sigma^2 A_j)$ and error $\Phi_{\rm N}(-\sqrt{\mathcal I}/2)$. All intrinsic fluctuations cancel before adding readout noise. At fixed positive $\sigma$, even raw data over the entire exterior lose contrast for the two vacuum preparations. The information is at most $\sigma^{-2}\sum_{\rm ext} f_0^2=O(R^{2-d}/\sigma^2)$. The tail estimate follows by cutting off the harmonic potential outside radius $R/2$, using the summation-by-parts estimate of [T66 §2](dimension-wave.md) and $G_{x0}\le C|x|^{2-d}$. This bound concerns classical noisy electric readings only. Coherent collection with a common memory or multiple passes requires separate analysis.

## 5 · Checks and context

Run **python3 check.py gauss_record dimension_wave**. [gauss_record.py](../simulations/gauss_record.py) tests divergence, cut sums, the estimator identity with mixed precisions and comparison with the sine heat integral. For $L+1=4096$, the unit-source costs in dimensions 2 through 5 are .796607, .126357, .077467, .057815. In three dimensions at widths 2, 4, 6 the aligned one-hole resistances are 2.7714, 4.8269, 6.8453 for the explicitly simulated thinner outer collar $L=2R+1$. Tests are deterministic floating-point checks. [GaussRecord.lean](../formal-proofs/ObserverGravity/GaussRecord.lean) verifies finite algebra with denominators cleared. The statistical, oscillator and asymptotic claims are analytic.

Flux sectors, lattice gauge reduction, network transience and statistical uses of resistance have substantial precedent. See [Casini, Huerta and Rosabal](https://arxiv.org/abs/1312.1183), [Bender and Zohar](https://arxiv.org/abs/2008.01349) for compact formulations, [Lyons and Peres](https://rdlyons.pages.iu.edu/prbtree/) and [Barooah and Hespanha](https://www.iitg.ac.in/pbarooah/publications/PB_JH_CSM_07.pdf). The proposed contribution is the arbitrary-mask criterion combining mean transverse energy, sensor errors and an adversarial converse. This does not settle observation at null infinity in fixed retarded time. See [Bousso et al.](https://arxiv.org/abs/1709.08632). No priority claim.
