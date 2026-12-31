# T54 · Why a propagating scalar changes the selection test

**Counterexample and dimension diagnostic under [A57](../assumptions/).** The model of [T53](harmonic-binding.md) has a quadratic free dispersion. Changing to linear waves suggests a restricted way to single out three dimensions. In the corresponding quantum model the load changes the vacuum energy. We find an obstruction to both the full static energy law and the proposed equal-energy visibility principle.

## 1 · Which dimensions could work?

For this diagnostic only, assume an ordinary $D$-dimensional isotropic momentum measure, a scalar Gaussian field of static stiffness $A(p)\asymp |p|^2$, frequency $\omega(p)\asymp |p|^z$ and localized forces. Take the same covariance in the compared branches. A mode with kinetic coefficient $B$ has frequency $\sqrt{AB}$, ground-state precision $\sqrt{A/B}=A/\omega$ and mean displacement proportional to force divided by $A$. Hence, up to constants and a fixed ultraviolet cutoff, the small-momentum integrals are

| Test | Radial integral near zero | Required behavior |
|---|---|---|
| Finite local static energy | $\int p^{D-3}dp$ | $D>2$ |
| Different monopoles become perfectly distinguishable to the medium | $\int p^{D-3-z}dp$ | $D\le2+z$ |
| Neutral comparison with nonzero dipole retains overlap | $\int p^{D-1-z}dp$ | $D>z$ |

The last two refer to the negative logarithm of the overlap. Together the tests admit $D=3,4$ for $z=2$ and only $D=3$ for $z=1$. If the second criterion is dropped, arbitrarily large dimensions pass. The criterion assumes that a charge difference must produce a perfect long-distance record. It does not follow from having observers. The input measure and dispersion are strong premises, and the next calculation tests the danger of ignoring a changing covariance.

## 2 · Change only the free dynamics and its canonical completion

Use dimension three, unit lattice spacing, $\hbar=1$ and fixed units of frequency. Write $L=\Omega I+J\Delta$, now in squared frequency units, $K=\operatorname{diag}(k)$, $S=L+dK$. Hold a finite number of weak contacts at specified sites. Consider the local Hamiltonian

$$
H=\tfrac12\pi^T\pi+\tfrac12\phi^TS\phi-\sqrt2 b k^T\phi+a\sum_i k_i .
$$

Use $a>0$, $b\ne0$ and all sufficiently small configurations, $S>0$. Include the energy of every mode and subtract only the source-independent vacuum. At zero gap the free frequency starts linearly. At positive gap in a box,

$$
E=a\sum_i k_i-b^2 k^TS^{-1}k+W,\qquad
W=\tfrac12\operatorname{Tr}(\sqrt S-\sqrt L).
$$

The displacement is $\sqrt2 b G q$ with $G=L^{-1}$ and $q=k-dKS^{-1}k$ as in T53. Keep $Q=\sum_iq_i$. The static square completion survives, while $W$ depends on the contacts. There is no adjustable subtraction for a pair of distant contacts.

For $G_\nu=(L+\nu^2I)^{-1}$, the integral formula for the inverse square root and differentiation give

$$
\partial_i W=\frac{d}{2\pi}\int_0^\infty[(S+\nu^2 I)^{-1}]_{ii}\,d\nu,
\qquad
\left.\partial_i\partial_j W\right|_0
=-\frac{d^2}{2\pi}\int_0^\infty (G_\nu)_{ij}^2\,d\nu .
$$

Take the bulk limit before $\Omega\downarrow0$. On any fixed finite support, the entries of $G_\nu$ are bounded at small $\nu$ by the finite gapless diagonal Green function, and at large $\nu$ by $1/\nu^2$. Resolvent expansion on that support is uniformly convergent for sufficiently small $k$. This justifies local differentiation and the limits, including $W$ by integration from zero load. It also gives $S\ge cL$ for some $c>0$ by the finite-support bound on $L^{-1/2}KL^{-1/2}$.

## 3 · A second-order obstruction

Let $A=\partial_iE(0)=a+(d/4)(L^{-1/2})_{ii}$ in the bulk gapless limit. Then for distinct sites

$$
E_{ij}(0)=-2b^2G_{ij}-\frac{d^2}{2\pi}I_{ij},
\quad Q_{ij}(0)=-2d G_{ij},\qquad
I_{ij}=\int_0^\infty (G_\nu)_{ij}^2\,d\nu>0 .
$$

Here subscripts on $E,Q$ denote Hessian entries. As separation grows, $I_{ij}/G_{ij}\to0$. Indeed $0\le (G_\nu)_{ij}\le G_{ij}$ by the heat integral. Thus the ratio is bounded by $\int_0^\infty (G_\nu)_{ij}\,d\nu$, tending to zero by dominated convergence. The same estimate applied twice in the finite-support resolvent identity shows that the contact-induced change in the vacuum derivative at a remote test site is $o(1/r)$. The displacement term therefore still supplies the leading monopole proportional to $Q$.

If $E=AQ$ for all weak configurations, then $2(Ad-b^2)G_{ij}=d^2 I_{ij}/(2\pi)$. Large separation forces $Ad=b^2$. Any fixed separation then forces $d=0$, a contradiction. Even an arbitrary sum of on-site energy counterterms with identical linear calibration cannot cancel the distinct-site Hessian. At $d=0$ the covariance is constant but binding is missed.

**The comparability condition fails too** for nonzero calibration $A$. Even when covariances differ, positive medium overlap requires equal limiting $Q$. For a fixed finite set of sites the normalized Gaussian overlap is at most the exponential of minus the minimum over $\phi$ of the sum of the two quadratic wavefunction exponents. The remaining centered overlap is at most one by Cauchy. Each precision $\sqrt S$ is bounded below by $\sqrt c\sqrt L$ by operator monotonicity. Hence a nonzero difference in limiting $Q$ gives a divergent exponent bounded below by a positive constant times the infrared integral of $|\widehat{q_1-q_2}|^2/(\Omega+\lambda)^{3/2}$, with $\lambda$ the lattice dispersion squared. In three dimensions this diverges logarithmically. One can first make this argument on any annulus away from zero and subsequently shrink its inner radius.

If equal limiting $E$ always gave equal $Q$, then near zero $E$ would be a smooth function of $Q$ alone. Use one variable contact as a local coordinate since $A\ne0$ and $\partial_i Q(0)=1$. The same function works for every finite support by including that contact. Comparing Hessians now allows one extra constant independent of $i,j$. Both Hessians vanish at large separation, forcing that constant to zero. The contradiction above returns. This argument requires a menu with arbitrary finite separations and comparator strengths. The degenerate zero-calibration case is outside this second claim.

## 4 · Reproduction and interpretation

[Python](../simulations/harmonic_binding.py), **python check.py harmonic_binding**. Quadrature checks the radial powers for dimensions 1–6 and $z=1,2$ with cutoff $10^{-5}$. An independent eight-site ring, $\Omega=0.2,J=1$, yields $I_{ij}/G_{ij}=0.289270,0.165053,0.112264,0.097372$ for the four separations. Richardson differences of the complete vacuum eigenvalue sum at signed loads 0.002 and 0.004 agree with the resolvent Hessian within $10^{-9}$ at unit $d$. The ring tests the coefficient, not the three-dimensional limit. No T54 spectral or field-theory statement is formalized.

The static scalar equation therefore does not supply a mechanism for relativistic universality. The wave coupling tested here singles out the potential part of the field energy. The next test should let the source affect kinetic and bond energies as well, include the new vacuum response, and check the actual clock records. Deleting the load-dependent vacuum by definition would lose the test.
