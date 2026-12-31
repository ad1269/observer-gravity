# T58b · What a hierarchy of wave measurements can recover

**Calculation under [A61](../assumptions/).** The one-face statistic of [T55](surface-reader.md) relied on a product of coherent site states. In the [paired wave](paired-wave.md) the field has long-range fluctuations. Here we calculate the statistics of one specific classical average. A thin face loses its contrast, a thick region preserves it, and multiple separated scales resolve unequal charges with error tending to zero. This result depends on spatial access and the readout. It gives no entropy bound.

## 1 · Detector

In the positive-contact ground sector in three dimensions measure the first scalar's commuting equal-time position quadratures. Write $F_R=\{R\}\times[0,R)^2$, $B_R=[R,2R)\times[0,R)^2$ with lattice points understood. Both miss all fixed sources at large $R$. The observer keeps $X_R=R$ times the sample mean over the stated set. A single bit can test $X_R>0$. We grant local quadrature references, synchronization, and the ability to gather results. Use one prepared state, take the volume and zero-gap limits at fixed masks, then increase $R$.

The Gaussian mean tends to $c_M Q$ with $c_M$ the average of $\sqrt2 b/(4\pi J |y|)$ on the unit rescaled face or box. The covariance is $\tfrac12 S^{-1/2}$. On either set its correction from the free covariance is uniformly $o(R^{-2})$ per pair. Indeed write the inverse square root as a resolvent integral. The difference has two free propagators $G_\nu=(J\Delta+\nu^2 I)^{-1}$ joining the detector to the fixed contacts and a bounded scattering matrix between them. Positivity gives $0\le G_\nu(x,y)\le G_0(x,y)=O(1/R)$ on these legs. For each $\nu>0$, the hopping expansion improves this by the factor $[6J/(6J+\nu^2)]^{\operatorname{dist}_1(x,y)+1}$. Integrate by domination. The variance correction for $X_R$ is therefore $o(1)$.

## 2 · Thin and thick regions

Write $D_R(t)=R^{-1}\sum_{j=0}^{R-1}e^{ijt}$. In the free bulk the variance is

$$
\frac{R^2}{2\sqrt J}\int_{[-\pi,\pi]^3}
\frac{\prod_{j\in A}|D_R(p_j)|^2}
{\sqrt{4\sum_j\sin^2(p_j/2)}}\,\frac{d^3p}{(2\pi)^3}
$$

with $A=\{2,3\}$ for the face and all three coordinates for the box. For the box put $p=y/R$. The limit is finite and strictly positive, with kernel $1/|y|$ and filter $\prod_j\operatorname{sinc}^2(y_j/2)$. The bound $|D_R(t)|\le\min(1,\pi/(R|t|))$ gives integrable domination.

For the face, integration in the normal momentum with measure $dp_1/(2\pi)$ gives $\pi^{-1}\log(1/|p_\perp|)+O(1)$ near zero. The bounded remainder follows by replacing the sine symbol near zero by its quadratic part. The two transverse factors each integrate to $1/R$. Rescaling them leaves a uniformly integrable logarithmic correction by the same filter bound. Consequently

$$
\operatorname{Var}_{F_R} X_R=\frac{\log R}{2\pi\sqrt J}+O(1),\qquad
\operatorname{Var}_{B_R} X_R\longrightarrow V_B>0 .
$$

On the face the sign becomes fair and even the two Gaussian laws of this average approach each other in total variation. For the box the limiting sign probability $\Phi_{\rm normal}(c_B Q/\sqrt{V_B})$ separates distinct $Q$. Thus equal limiting box-bit laws for all weak positive equal-energy pairs again select $ad=b^2$ by T53. This does not exclude more efficient observables on a face. Independent additive noise of bounded variance per site adds $O(1)$ for the face and $O(1/R)$ for the box.

## 3 · Nested access and finite horizons

Grant access to the union of boxes at $R=4,4^2,\ldots,4^m$. These unions are nested, and the individual boxes are disjoint. For $R<T$ the free covariance between their scaled averages is at most $C R/T$ in magnitude. Drop the smaller box's filter in the absolute integral, use $1/|p|\le C\prod |p_j|^{-1/3}$, and integrate each remaining $|p_j|^{-1/3}|D_T(p_j)|$ to get $O(T^{-2/3})$. Multiply by $RT$. For positive loads, $S^{-1/2}\le L^{-1/2}$ in quadratic forms, so the full variance of the mean of the $m$ scaled averages is bounded by the free one, $O(1/m)$. Its mean converges to $c_B Q$. A midpoint threshold distinguishes two fixed unequal charges with error tending to zero. Averaging requires retaining more than the sign of each box, or computing the final bit by another calibrated comparison.

The number of sampled sites grows like $4^{3m}$. If only sites inside a fixed radius may return their readings, this sequence terminates. Losing access to additional measurements cannot increase optimal distinguishability. It need not restore any interference already lost into the environment. This is a restricted readout experiment, not a derivation of a causal horizon. In particular, taking spatial infinity in a static ground state and waiting an infinite time next to a black hole are different limits. See [Killing Horizons Decohere Quantum Superpositions](https://arxiv.org/abs/2301.00026) and the [local description](https://arxiv.org/abs/2407.02567).

**Check.** [wave_shell.py](../simulations/wave_shell.py) evaluates the free lattice variances using independent one-dimensional heat sums for $J=1$.

| $R$ | Face | Box |
|---:|---:|---:|
| 8 | .480802 | .147215 |
| 64 | .799501 | .142834 |
| 512 | 1.128837 | .142707 |

Log-time quadrature from $-72$ to 64 with a scaled Bessel expansion above $10^7$ tests powers of two from 2 to 512. Last log slope agrees with $1/(2\pi)$ to .001. These numerical controls test the free kernel. The source correction and many-scale argument are analytic.

**Next test.** Model the actual transmission of results and the time, energy and reference costs of collecting them. Compare a local receiver with one allowed to gather data from an expanding causal region. Compute which-path information crossing an inaccessible cut separately.
