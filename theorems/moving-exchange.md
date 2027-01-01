# T97 · When a local reaction forces exchange energy into the source

**P09d.17 × R1o/R3o under [A99–100](../assumptions/).** A resonant pair alone lets a scalar ignore its exchange energy. Add one accessible local transition involving a second occupation. Under additive diagonal loading, common transition support and the [T96](current-witness.md) null on internal phase reversals, the scalar must couple to the *whole internal Hamiltonian* up to one overall gain. That gain can vanish. Kinetic energy and the field's own energy remain unconstrained.

## The smallest failure

Use two equal-gap ports $A$ (body) and $B$ (reference) at the same contact, with one excitation shared between them. In the one-occupation subspace $h=e I+jX$. A fixed $j\ne0$ transfers energy between them. With the field decoupled, starting in $A$ gives probability $\sin^2(jt)$ to find $B$. Both $V=\gamma e I$ and $V=\gamma h$ pass every T96 sign test since both commute with $h$. The first omits the splitting completely. Positive energy, actual exchange and matching bare responses do not suffice.

## One more transition

Allow both stores to be occupied. Keep the vacuum decoupled. In order $A,B,AB$, put

$$
 h=\begin{pmatrix}e&j&0\\j&e&k\\0&k&2e\end{pmatrix},
 \qquad
 V=\begin{pmatrix}a&r&0\\ r&b&s\\0&s&a+b\end{pmatrix}.
$$

The extra term flips $A$ conditional on $B$ being occupied, with nonzero strength $k$. This is a time-independent Hamiltonian with one mobile carrier and a variable number of internal excitations. $B\leftrightarrow AB$ is detuned. Bare occupation energy alone is not conserved. Energy resides also in the interaction and the coupled field. The diagonal form of $V$ assumes additivity relative to the empty baseline, so the source has no independent diagonal pair term. Neither exchange response is preset. Internal coherence across these configurations, without a particle-number superselection rule, is essential.

**Proof.** Require all T96 stationary contrasts to vanish in the held experiment. This gives $U=I$ and $[h,V]=0$. The three off-diagonal conditions are

$$
 j(b-a)=0,\qquad ka-es=0,\qquad js-kr=0.
$$

Thus for $e>0$ and $jk\ne0$,

$$
 \boxed{ e V=a h. }
$$

This fixes the formerly invisible $r$ by the response of the extra transition. [Lean](../formal-proofs/ObserverGravity/MovingExchange.lean) checks the matrix implication entry by entry for integer coefficients after common rescaling, including nonzero $j,k$ and arbitrary signed $a$. [Python](../simulations/moving_exchange.py) independently computes the symbolic nullspace dimension. The inverse sensor theorem is analytic. Excluding a silent scalar requires a nonzero measured calibration.

**Which inputs matter?** If $V_{AB,AB}$ is independent, $V=\gamma h+\beta I$ passes with any offset on this occupied block. The shift is a physical coupling to the projector onto nonempty ports with fixed vacuum baseline. If the $A,AB$ matrix element of $V$ is allowed, polynomials in $h$ can add transitions. For example set $V=h^2+\beta I$ with $\beta=(h^2)_{33}-(h^2)_{11}-(h^2)_{22}$ in one-based indices. It passes even with an additive diagonal. An internal square also permits unequal gains under the original sparsity condition. Finally taking $k\to0$ degenerates the test even before exact decoupling. A bound $\delta$ on each commutator entry gives $|a-b|\le\delta/|j|$, $|es-ka|\le\delta$ and $|er-ja|\le(e+|j|)\delta/|k|$.

## Full moving experiment and a remaining free coupling

In T96 use $e=.70,j=.175,k=.14$. The internal Hamiltonian is positive by strict diagonal dominance. $U=I$, and choose $\gamma=(c(+)-c(-))/(c(+)+c(-))=.1195633066$ from T94 as an external calibration. With the complete source $V=\gamma h$, the body, timing exchange and internal reaction are all modulated by the same field. The $B$ occupation still makes a finite record. With $k\ne0$ it need not be a monotonic timer. The single-rail carrier baseline is set to zero throughout this coupled test. No source is inferred for a common carrier offset, the paired readers or the detector bath.

The held comparison for $B\pm i AB$ gives a stationary field contrast $W$ below $10^{-25}$ with $V=\gamma h$ and also with $V=\gamma h+.08 I$ if one drops additivity. Keeping only the diagonal of $\gamma h$ yields $D^{(7)}(0)=1.0496215$ and $W=.0001327235$. For the $A,AB$ pair the same defective law gives zero seventh derivative but $W=.000104654$. Later terms matter. These are equal-total-energy-distribution comparisons within each Hamiltonian.

Now replace each entire T95 rail energy $L_{pq}=J_{pq}|p-q\rangle\langle p-q|$ (here $|p-q\rangle$ denotes the difference of basis vectors) by

$$
 L_{pq}\left[I+\frac{\xi}{2}(Z_{x(p)}+Z_{x(q)})\right],\qquad 0\le\xi<1 .
$$

This is a **change of dynamics**, supported on the same contacts. Every $\xi$ passes the internal test since the whole rail interaction is identity on storage. Starting in $A$ on the outgoing home slot, freeze at the T95 rate 1 and count both the return and its internal record. The unconditional remote mean uses the T96 spin sensor in identically prepared trials. A diagonal load $u$ adds $uP_{\rm target,out}(1+\gamma Z_{\rm target})$. The output record includes failure to return. The port and spin are part of the closed propagation. The subsequent sampling device remains external.

| Turn | $\xi$ | $u$ | Return | Return and B | B given return | Remote spin mean |
|---|---:|---:|---:|---:|---:|---:|
| Near | 0 | 0 | .012285 | .002212 | .18008 | .519019 |
| Near | $\gamma$ | 0 | .011754 | .002084 | .17731 | .515603 |
| Near | 0 | 1 | .009934 | .001556 | .15667 | .518958 |
| Opposite | 0 | 0 | .054930 | .011987 | .21823 | .519078 |
| Opposite | $\gamma$ | 0 | .054992 | .011624 | .21138 | .515492 |
| Opposite | 0 | 1 | .040496 | .008896 | .21966 | .518687 |

All six input means are $-6.00711569$ including the lower spectators and omitted constant register cost set to zero. This follows from $2+e-4f-\sum d_{x\nu}\bar c/2$ in the uniform $X$ preparation. Energy distributions need not agree **between different Hamiltonians**. No equality between those spectra is used. Occupying $B$ or $AB$ at the return gives a joint movement and energy-exchange record. A returned bit alone need not determine distance.

**Checks.** Run **python3 check.py moving_exchange current_witness**. Each mobile three-state trial retains all $8\cdot16\cdot3=384$ states of the invariant sector. The exact exponential sampling integral is evaluated numerically in the energy basis. Trace and pre-readout energy are checked to $10^{-11}$ or better. Suppressing both the second occupation and source recovers the T95 timer at frequency .35, including failed trials. [T98](clock-ratio.md) uses two home counts to discriminate the free kinetic parameter.

**Context.** [T74](band-junction.md) constrains additive *conserved charges* by scattering. Here the premise constrains a *measured source* through a stationary comparison. There is no assumption that it is conserved separately. [Kapustin and Spodyneiko](https://arxiv.org/abs/2105.01626) discuss ambiguities of microscopic energy density and current. The endpoint division of link energy used here is a choice. The model has neither local spacetime covariance nor an explanation for why a scalar sensor should ignore all the tested internal phases.
