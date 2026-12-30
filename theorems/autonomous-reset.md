# T15 · Exact return of a finite clock can forbid energy transfer

**O02a. Finite analytic result for review.** The tree theorem [T14](orbit-channel.md)
constrained the support and commutator of each completed gate. Here
only the **interaction Hamiltonian** is local. Its time evolution
generally acts on the whole source. The T14 proof no longer applies.
A different obstruction survives in a specified architecture, even
if we ask for return at just one instant.

## Experiment

Use [A01–03, A17](../assumptions/), replacing A13–15. All spaces are
finite, energies in a common unit, $\hbar=1$. Write

$$
H=\sum_i h_i X_i+\sum_{\{i,j\}}J_{ij}Z_iZ_j,\qquad
K=b|1\rangle\langle1|_B,\qquad F=H+K,\qquad b>0 .
$$

Take a leaf 1 with $h_1J_{12}\ne0$. Other sites may interact arbitrarily
among themselves. A neutral pointer M starts blank, the battery B charged.
For the simplest reader put $Q=Z_1 X_B X_M$. We may replace $X_M$ by
any self-adjoint involution on finite neutral memory. With a finite
clock Hamiltonian $C$, Hermitian trigger $A$, unit vector $c$ and
nonzero coupling $g$, take the **single time-independent** Hamiltonian

$$
G=I\otimes F+C\otimes I+V,\qquad V=g A\otimes Q,\qquad
Ac=0,\qquad \langle Cc,A Cc\rangle\ne0 .
$$

The clock is the first tensor factor. The last two conditions mean that
the interaction annihilates ready inputs but the first clock derivative
samples it. For $Q=Z_1X_BX_M$, the battery and pointer flip together.
An empty battery is exactly the record $M=1$. No external pulses,
coupling changes or feedback occur. The terminal readout is a diagnostic.
We do not model preparing the initial states or erasing the pointer.

**Exact-reset theorem.** Suppose there is one time $T$ at which the
clock returns to its original pure state for **every** source input.
Then the battery cannot discharge on any input. With $X_M$ the
pointer also stays blank. This holds for all $T$, even without asking
the free clock to complete a period. It does not constrain every
interaction with a finite clock. The proof uses one product coupling,
the particular probe axis, and initially maximal battery energy.

## Proof by transporting three columns

Let $J$ append the charged battery and blank memory. Let $f=H+bI$,
so $FJ=Jf$. Exact return and linearity give an isometry $W$ with

$$
U(c\otimes J)=c\otimes W,\qquad U=e^{-iTG}.
$$

A common phase can be included in $W$. We conserve all matrix elements
of powers of $G$ between these columns. Subtract the scalar clock mean
from $C$ if necessary. This does not affect the trigger hypothesis.

**First and second moments.** For $Y=J,W$ the first two compressed
moments are $Y^\dagger FY$ and
$Y^\dagger F^2Y+\|Cc\|^2 I$ because $Ac=0$. Hence
$W^\dagger FW=f$ and $W^\dagger F^2W=f^2$. Expanding the squared norm
of $FW-Wf$ gives zero, so $FW=Wf$. Exact clock return has forced free
energy balance on the input code. That allows exchanges within a shell.

**Third moment.** Apply $GU=UG$ to the ready column. Free intertwining
cancels the $F$ part, leaving
$U(Cc\otimes J)=Cc\otimes W$. In the matrix elements of $G$ between
these derivative columns the free and clock contributions agree.
The remaining coefficient is $g\langle Cc,A Cc\rangle\ne0$. Thus

$$
W^\dagger Q W=J^\dagger Q J=0 .
$$

**Fifth moment.** Apply the commutation once more to transport
$D_J$ to $D_W$, where

$$
D_Y=C^2c\otimes Y + g A Cc\otimes QY.
$$

Now $D_J^\dagger G D_J=D_W^\dagger G D_W$. Put $r=C^2c$, $s=g A Cc$.
The terms are exactly

$$
\|r\|^2 f+
(\langle r,Cr\rangle+\langle s,Cs\rangle+
 2g\,\mathrm{Re}\langle r,A s\rangle)I+
\|s\|^2 Y^\dagger QFQY .
$$

Indeed $Q^2=I$ and the other cross terms vanish because
$Y^\dagger QY=Y^\dagger FQY=0$. Since $s\ne0$, the last compression
agrees for $J,W$. This test can detect an obstruction invisible to the
first four moments, as the dimer control below illustrates.

**Saturation at a leaf.** Conjugation gives
$QFQ=F-2h_1X_1+bI-2K$. Therefore

$$
W^\dagger(h_1 X_1+K)W=h_1X_1+bI .
$$

On every input in the maximizing half $h_1X_1=|h_1|$, both bounded
terms on the left must attain their maxima. In particular the discharged
component $D=(I-|1\rangle\langle1|_B)W$ vanishes on that half.
Its kernel is invariant under $f$ by $FW=Wf$ and $[K,F]=0$.
In the $X_1$ basis the block of $f$ from the maximizing to the opposite
half is $J_{12}Z_2$ up to phase. It is onto. Subtracting the maximizing
component of $f(x,0)$ shows the kernel contains the opposite half too.
Hence $D=0$. The same argument works at any site where
$\sum_j J_{1j}Z_j$ is invertible. A graph cycle by itself need not
remove this obstruction.

At fixed finite hardware, no sequence of waiting times can approach
uniform exact clock return while retaining a positive discharge
probability. Otherwise compactness gives a limiting unitary commuting
with $G$ with exact return and positive discharge. The proof above
needs only that commutation and unitarity.

## Two extensions and a boundary of the claim

* **Delayed projector trigger.** For $A$ an orthogonal projection let
  $r$ be the first positive integer with $AC^r c\ne0$. If none exists,
  the interaction never activates on the input. Otherwise the argument
  transports each $C^j c\otimes J$ to $C^j c\otimes W$ through $j=r$
  by induction. Use $C^r c$ in place of $Cc$ in the derivative argument.
  Its trigger expectation is $\|AC^r c\|^2>0$. The last test now uses
  moments through $2r+3$. This covers all finite projector clocks with
  a dark start.
* **One energy input.** The column proof through the saturation
  identity also works on a single energy eigenvector $\psi$, with
  scalar $f=E_\psi+b$. For simple $E_\psi$, the charged branch must
  have the same source vector. If the discharge probability is $p>0$
  and the conditional discharged state is $\chi$ (allowing memory),
  cancellation gives
  $b=h_1(\langle X_1\rangle_\chi-\langle X_1\rangle_\psi)$.
  Thus $b>2|h_1|$ forbids any discharge even on that one input.
  [T16](clock-tradeoff.md) gives a matching asymptotic test on every
  finite transverse Ising tree with nonzero couplings and fields.
* **Words of lower degree are insufficient in general.** Take the
  two-spin path with fields and bond one. Let $\ell=(01-10)/\sqrt2$
  and $u=X_1\ell$, of energies $-1,+1$. Take $b=2$, a neutral tag,
  and $Q=Z_1 X_B$ acting trivially on that tag. A proposed output
  isometry replaces only the column $\ell,1,0$ by $u,0,1$, keeping the
  clock fixed. Its free intertwining and zero $Q$ compression are
  immediate. Through degree four, surviving interaction words have
  a clock factor on each end and at most two internal letters. They
  reduce to those identities and $Q^2=I$. The fifth moment fails.
  With the [three-state clock](clock-reader.md), $g=1$, the difference
  has norm $4\|ACc\|^2\simeq4.09782733$. This is a **rejected map**,
  not an implemented swap.

## Evidence and limits

[Autonomous.lean](../formal-proofs/ObserverGravity/Autonomous.lean)
checks endpoint identities, derivative transport and the fifth-moment
cancellation under explicit scalar, tensor and branch laws.
[ClockBounds.lean](../formal-proofs/ObserverGravity/ClockBounds.lean)
checks the final kernel induction given deficit positivity, saturation
and the onto block. The Pauli substitution, positivity interpretation,
matrix exponential, extension to delayed triggers and quantitative
estimates remain analytic. Run **python check.py autonomous_clock** for
the dimer moment control. [T16](clock-tradeoff.md) and the
[worked construction](clock-reader.md) supply positive examples.

Conservation of spectral moments is standard in perfect state transfer,
including [Godsil](https://arxiv.org/abs/1011.0231). The exact idle
interval obstructions of [Miyadera, Theorem 1](https://arxiv.org/abs/1505.03707)
and [Woods and Horodecki, Proposition 3](https://arxiv.org/abs/1912.05562)
have different hypotheses. Here there is no idle interval. The candidate
addition is the single-time leaf constraint extracted from the moments.
No priority or general no-go for autonomous measurement is claimed.
