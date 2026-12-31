# T41 · Can two modular clocks share a pair of qubits?

**R1/R3 · Compatibility under A44.** Take four named qubits $A,B,C,E$.
Use $E$ for the fourth qubit to keep $D$ for the chirality operator of
[T39](modular-route.md). For an ordered triple $i,j,k$, write
$P=\mathrm{SWAP}_{ij}$, $Q=\mathrm{SWAP}_{jk}$, $R=PQ$ and

$$
D_{ijk}=i(R-R^\dagger)/\sqrt{3},\qquad
\rho_h=\frac{e^{-hD_{ijk}}}{4(1+\cosh h)}.
$$

Given $h\ge0$, prescribe $\rho_h$ on $ABC$. Prescribe either $\rho_h$
or $\rho_{-h}$ on $BCE$. The common $BC$ marginal agrees exactly in
both cases. Does a single density matrix realize both triples?

| Orientation on the shared labels $B,C$ | Existence of a four-qubit state |
|---|---|
| Same | Exactly when $\cosh h\le 2+\sqrt5$ |
| Opposite | Every finite $h$ |

In the first row, equality forces a singular extension. Strict feasibility
in either row permits a faithful extension. Orientation refers to a fixed
identification of the two common factors, since $BCE$ is a cyclic ordering
of $EBC$. Changing their order in just one triple exchanges the two tests.
There is no time parameter, metric, interaction schedule or Hamiltonian.
This tests compatibility of the states. Consistency of actual observer
operations would impose additional requirements.

## Reduction to spin sectors

Let $c=\cosh h$, $s=c/[2(1+c)]$, $d=-\tanh(h/2)$ and $y=4s-1=d^2$.
The triple has singlet probability $s$ on each pair and mean chirality
$d$. In fact its matrix is

$$
T(s,d)=\frac14[(1-2s)I+(4s-1)D^2+dD].
$$

The formula follows from multiplicities $4,2,2$ for $D$ at $0,+1,-1$
and $D^2=I-(P+Q+\mathrm{SWAP}_{ik})/3$ on qubits. We keep $d$ and $y$
independent when verifying extensions below.

Couple the two outer spins $AE$ and two middle spins $BC$ separately.
Let $O,F$ project on their respective triplets, so $M=O(I-F)$ and
$N=(I-O)(I-F)$ have ranks three and one. For spin operators $S=\sigma/2$,

$$
X=(S_A+S_E)\cdot(S_B+S_C)=-2T_0-T_1+T_2 ,
$$

where $T_j$ projects on total spin $j=0,1,2$ in the triplet times triplet
sector $OF$ and has rank $2j+1$. This follows by adding spins, or by
using $S_i\cdot S_j=\mathrm{SWAP}_{ij}/2-I/4$ and the projectors

$$
T_0=OF(X^2-I)/3,\quad T_1=-OF(X+2I)(X-I)/2,\quad
T_2=OF(X+2I)(X+I)/6.
$$

The four outer-to-middle pair marginals fix $\langle X\rangle=1-4s=-y$.
Let $D_1=D_{ABC}$, $D_2=D_{BCE}$,
$L=D_1+D_2$, $H=N(D_1-D_2)T_0+T_0(D_1-D_2)N$. The needed identities are

$$
L=MLT_1+T_1LM,\qquad L^2=\frac83(M+T_1),\qquad H^2=4(N+T_0).
$$

For example $L$ is a scalar under common rotations, symmetric on $AE$
and odd on $BC$. This leaves only the indicated spin-one blocks.
The displayed identities, including their constants, follow by multiplying
the stated swap matrices. [Exact code](../simulations/modular_gluing.py)
checks them and the marginal identities below using symbolic arithmetic.

## Same orientation

**Necessity.** Set $p=\langle T_1\rangle$. From the spectrum of $X$,

$$
p\le 2(1-s)-y .
$$

Indeed, $2F+X-T_1$ is positive. Since $\langle M\rangle\le s$,
Cauchy–Schwarz for the two off-diagonal blocks gives

$$
2|d|=|\langle L\rangle|\le 2\sqrt{(8/3)sp}.
$$

Thus $3y/(8s)\le 2(1-s)-y$, equivalent to $16s^2-4s-1\le0$, or
$c^2-4c-1\le0$. No symmetry of the extension was assumed. At equality
$\langle M\rangle=s$, so $\langle N\rangle=0$, ruling out full rank.

**Sufficiency.** Define $p=3d^2/(8s)$, $u=(1-s+y-2p)/3$,
$v=1-s-p-u$ and take

$$
\Omega_+=sM/3+pT_1/3+dL/8+uT_0+vT_2/5 .
$$

This has trace one. Positivity of the coupled spin-one blocks follows
from $sp/9=d^2/24$. Positivity of $u,v$ in the weak sense requires
$p\le3s/2$ and $p\le2(1-s)-y$. The first follows from
$4s^2-y=(2s-1)^2$, the second is the threshold just proved.
Tracing over either outer qubit gives $T(s,d)$ in the stated order,
by direct substitution of the projectors. This trace identity holds
for arbitrary $p,s,d$ with $y=4s-1$.

## Opposite orientation

Take

$$
\Omega_-=s(N+T_0)+dH/4+(1-2s)T_2/5.
$$

The two coupled singlets have eigenvalues $s\pm d/2$.
They are nonnegative by the same square identity. The remaining
weight $1-2s$ is nonnegative. Tracing over $E$ gives $T(s,d)$ and
over $A$ gives $T(s,-d)$, again directly from the matrices.
The sign change allows the coherent part to use a different pair
of spin sectors.

**Faithful realizations.** In the strict interior replace $s,d$ in the
formula for either extension by $s'=(s-\epsilon/4)/(1-\epsilon)$ and
$d'=d/(1-\epsilon)$, retaining $y'=4s'-1$. For the first formula
use $p'=3(d')^2/(8s')$. The strict inequalities for $u,v$ or for
$s\pm d/2$ and $1-2s$ persist at small positive $\epsilon$. The
off-diagonal spin-one determinant in the first construction stays
zero by definition. The partial traces are linear in $s',d'$.
Mixing this new state with weight $\epsilon$ of $I/16$ therefore
restores exactly the prescribed triples and supplies full rank.

## R2a · Does agreement survive a new record on the overlap?

State compatibility alone allows both signs at small $h$. Change one
rule. Require the two charts to predict the same experiment on $BC$,
even after a fresh write. In each chart, allow any trace-preserving
operation on $BC$, then apply its triple modular unitary calibrated
**before** the write, then read $BC$. Compare on an interval of
positive modular parameters starting at zero, allowing constant
positive rescalings. The word "chart" denotes one triple's proposed
description. The two candidate evolutions are being compared as
predictions, not run successively on the same sample.

**The same-sign charts agree for all such tests** at equal rates.
One is just the other with the discarded outer factor renamed. For
opposite signs and $h>0$ a single reset detects failure, even allowing
different positive rates.

Order either triple as (outer, $B,C$). Set $B$ to the $Z$ eigenstate
of sign $b=\pm1$, retaining the outer-$C$ marginal. Write $\theta$
for $h$ times the positive modular parameter and consider the chart
with action $e^{-i\theta D}$. The response is

$$
\left.\frac{d}{d\theta}\langle Z_C\rangle\right|_0
= -\frac{2 b y}{3\sqrt3}.
$$

Indeed $D=\sum_{ijk}\epsilon_{ijk}\sigma_i^{\rm outer}
\sigma_j^B\sigma_k^C/(2\sqrt3)$, the untouched pair has Pauli
correlators $-y\delta_{ik}/3$, and only $j=z$ survives the reset.
Evaluate $i[D,Z_C]$. The opposite orientation gives the opposite
slope. At $\theta=2\pi/3$ the forward cycle sends the written bit
to $C$ exactly. The backward cycle sends the outer qubit there, so
the output is maximally mixed. The two predicted bit contrasts are
one and zero. [Symbolic check](../simulations/modular_gluing.py).

Consequently, demanding **both** a common state and equality of
these local predictions selects equal signs and the finite threshold
in the first row, and for more copies imposes [T41b](modular-degree.md).
Allowing one clock to run in reverse removes this sign test. The
experiment assumes an intervention menu, a shared time orientation
and access to candidate actions. We have not shown that the
four-qubit state's *own* modular flow implements either chart.

There is a danger in making agreement too strong. If the embedded
generators act equally on **every** $BC$ operator before tracing
out either outer system, their difference commutes with the full
$BC$ algebra. Expand in a traceless basis on each outer factor.
Every coefficient of a nontrivial outer basis element must then
be scalar on $BC$. Each generator is a sum of outer-only and
middle-only terms. Exponentiating gives a product state across
that cut, impossible here for $h>0$. Agreement of reduced
predictions on prepared inputs is a strictly weaker test.

## Checks, context and scope

Run **python check.py modular_gluing**. In addition to exact identities,
the script checks numerical eigenvalues at six values of $c$, including
the boundary and $c=4.4$. Negative eigenvalues of a candidate alone
could never prove incompatibility. The necessary condition does that.

The tripartite permutation algebra is standard, see
[Eggeling and Werner](https://arxiv.org/abs/quant-ph/0010096).
For the chirality operator and its cyclic unitary see
[Quantum circuits to measure scalar spin chirality](https://arxiv.org/abs/2306.14804).
The threshold and comparison of orientations are specific finite
claims for review. No priority claim. Each model supplies the factor
identifications and the triple states. A selected global clock or
spatial dimension does not follow. See [T41b](modular-degree.md)
for more copies sharing the central pair.
