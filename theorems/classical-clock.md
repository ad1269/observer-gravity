# T43 · Three classical writes test a common modular clock

**R2c, A44–46.** The answer is **no** for the two prescribed quantum
marginals, even if the only interventions measure and reprepare ordinary
bits. Three write rules with 16 exact event probabilities suffice. We
make no minimality claim. A different conclusion holds if only records
are prescribed. See [T44](classical-history.md) for a faithful model
reproducing every shared classical history.

## 1. Statement and protocol

On each ordered triple $OBC$, $O=A,E$, take the equal-sign chiral
state of [T41](modular-gluing.md),

$$
R|o,b,c\rangle=|c,o,b\rangle,\quad D=i(R-R^\dagger)/\sqrt3,\quad
\rho=\frac{e^{-hD}}{4(1+\cosh h)},\qquad h>0.
$$

Suppose $\Omega>0$ is a normalized state on $ABCE$ and optional finite
spectators. Compare the output probabilities for $\rho^{is}$ with
those for $U(s)=\Omega^{i\lambda s}$, where $\lambda>0$ is common to
all experiments. Apply a write to a fresh reference state before
evolving. Keep the logarithm of that reference fixed. Times are
dimensionless. R2c sets $h=1$, where faithful extensions of the two
triples exist. The argument covers any $h>0$.

We first assume just the **initial $BC$ probabilities** of $\rho$.
Suppose the following data also match. Take $T=2\pi/(3h)$ and
$\tau=T/\sqrt2$. Order the recorded bits as $BC$. Each probability
is unconditional, with no side record of the writer's input.

| Write | Event | Times | Count |
|---|---|---|---:|
| Reset both bits to 00 | 11 | $\tau+jT$, $j=0,1,2$ | 3 |
| Measure both, keep 10, replace every other input by 11 | $C=1$, then 00, then $B=1$ in separate trials | $T,2T,3T$ respectively | 3 |
| Same rule | 00 | $\tau+jT$, $j=0,1,2$ | 3 |
| Same rule | 00 | $2T+k\tau$, $k=2,3,4$ | 3 |
| Measure $B$ and write its value back, leaving $C$ alone | 00 | $2T+k\tau$, $k=1,2,3,4$ | 4 |

Call the second rule $f$ and the last rule $\mathcal D_B$. The last
rule is a nonselective measurement. It preserves the bit value but
can destroy coherence. It differs physically from doing nothing.
The two-port rules have Kraus operators $|f(x)\rangle\langle x|$.
All three rules belong to the 264 deterministic functions in R2c.
Every allowed stochastic rule is a mixture of deterministic ones.

**Conclusions.** These data force $\lambda=1$ and an upper bound on
a pair of quantum coherences in the unobserved state. Both full
triple marginals cannot equal $\rho$. Exact agreement on any time
interval would give the listed equalities by finite-dimensional
analyticity. The finite test avoids analytic continuation. It still
requires exact probabilities and exact timing, including an irrational
ratio. It provides no uniform tolerance to experimental error.

## 2. The sharp readings force a hidden bit

Write $B,C$ for the projectors for value one at those ports. Let
$X(s)=U(s)^\dagger XU(s)$, $V=U(T)$ and $P_{bc}$ be the joint
outcome projectors. Locally $U(T)$ is $R$ up to phase. The state
after $f$ has support exactly $B=1$. Indeed the outputs 10 and
11 both occur, and each has a positive definite exterior block
by faithfulness. The sharp readings at $T,3T$ therefore give

$$
C(T)=B,\qquad B(3T)=B
$$

by equal dimensions of the source and target subspaces. It follows
that $C(3T)=C$. Put $F=B(T)$. Taking time translates of $[B,C]=0$
proves that the three bits commute pairwise and that their values
evolve at one step by $(B,C,F)\mapsto(F,B,C)$. The hidden $F$ can
act on all systems. We have assumed no identification with $A$ or $E$.

Let $M$ be the projector for majority zero in the three bits and
$L$ that for 000. The three translates of the range of $P_{00}$
span $M$, and the translates of the range of $P_{11}$ span its
complement. The triple never sends 00 to 11 because $D$ conserves
total bit count. By full support of the reset on $P_{00}$ the
three zeros give $P_{11}U(\tau)V^j P_{00}=0$ for $j=0,1,2$.
Thus $U(\tau)M$ (as a subspace) is orthogonal to $P_{11}$ and,
by invariance under $V$, to every translate. It equals $M$.
Since $M$ commutes with $V^3$ and $U(\tau)$, it commutes with
$K=-\lambda\log\Omega$. Indeed two different energies cannot
have matching phases at both $3T$ and $\tau$.

The elementary counting identity is

$$
\sum_{j=0}^2 P_{00}(s+jT)=M+2L(s).
$$

After $f$ the initial 000 probability vanishes. In the local model
the sum stays constant. At zero its three terms are $0,0,p$ where

$$
p=\frac{1+2\cosh h}{12(1+\cosh h)}
$$

is the weight of each one-excitation basis vector. The final term
is the measured probability at $2T$ (index $j=2$, with the only
nonzero contribution). By the $f$ readings the global sum is also
$p$ at both $0$ and $\tau$. Consequently $L(\tau)$ has zero
probability after $f$. Its range is orthogonal to $B=1$, and
therefore to all three translates since it is $V$-invariant.
Their span is the complement of $L$, giving $L(\tau)=L$. The
same irrational-time argument proves $[K,L]=0$.

Hence $S=M-L$, the sector with exactly one excitation, is invariant.
Within it let $P$ mark the excitation at $B$. The three translates
of $P$ partition $S$. We have $P_{00}(2T)=L+P$.
On restriction to $S$ the state after $f$ is exactly $P\Omega P$.
Only the branch 10 can enter this sector, and that branch is
reprepared unchanged. Thus $\langle P\rangle_\Omega=p$ by the
$2T$ reading. The initial pair fixes
$q=\langle L\rangle_\Omega=\langle P_{00}\rangle_\Omega-p=
1/[4(1+\cosh h)]$.

## 3. A two-time quantum correlation from classical probabilities

Denote the 00 probabilities at $2T+s$ after $f,\mathcal D_B$ by
$r(s),d(s)$ respectively. On $S$, measuring $B$ dephases between
$P$ and $S-P$. The state is block diagonal across the conserved
sectors. Expanding that dephasing gives

$$
r(s)=\mathrm{Tr}\,P\Omega P\,P(s),\qquad
d(s)=q+p-2G(s)+2r(s),\qquad
G(s)=\mathrm{Re}\,\mathrm{Tr}\,\Omega P P(s).
$$

Thus $G(s)=(q+p+2r(s)-d(s))/2$. Nothing is conditioned on a
discarded measurement. The shift $2T+\tau$ in the third row of
the table also supplies $r(\tau)$. The local formula, from the
three Fourier modes on $S$ with weights proportional to $e^h,1,e^{-h}$,
is

$$
G_0(s)=\frac p3+\frac{2p}{3}\big[(1-b)\cos(hs)+b\cos(2hs)\big],
\qquad b=\frac{\cosh h}{1+2\cosh h}.
$$

**Why four samples suffice.** In a joint eigenbasis of $\Omega$
and $K$, $G$ has nonnegative cosine weights. A pair of different
energies has weight $(p_i+p_j)|P_{ij}|^2$ with $p_i,p_j$ the
state eigenvalues. Since $P$ commutes with $V^3$, every frequency
is an integer multiple of $h$. For each energy projector $J$
inside $S$, sandwiching $\sum_{j=0}^2 P(jT)=S$ gives $JPJ=J/3$.
Hence the zero-frequency weight is $\mathrm{Tr}(\Omega S)/9=p/3$.
The total mass is $G(0)=p$.

Remove that constant and push the remaining weights to
$x=\cos(\omega\tau)$. The samples $G(k\tau)$ for $k=1,\ldots,4$,
together with the total mass, fix the first five Chebyshev moments
of degrees zero through four. In particular they fix the integral of

$$
(x-\cos(h\tau))^2(x-\cos(2h\tau))^2 .
$$

It is zero locally, so positivity leaves only the two displayed
roots. Irrationality makes the map from positive multiples of $h$
to $x$ injective. Total mass and the first moment now identify
both weights. This proves $G=G_0$ for every time.

## 4. Calibration and contradiction

The imaginary part of $\mathrm{Tr}\,\Omega P P(s)$ has the same
positive-frequency weights multiplied by
$\tanh(\omega/(2\lambda))$, with sine replacing cosine, up to a
common sign. This follows from the eigenvalue difference divided
by the sum. The projectors $P,P(T)$ are orthogonal. At $T$ the
two sines are opposite, so

$$
\frac{1-b}{b}=\frac{\tanh(h/\lambda)}{\tanh(h/(2\lambda))}
=\frac{2}{1+\tanh^2(h/(2\lambda))}.
$$

The right side is strictly increasing in $\lambda$ and equals
the left side at one. Hence the global rate is one.

Now impose the two **full** triple marginals. Since
$P_{00}(2T)=L+P$, its stationary autocorrelation equals $q$ plus
the complex autocorrelation just determined. At unit rate the
Fourier weights are exactly the spectral weights of $P_{00}$ for
the modular operator (up to the common choice of frequency sign).
Apply [T42 §3](global-clock.md) to $P_{00}$, which only needs its
spectral measure and works for a projector of any norm.
For clarity, inclusion $J$ of either triple preserves the inner
product $\mathrm{Tr}\,\sigma X^\dagger Y$ and compresses
$\Delta_\Omega:X\mapsto\Omega X\Omega^{-1}$ to $\Delta_\rho$.
The spectral weights give equal norms for all powers acting on
$P_{00}$. Project the next power onto the triple and use equality
of norms to remove its orthogonal component. Induction, then finite
polynomial interpolation of the time evolution, give equality of
the entire embedded trajectory with each triple's. At $T$ this says

$$
\mathbf1_{A=0}\mathbf1_{B=0}=P_{00}(T)=
\mathbf1_{E=0}\mathbf1_{B=0}.
$$

The two sides differ on a basis vector with $B=A=0,E=1$.
The contradiction uses no measurement of these outer bits.

## 5. How much coherence must a successful simulator give up?

There is a second proof yielding a quantitative constraint. Keep
only the initial $BC$ distribution and the 16 exact probabilities.
Let $X=\langle00|_{BC}\Omega|10\rangle_{BC}$ on the exterior, and
$\alpha=\langle100|\rho|010\rangle$ in order $OBC$. Then

$$
\|X\|_1=|\alpha|=p\sqrt{6b-2}.
$$

**Derivation.** Only the one-excitation sector can contribute to
this block. The all-zero sector has no 10 component and the other
majority has no 00 component. Decompose $S$ by the phase of $V^3$.
Within one such eigenspace the three positions have equal rank.
Transport a basis around the cycle with $V$, removing one cube
root of the common phase per step. In this basis $V$ is the cyclic
shift times a scalar, with an identity on the multiplicity space.

In the Fourier basis of the shift, $K$ has three Hermitian blocks.
The energies are $a+nh$ for a common offset $a$, and each residue
class of $n$ modulo three labels one Fourier block. Write $E_n$ for
the corresponding eigenspace in the common multiplicity space.
In this basis $P$ connects any two Fourier modes by a scalar of
modulus $1/3$ times identity. The positive spectrum of $G$ therefore
forces $E_i\perp E_j$ for $|i-j|>2$. Each residue class separately
resolves the whole multiplicity space.

Take a unit vector at the lowest occupied level $n$. In the other
two Fourier blocks it can only belong to levels $n+1,n+2$, one
per residue, by orthogonality and completeness. Remove its span
from all three blocks and repeat. Thus the sector decomposes into
three-level systems with consecutive energies. Equivalently the
orthogonal increments of $\mathrm{span}\{E_j:j\le n\}$ lie in
$E_n,E_{n+1},E_{n+2}$, as in the Lean proof. No simultaneous
diagonalization of unrelated blocks was assumed.

At the calibrated rate, each such system has relative weights
$e^h,1,e^{-h}$. In position space its off-diagonal magnitude divided
by its diagonal is

$$
\frac{|e^h\zeta+1+e^{-h}\bar\zeta|}{1+2\cosh h}
=\sqrt{6b-2},\qquad \zeta=e^{2\pi i/3}.
$$

Permutations of the three weights preserve the magnitude. The
position bases at the two ends of the block may differ. They
are isometries on orthogonal channels, so singular values add
in the trace norm. The diagonals sum to $p$. This proves the formula.

Let $\alpha_A,\alpha_E$ be the two actual marginal entries in the
same convention as $\alpha$. Pair $X$ against the sum of the two
outer lowering operators $|0\rangle\langle1|$, with independent
phases to align the traces. Its operator norm is $\sqrt2$ (phases
are removed by diagonal unitaries). Trace duality gives

$$
|\alpha_A|+|\alpha_E|\le\sqrt2|\alpha|.
$$

At least one entry must differ from its target by
$(1-1/\sqrt2)|\alpha|$ or more, about **0.02022** at $h=1$.
This is a mismatch of hidden marginal entries under **exact** data
agreement. It is not a noise threshold for the classical readings.

## 6. Scope and reproducibility

* [ClassicalBits.lean](../formal-proofs/ObserverGravity/ClassicalBits.lean)
  verifies the counting, branch and dephasing identities on joint
  bits. [ClassicalSpectrum.lean](../formal-proofs/ObserverGravity/ClassicalSpectrum.lean)
  verifies the common energy layers and their decomposition from
  completeness, elementary orthogonality and projection hypotheses.
  Sharp transfer, the finite moment inference, calibration, the
  analytic operator lift and the norm estimate remain outside Lean.
* [modular_classical.py](../simulations/modular_classical.py) checks
  the cosine polynomial, thermal factors and lowering norm
  symbolically. It reconstructs the 16-event witness at $h=1$.
  For the explicit T41 full-rank mixture the maximum absolute
  event discrepancies at rates $0.6,1,1.4$ are about $0.271,0.347,0.336$.
  No optimization or statistical inference is used.
* The writer needs up to two measured bits and the ability to
  replace them. A reversible implementation must retain displaced
  information somewhere. Registers for the rule, outcomes, timing
  and repeated preparations are external resources. No energy,
  physical time unit or autonomous implementation is inferred.

Related work on [perfect state transfer](https://arxiv.org/abs/1310.3885),
[oriented cycles](https://arxiv.org/abs/2301.01473) and
[operational classicality](https://arxiv.org/abs/1905.03018)
motivates the distinctions. We test simultaneous realizability by
a state's own modular flow, not whether all sequential statistics
admit a noninvasive classical explanation. The finite witness and
coherence constraint are proposed results pending independent review.
