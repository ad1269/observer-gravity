# T17 · Exchange with a vanishing gate defect on a long path

**O01c, analytic argument for review.** Return here to the
[original gate experiment](../open-problems/O01.md), **not** the
time-independent clock model. The source is the length-$n$ open
transverse Ising path with fields and bonds one. Battery levels are
0 and 2, initially 2. Any finite neutral memory, common waits and
one proper patch per contact are allowed. For discharge probability
at least $1/4$ on the maximally mixed source, let $d_n(1)$ be the
infimum of $\sum_a\|[H+K,U_a]\|$ (operator norm).

For $n\ge2$ and $r=\lfloor(2n-1)/3\rfloor$ we have

$$
0<d_n(1)\le \pi\sqrt2\sin\!\left(\frac{\pi}{2(r+1)}\right).
$$

In particular $\inf_n d_n(1)=0$. Requiring a common bound on the
number of sites touched **per contact** instead gives a strictly
positive lower bound uniform in $n$. Neither result is a lower
bound on the cost of a generator permanently attached at one site.

## A wave packet with the correct battery energy

Use $e_j=(-i)^{j-1}\gamma_j$ and the Majorana recurrence from the
[clock example](clock-reader.md). For any real vector $v$ write
$A(v)=\sum_{j=1}^{2n}v_j e_j/\sqrt2$. Define for $0\le k<r$

$$
s_k=\sqrt{\frac2{r+1}}\sin\frac{\pi(k+1)}{r+1},\qquad
v_{3k+1}=v_{3k+2}=(-1)^k s_k/\sqrt2 .
$$

Set all remaining entries to zero. The last nonzero string is indexed
by $3r-1\le2n-2$, so site $n$ is untouched. The squared vector norm
is one with equal even and odd mass. Therefore $A=A(v)$ satisfies
$A^2=0$, $A^\dagger A+AA^\dagger=I$. The commutator residual
$[H,A]-2A=A(R)$ has coefficients $R_j=2(v_{j-1}+v_{j+1}-v_j)$,
with zeros beyond the ends. Only $R_{3k}$ for $1\le k\le r$ survive:

$$
R_{3k}=\sqrt2(-1)^{k-1}(s_{k-1}-s_k),\qquad s_r=0 .
$$

Including the missing left difference from zero only increases the
sum of squares. The Dirichlet sine recurrence
$s_{k-1}+s_{k+1}=2\cos(\pi/(r+1))s_k$ with $s_{-1}=s_r=0$
gives $\|R\|_{\ell^2}\le 2\sqrt2\sin(\pi/(2(r+1)))$.
The Majorana anticommutator
$\{A(R),A(R)^\dagger\}=\|R\|_{\ell^2}^2 I$
converts this directly to an **operator-norm** upper bound.

## From approximate mode to a physical transition

Let $W=A\otimes|0\rangle\langle1|+A^\dagger\otimes|1\rangle\langle0|$
and take the single gate $U=e^{-i\pi W/2}$. Then $W^3=W$.
The discharged block is $-iA$, so the probability on the maximally
mixed source is $\tau(A^\dagger A)=1/2$ with $\tau$ normalized trace.
The retained block is $AA^\dagger$. Tracing out the battery gives
$2AA^\dagger/2^n$ on the source. The mean source gain is exactly one:

$$
2\tau(HAA^\dagger)=\tau(A^\dagger[H,A])
=2\tau(A^\dagger A)+\tfrac12 v\cdot R=1 .
$$

Here $H$ is traceless and $v,R$ have disjoint support in string index.
Mean balance on this input alone would miss the worst-case defect.
The latter obeys
$\|[H+K,U]\|\le(\pi/2)\|[H+K,W]\|=(\pi/2)\|A(R)\|$
by integration. This proves the advertised upper bound. The growing
string support and the ability to address a whole patch jointly are
essential resource assumptions. No claim of optimal $1/n$ decay.

## Bounded contacts cannot do this

For each proper patch $P$ consider
$\mathcal L_P(A)=[H,A]-2A$ on supported operators with identity
outside $P$. Its image is supported in the patch and its nearest
neighbors. Its kernel is zero. A nonzero kernel vector would give a
self-adjoint $W$ of the above off-diagonal form commuting exactly
with $H+K$, contradicting separate conservation by the
[T14 shell proof](orbit-channel.md). That proof uses only commutation
and support. It applies directly to $W$, without any mode identities.

A finite-dimensional left inverse therefore exists. Its norm after
extension by identity on any size memory is bounded by a fixed $C_P$.
Indeed expand the left inverse as a finite sum of matrix-entry
functionals times coefficient matrices. Each block-entry extraction
has norm at most one for every memory dimension. Sum the norms of
the coefficient matrices. For $|P|\le m$ there are finitely many
local incidence patterns up to relabeling because only the unit fields,
internal edges and incident edges contribute and degree is at most two.
Thus $C_m=\max C_P<\infty$ independent of $n$ and memory.

Apply this bound to the charged-to-empty block of each $U_a$. The
corresponding commutator block is precisely its image under
$\mathcal L_P$ extended to memory. Each step can increase the empty
amplitude by at most $C_m\|[H+K,U_a]\|$ by triangle inequality and
contractivity of the empty-to-empty block. Common waits preserve it.
Purifying the mixed input, the final amplitude must be at least
$1/2$. Thus summed cost is at least $1/(2C_m)$. For each fixed $n$
take $m=n-1$. The proof gives no size-independent bound as $m$ grows.

## Checks and scope

Run **python check.py tapered_mode**. [Dense tests](../simulations/tapered_mode.py)
for $2\le n\le8$ verify the full gate, omitted site, probability,
mean gain and commutator bound with tolerance $3\times10^{-10}$.
At $n=8$ the defect is 0.83588725 against an upper bound 1.14990272.
At $n=16,64,256,1024,4096$ only the coefficient identities and
bounds are checked. The last bound is 0.00255542. There is no
4096-spin dense simulation. No random draws.

[Kim et al.](https://arxiv.org/abs/1410.4186) minimize local commutator
norms in a slow-operator problem. [Yates et al.](https://arxiv.org/abs/2009.00057)
use the edge operator recurrence. Here the target frequency is nonzero,
the defect is in operator norm, and a normalized fermionic mode makes
the transition probability independent of patch size. The specific
finite-battery comparison is for review. It does not equate summed
commutator defect with work or supply an autonomous clock.
