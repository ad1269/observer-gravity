# T14 · How local can a conserving probe of quantum dynamics be?

**O01 and P02, finite analytic results for review.** No commuting
Hamiltonian assumption. [T12](operator-history.md) recovered dynamics
from an exactly verified permutation of energy labels. Here a
noncommuting model gives both a positive inverse and an obstruction.
Even if a signal identifies every coupling, an apparatus restricted
to proper patches may have zero ability to acquire it by energy exchange.

## 1. Define the target independently of the reader

Use [A01–03, A13–15](../assumptions/) and a prescribed unitary $F$.
Remove the common drift. Define the energy components and the time
average of the conjugation channel by

$$
F_\omega=\sum_{E'-E=\omega}P_{E'}FP_E,\qquad
F(t)=e^{itH}Fe^{-itH}=\sum_\omega e^{it\omega}F_\omega,
$$

$$
\Phi_F(\rho)=\lim_{T\to\infty}T^{-1}\int_0^T F(t)\rho F(t)^\dagger dt
=\sum_\omega F_\omega\rho F_\omega^\dagger .
$$

$P_E$ projects onto the whole eigenspace. The limit follows by finite
Fourier averaging. This is a specific time-covariant channel. An
unconstrained implementation of $F$ on coherent inputs is a different
target. No physical infinite waiting step is required below.

**Exact criterion.** A single conserving contact on $R$ plus apparatus,
with a pure ready state of energy $b$ and unrestricted neutral memory,
realizes $\Phi_F$ after discarding the apparatus iff

1. the entire orbit $F(t)$ is supported on $R$, and
2. $b-\omega$ is available for every nonzero component $F_\omega$.

Necessity also holds for any sequence with touched union $R$.
Sufficiency uses a joint gate on $R$.

**Necessity and error witness.** Every Kraus operator obtained by
resolving the apparatus output in an energy basis at $k$ is supported
on $R$ and obeys $[H,A]=(b-k)A$. For each frequency let
$\mathcal L_\omega$ be this linear space of supported eigenoperators,
set to zero for a missing level. Vectorize with normalized inner
product $\langle A,B\rangle=\mathrm{Tr}(A^\dagger B)/d$ in source
dimension $d$. Different frequencies are orthogonal since
$\mathrm{ad}_H$ is self-adjoint in this inner product. The normalized
Choi state of any achievable channel $\Psi$ is supported in
$\bigoplus_\omega\mathcal L_\omega$. The target Choi state is
$\sum_\omega |F_\omega\rangle\langle F_\omega|$ in vector notation.
Project onto the orthogonal complement on a maximally entangled test
input. The resulting discrimination bound is

$$
\tfrac12\|\Phi_F-\Psi\|_\diamond
\ \ge\ \sum_\omega \mathrm{dist}_2(F_\omega,\mathcal L_\omega)^2 .
$$

This test is a channel norm witness, not a free local measurement.
At zero error every component belongs to its required space.
Fourier averaging proves the equivalence of component support and
orbit support. Moreover the target Choi block at each frequency has
rank at most one, so even without specifying a dilation the CP map at
each outgoing energy is fixed to $\rho\mapsto F_\omega\rho F_\omega^\dagger$.

**Construction.** Add a neutral flag. Write $V$ for appending
$|b,0\rangle$. Define

$$
W=\sum_\omega F_\omega\otimes |b-\omega,1\rangle\langle b,0|,
\quad P=W^\dagger W=VV^\dagger,\quad Q=WW^\dagger,\quad
U=W+W^\dagger+I-P-Q.
$$

Trace preservation gives $\sum F_\omega^\dagger F_\omega=I$.
The two projections are orthogonal by the flag. Thus $U$ is a
self-adjoint unitary that swaps the two subspaces, commutes with
$H+K$ term by term and is supported on $R$ plus apparatus.

## 2. When does the echo close?

Write $\mathcal P_H(X)=\sum_E P_E X P_E$ and $B(t)=F^\dagger F(t)$.
For **every** exact dilation in this class the characteristic operator
and squared reset error on a maximally mixed input are

$$
M(t)=V^\dagger U^\dagger e^{it(b-K)} U V
=\sum_\omega e^{it\omega}F_\omega^\dagger F_\omega
=\mathcal P_H(B(t)),
$$

$$
d^{-1}\|(I-VV^\dagger)U^\dagger e^{it(b-K)} U V\|_{\rm F}^2
=1-\|M(t)\|_2^2
=\|B(t)-\mathcal P_H(B(t))\|_2^2 .
$$

Here the Frobenius norm on the left is unnormalized and the 2-norm
on the right uses normalized trace. The first line follows by resolving
energies or pinching away unequal incoming energies. The second follows
from two orthogonal decompositions and unitarity. Thus the echo
returns every vector exactly for all $t$ iff

$$
[H,F^\dagger H F]=0 .
$$

Indeed, differentiate $[H,B(t)]=0$ at zero for necessity. Conversely
$B(t)=e^{itF^\dagger HF}e^{-itH}$ then commutes with $H$. For T12
the matched flip is an example. An arbitrary label-correct flip can
also dephase within a frequency block, so T12 proves its echo directly
without assuming that channel equality. Failure of this echo does not
rule out other synthesis protocols.

## 3. A tree forbids exchange through every proper contact

Let the interaction graph be **any finite tree**, including a path,
with real $h_i,J_{ij}$ all nonzero, of either sign and with arbitrary
coincidences. Take

$$
H=\sum_i h_i X_i+\sum_{\{i,j\}\in E}J_{ij}Z_iZ_j .
$$

**Theorem.** If $U$ omits even one physical site and $[U,H+K]=0$,
then $[U,H]=[U,K]=0$ separately. In a sequence the omitted site may
change at every step. Even if the touched union covers everything,
the net apparatus energy cannot change. This imposes no dimensional
or spectral restriction on the finite apparatus. It does not imply
every neutral record is blind.

**Proof.** Root the tree at any omitted site. Order layers as the
root field, the bonds to depth one, the fields at depth one, the
bonds from one to two, the fields at depth two, and so on. $U$
commutes with the first layer by support. Suppose it commutes with
all layers through $D$, and subtract those layers from $H+K$ to
obtain $R$. Then $U$ commutes with $D$, $R$ and every polynomial
in $\mathrm{ad}_D^2$ applied to $R$.

Each Pauli term $T$ of the next layer anticommutes with **one** term
$wP$ of $D$ and commutes with every other term there. Indeed each
child has a unique parent, and each outgoing bond meets one parent
field. The terms within $D$ commute, hence
$[D,[D,T]]=4w^2 T$. Deeper terms and $K$ commute with $D$. With
$A$ the set of distinct positive values $4w^2$ in $D$, put

$$
p(z)=1-\prod_{a\in A}(1-z/a).
$$

Then $p(\mathrm{ad}_D^2)R$ is exactly the next layer. Induct through
all layers and subtract their sum to get $[U,K]=0$. No separation
of equal individual bond strengths was used. In particular the
conclusion is singular at a vanishing field or bond. The coefficients
also warn against treating this as a uniform small-defect theorem.

**Small counterexample to extending the rule to connected graphs.**
On the uniform square $0$–$1$–$3$–$2$–$0$ with fields and couplings
one, let $P_s$ project onto the singlet of sites $1,2$. It annihilates
$X_1+X_2$ and $Z_1+Z_2$ on both sides, so it reduces $H$ to $X_0+X_3$.
Then $A=P_s|+\rangle_{3,x}\langle-|$ has $[H,A]=2A$. The partial
isometry $A\otimes|0\rangle\langle2|$ and its adjoint swap equal
total energies. Complete by identity on the complement. This is
a three-site contact omitting site 0, and it changes battery energy.
For the omitted root the final child has two parents. The two
contributions cancel on the singlet. This example rules out the
proposed inference from connectivity alone.

## 4. An edge spin whose record identifies the chain

Take an open $n$-spin path, $n\ge2$, and $F=Z_1$ (sites numbered
from 1). All fields and bonds are nonzero. In order, the orthonormal
Pauli strings

$$
a_j=X_1\cdots X_{j-1}Z_j,\qquad b_j=X_1\cdots X_{j-1}Y_j
$$

span an invariant subspace of $\mathrm{ad}_H$ with $F=a_1$.
A field couples $a_j,b_j$ and bond $j$ couples $b_j,a_{j+1}$.
This follows by anticommuting the last Pauli through the term, with
two sign changes cancelling on earlier bonds. Rephase this path
basis successively to make the Hermitian tridiagonal matrix real
with zero diagonal and positive off-diagonals

$$
2|h_1|,\ 2|J_{12}|,\ 2|h_2|,\ \ldots,\ 2|h_n|.
$$

No eigenvector vanishes at the first coordinate, by the recurrence.
The spectrum is simple since a degenerate eigenspace would have a
vector vanishing there. The determinant at size $2n$ is
$(-1)^n\prod_j(2h_j)^2$ by expansion, so none of the $2n$ frequencies
is zero. They are exactly the frequencies of $F$, even if the full
operator space has additional degeneracies.

Three consequences follow.

1. The channel needs exactly **$2n+1$ distinct battery energies**
   including the ready energy. One full-chain gate with the flag
   suffices. Every sequence of proper contacts is at **half diamond
   distance one** from the target. By the tree theorem all its Kraus
   operators commute with $H$, orthogonal to every target component.
   Even the level records alone have disjoint supports in the two
   implementations. At zero transverse fields the prescribed $Z_1$
   itself is a legal singleton unitary and no level change is needed.
2. For a maximally mixed input the signed battery probabilities are
   $p_\omega=\|F_\omega\|_2^2$, precisely the squared first components
   of the normalized eigenvectors. Thus one setting, repeated to
   determine this distribution, gives the entire endpoint spectral
   measure. Orthogonalize $1,x,\ldots,x^{2n-1}$ against
   $\sum p_\omega\delta_\omega$, with positive leading coefficients.
   Multiplication by $x$ in this basis gives the above Jacobi matrix.
   Indeed each successive power applied to the first coordinate
   reaches one new coordinate with positive coefficient. This recovers
   every coupling magnitude in order, up to local changes of axes.
   The same measure gives the infinite-temperature autocorrelation
   $\tau(F^\dagger F(t))=\sum p_\omega e^{it\omega}$.
3. This information does **not** make the echo a coherent gate.
   $F^\dagger H F=H-2h_1 X_1$ fails to commute with $H$ due to
   $J_{12}$. Section 2 gives strictly positive leakage for all
   sufficiently small nonzero $t$.

These statements assume the path family and probe, exact spectral
resolution, and an available calibrated dilation for the positive
experiment. The constructed apparatus already uses all frequencies.
The inverse is an identifiability statement from ideal records, with
no claim of efficient estimation for nearby or low-weight lines.
The tree obstruction is about exact conservation at each contact.
It is compatible with finite-speed propagation and ordinary end-site
spectroscopy using external pulses.

## Reproduction and related work

Run **python check.py orbit_channel**. [The script](../simulations/orbit_channel.py)
checks 26 layer projections at all five roots of a branching tree
by rational arithmetic. It checks the square swap as an integer
matrix identity. For fields $(2,-3,2,1)$ and bonds $(1,-2,3)$ it
diagonalizes the full spin Hamiltonian, groups gaps at $10^{-9}$,
constructs a 288-dimensional unitary and reads its actual levels.
The retained gaps and their separations exceed $10^{-2}$ in absolute
value. The reconstructed magnitudes have maximum error below
$5\times10^{-14}$ in this run. The root mean square echo leakage
is 0.449129 at $t=0.321$. Tolerance $2\times10^{-10}$, deterministic.
[Lean](../formal-proofs/ObserverGravity/Shell.lean) proves the algebraic
induction from shell certificates and a noncommuting matrix example.
The tree-specific certificate, norm statements and inverse are analytic.

* [Janzing](https://arxiv.org/abs/quant-ph/0407144) decomposes covariant
  operations by exchanged energy. [Faist, Berta and Brandão, Lemma 7.2](https://doi.org/10.1007/s00220-021-04107-w)
  give covariant dilation. Section 1 specializes standard tools to a
  prescribed patch, battery and target.
* [Burgarth et al.](https://arxiv.org/abs/0805.3975) propagate control
  on graphs. [Aguilar](https://arxiv.org/abs/2612.17690) studies
  obstructions to exact thermalization by local dissipators. The
  separate conservation statement above concerns individual unitaries
  on a specific family, including symmetric couplings, with no
  thermalization or genericity hypothesis.
* [Yates, Abanov and Mitra](https://arxiv.org/abs/2009.00057) use
  edge-mode operator recursions. [Sone and Cappellaro](https://arxiv.org/abs/1609.09446)
  already study transverse Ising identification from one probe.
  We do not claim the path inverse as new. The strongest candidate
  contribution for independent review is the tree theorem with its
  square counterexample and its consequence for the physical cost
  of a frequency-resolved edge probe. Priority is unestablished.
