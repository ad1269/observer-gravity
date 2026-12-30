# T31 · Stress from transferring a finite reference in one dimension

**Conditional construction.** A conserved count of active register
slots, a coherent contact and a mobile two-state excitation suffice
to cancel [T29's missing stress](mixed-shift.md) on prepared records.
The cancellation survives a test with two varying profiles. It fails
as an equality to the displacement of the **whole apparatus**.
No metric field, stress vertex or deformation algebra is used in
defining the hardware. A line graph, directed shifts, a density
calibration and a particular allocation of contact strength are inputs.
See [A33](../assumptions/), the [leakage bound](reference-bound.md)
and the [terminal observer](reader-history.md).

## 1 · Specify the operations before the test

Take a finite open chain of $J$ cells at labels $x_j=ja$, measured in
a chosen unit with $\hbar=1$. The parameter $a$ converts cell steps
into continuum labels. The empty ends do not connect. We work in a
single mobile excitation sector, with a two-component internal state
and an array of finite memories. This is a band experiment. It
does not derive a ground state, Lorentz invariance or a spatial
dimension. Use Pauli matrices $\sigma_x,\sigma_z$ for the excitation
and $X_e,Y_e,Z_e$ for reference qubits on **internal** links.

### A conserved reference and a single contact budget

The two $X_e$ outcomes allocate a pair of switchable slots to the
left or the right cell. With permanent slots adjusted for the
incident links the counts are

$$
 N_j=n+X_{j-1/2}-X_{j+1/2},\qquad C_j=N_j/n,\qquad
 \sum_j N_j=Jn,\quad n\ge3 ,
$$

with exterior $X=0$. Equivalently a link gives $1-X_e$ slots to
its left and $1+X_e$ to its right. A cell needs capacity $n+2$.
The bright state of a cell is the normalized uniform sum over its
active slots. The physical sector contains one excitation in these
bright states, conditional on the link settings. Equivalently a
controlled change of basis identifies it with
$\mathbb C^J\otimes\mathbb C^2\otimes(\mathbb C^2)^{\otimes(J-1)}$.
All commands below use this encoding. In particular a link flip
must also remap the neighboring bright states. This is a local
coherent operation, more demanding than flipping a classical switch.
It can be extended unitarily by completing each bright basis.
The prepared subspace $P$ further requires all references ready in
$\Omega=|0_z\rangle^{\otimes(J-1)}$. It includes all walker states.
The amplitudes of $\Omega$ are equal in the $X$ basis.

Give each link a fixed total hopping amplitude $n/(2a)$, distributed
equally and coherently over all ordered address pairs across the
contact. The matrix with entries $n/(2a N_j N_{j+1})$ is rank one.
Its bright-to-bright amplitude is

$$
 \frac{n}{2a\sqrt{N_j N_{j+1}}}=\frac1{2a\sqrt{C_j C_{j+1}}}.
$$

No adiabatic elimination is needed. This Hamiltonian can also be
specified as the arithmetic **average of operators** over the two
port addresses. A random mixture of evolutions would be different.
A single fixed port gives the same matrix element but populates dark
states. For input on the right its dark output norm squared is
$N_j-1$ times the bright one. Realizing the average by switching
would need its own error bound. We use the coherent matrix directly.
This assumes up to $(n+2)^2$ address couplings per contact, or
equivalent locally controlled collective access.

Fix the hopping phase and internal flip, and add a count-independent
onsite splitting $2m$. Write

$$
 (S\psi)_j=\frac{\psi_{j+1}-\psi_{j-1}}{2ia},\quad
 H(C)=m\sigma_z+\sigma_x C^{-1/2} S C^{-1/2}.
$$

$C$ is diagonal in cell and in the $X$ basis. This is the full drift
of the source and reference in the experiment, with degenerate idle
references. A gap control is below. At $C=I$, write $H_*=H(I)$.
The bulk symbol has $s(p)=\sin(ap)/a$, $E_a(p)=\sqrt{m^2+s(p)^2}$.
Use low momenta of its positive branch. The negative branch and a
lattice doubler exist. No many-body vacuum interpretation is assumed.
We use signed energies with the stated onsite zero throughout.

### Clocks, shifts and overlapping records

Use two independently programmable rate profiles $f,g$ and a
displacement $v$. A local clock speeds onsite evolution and pays
half of each incident bond. With diagonal $F,V$ of their cell values,

$$
 Q[f]=\tfrac12\{F,H(C)\},\qquad
 d[v]=\tfrac12\{V,S\},\qquad
 D[v]=d[v]+D_R[v],\qquad
 D_R[v]=\frac{n}{2a}\sum_e v(x_e)Y_e .
$$

The displacement calibration is independent of the measured energy.
For flat $v=1$, $d$ is the central difference translation generator
on smooth packets. Symmetrize the rate for Hermiticity. Calibrate
the reference by requiring a flow of $n/a$ slots per unit shift.
Indeed on the ready state

$$
 i[D_R[v],C_j]\Omega
 =\frac{v(x_{j-1/2})-v(x_{j+1/2})}{a}\,\Omega .
$$

Only the infinitesimal flow is calibrated. This qubit cannot move
an arbitrary amount of inventory in one stroke. Exterior flux is
zero. At the ends even a constant command changes the counts.
Use bulk support or taper commands outside the packet. Fourier
commands below mean two real profile experiments, extended by
linearity. A bare control turns off $D_R$ with $H(C)$ unchanged.

For example record the occupancy and internal matrix units of
cells $(j-1,j)$ in one patch and $(j,j+1)$ in another, including
coherences within each pair and incident reference readout. In the
encoded basis the two matrix algebras with the outside identity
share the central cell. Hopping gives a nontrivial action on them.
Use an interferometer to additionally test a packet and its
translated-in-momentum copy. A single spatially varying clock can
be assembled by summing these independently weighted local rates.
[Implementation and price](reader-history.md) distinguishes local
rates from the amplifier that orders and reads them.

## 2 · Derive the missing term

Write $Q_k=Q[e^{ikx}]$ etc., and $F_k=e^{ikx}$. First consider any
smooth link amplitude $W(C_j,C_{j+1})$ with $W(1,1)=1$ and equal
partial derivatives $-\gamma/2$ at unit counts. The coherent contact
above predicts $\gamma=1$. Let $R=C-I$. On the full reference space,

$$
 H(C)=H_*-\frac{\gamma}{2}\sigma_x\{R,S\}
               +O(1/(n^2a)).
$$

The error follows from $|R_j|\le 2/n$ and the bounded row degree.
Only three $Y$ terms meet a given hop. Their commutator with the
remainder is $O(1/(na^2))$ in norm, independent of the length.
This locality is important since the total displacement norm grows
with the size of the apparatus.

For Fourier identities in this section restrict $P$ on the input
side to walker columns at least six cells from the ends, denoted
$P_b$. There is no uniform estimate on boundary inputs. On $\Omega$
in the bulk the rate of count change above gives
$[D_{R,l},R]\Omega=-\widehat l F_l\Omega$ with
$\widehat l=2\sin(al/2)/a$. Therefore

$$
 [D_{R,l},H(C)]P_b=\gamma\widehat l\,\sigma_x d_lP_b+
 O(1/(na^2)).
$$

This calculation uses the commutator on the whole space. Replacing
each operator by its ready-state average first would lose the answer.
In fact $P D_R P=0$. With the reference frozen, the exact homogeneous
identity is

$$
 [d_l,H_*]=-\frac{\sigma_x}{2}[S^2,F_l].
$$

On a bulk plane-wave component $p\to p+l$ the combined coefficient,
up to the stated error, is

$$
 \sigma_x \frac{s(p)+s(p+l)}2
 \left[\gamma\widehat l-(s(p+l)-s(p))\right].
$$

On the positive branch $\langle\sigma_x\rangle=s/E_a$. As $a,l\to0$
with $1/(na^2)=o(|l|)$ the frozen contribution divided by $l$ tends
to $-p^2/E$, and the extra contribution to $+\gamma p^2/E$.
Here $E=\sqrt{m^2+p^2}$. The observed coefficient follows from
normalization of the active states and a fixed budget. We never
take the stress as a control input. The cancellation holds at
operator level on smooth walker packets, even before projection
to the positive branch.

**Detune one assumption.** Fixed bright strength gives $\gamma=0$.
A fixed amplitude per address pair, matched at $C=I$, gives
$W=\sqrt{C_j C_{j+1}}$ and $\gamma=-1$. This doubles the missing
term instead of cancelling it. Having a reference is insufficient.
In this symmetric local class the logarithmic response to a common
fractional change of slot count must be $-1$ at the operating point.
The construction does not explain why every carrier would share
that budget.

### Exact finite-count correction

For one internal bond write $x,y,z$ for three successive link
eigenvalues. Its amplitude relative to the homogeneous one is
$W=[(1+(x-y)/n)(1+(y-z)/n)]^{-1/2}$.
The ready-state coefficient $A=\mathbb E W$ sets the mean velocity
scale. The coefficient $B=-2n\mathbb E[xW]$ replaces $\gamma$ in
the compressed reference response. Indeed the $Y$ commutator gives
$-2i\mathbb E[xW]$ before the factor $n/(2a)$, and the other two
moments are zero and $-\mathbb E[xW]$. With
$u=\sqrt{1-2/n},w=\sqrt{1+2/n}$, summing the eight cases gives

$$
 A=\frac{(1+u)(1+w)}{4uw},\quad
 B=\frac{2}{uw(u+w)},\quad
 \frac BA=\frac{8}{(u+w)(1+u)(1+w)}
 =1+\frac{5}{4n^2}+O(n^{-4}).
$$

$B/A>1$ at every finite $n$ since $u+w<2$ and $uw<1$.
Thus even the correctly wired apparatus overresponds in this
comparison at finite count. At $n=4$, $B/A=1.09037$. Momentum
discretization is a distinct correction through
$s(p+l)-s(p)=\widehat l\cos(a(p+l/2))$.

## 3 · Both varying legs, with an error budget

For $\gamma=1$ the following are **action estimates** on the
prepared packets. $Q_0=H(C)$ is the physical drift of the source
and reference. These packets are not exact eigenstates. This does
not produce independent normal constraints or a representation on
the full record algebra.
Let $K\downarrow0$, $k,l=O(K)$ and take

$$
 a=K=1/L,\qquad n=L^4,\qquad L\ \text{integer}.
$$

Take $J=\Theta(L^2)$ large enough to contain the packets. Use a fixed finite set of carrier momenta in a bounded interval,
with a smooth compact envelope of width proportional to $1/K$,
support at least six cells from the ends, normalized on the grid.
The tests also hold for finite superpositions with bounded
coefficients. The profiles are plane waves over the support and
the finite stencil around it. On these states

$$
\begin{aligned}
 [Q_l,Q_k] &=(k-l)d_{k+l}+O(K^2),\\
 [D_l,Q_k] &= k Q_{k+l}+O(K^2),\\
 [D_l,D_k] &=(k-l)d_{k+l}+O(K^2).
\end{aligned}
$$

Here and below a norm error on a packet includes **all** outgoing
reference configurations and both internal bands. The first and
third right sides use $d$, not the large apparatus shift $D$.

To see the estimates, $H(C)-H_*=O(1/(na))$ and its brackets with
the matter terms cost $O(1/(na^2))=O(K^2)$. The extra mixed term
is controlled in §2. On the packet and its modulations the centered
difference replaces $-i\partial_x$ with $O(a^2)$ error, also for
products of two such differences. This follows by Taylor expansion
of the length-two stencils through third order with fourth derivative
remainder. The normalized samples have bounded rescaled derivative
norms through order four. Compact support removes endpoint terms.
For $P_x=-i\partial_x$ the continuum operators are
$d_k=F_k(P_x+k/2)$ and $Q_k^*=m\sigma_z F_k+\sigma_x d_k$.
Their first and third brackets above are exact with $H_*$ replaced
by its continuum form. In the mixed bracket the bare contribution is
$k Q^*_{k+l}-l\sigma_x d_{k+l}$. The reference adds
$\widehat l\,\sigma_x\{F_k,d_l\}/2$ up to $O(K^2)$, which supplies
the missing term. Both $[d_l,D_{R,k}]$ and $[D_{R,l},D_{R,k}]$
vanish. This proves the estimates using the uncompressed actions.

**Observable rank.** Test the uniform $Q_0,D_0$ on opposite positive
energy wave packets $p,-p$ with $p\ne0$. The limiting expectation
rows are $(E,p),(E,-p)$ since $P D_R P=0$. Their two singular values
are $\sqrt2 E,\sqrt2 |p|$. Thus the time and displacement signals
remain distinguishable under small errors at fixed $p$. This is a
lower bound on independent responses. It cannot exclude other
generators, nor does it derive the one spatial label.

### A sharp distinction between records and generators

The measured commutators leak only $O(K^2)$ out of the ready
subspace. The individual normal leaks at most $O(1/(na))$.
The individual displacement behaves very differently. Uniform
modulus Fourier commands on all internal links give **exactly**

$$
 \|(1-P)D_l|\psi,\Omega\rangle\|
 =\frac{n\sqrt{J-1}}{2a}=:\Lambda .
$$

Single flips are mutually orthogonal. In this scaling $J=\Theta(L^2)$
and $\Lambda=\Theta(L^6)$. This is a generator norm, not a probability.
The mismatch of the full normal bracket with $(k-l)D_{k+l}$ is at
least $|k-l|\Lambda-O(K^2)$ in the outgoing complement. The full
shift-shift mismatch there is exactly $|k-l|\Lambda$.
The mechanism for restoring the mixed bracket is precisely what the
[endpoint bound](reference-bound.md) says cannot be ignored.

**A stronger obstruction within this architecture.** All $Q[f]$ are
diagonal in the reference $X$ labels. So is their commutator. On
any self-adjoint combination of clock loops $B=i[Q[f],Q[g]]$,
the expectation of $i[B,X_e]$ is identically zero. The desired
shift changes it by $n v_e/a$ on the ready state. For any real
profile $v$ and any Hermitian $B$ commuting with every $X_e$,

$$
 \|(B-D[v])|\psi,\Omega\rangle\|
 \ \ge\ \frac n{2a}\sqrt{\sum_e v_e^2}.
$$

Take the expectation of the commutator with $\sum v_e X_e$, whose
ready-state RMS is $\sqrt{\sum v_e^2}$, and use Cauchy–Schwarz.
This rules out improving the normal bracket by **any** relabeling of
the diagonal rates. It holds irrespective of the walker dispersion.

**Change one assumption.** Add a reference gap
$H_R=\Delta\sum_e(I-Z_e)/2$ to the uniform clock. It annihilates
$\Omega$ but $[D_l,H_R]$ produces one-flip norm $|\Delta|\Lambda$
and zero ready-state matrix element. A fixed gap destroys the mixed
action estimate even though the projected number still looks good.
Keeping the reverse residual $o(K)$ requires
$|\Delta|=o(K/\Lambda)$ in this modification. Motion of the reference
must be engineered more carefully than an independent level splitting.

## 4 · Reproduction

Run **python check.py port_count slot_reference**.
[port_count.py](../simulations/port_count.py) checks bright and dark
amplitudes, the finite-count formula and gap control.
[slot_reference.py](../simulations/slot_reference.py) uses
$L=4,8,16,32,64$, an envelope $\cos^4(\pi x/(2R))$ for
$|x|\le R=4\pi L$ and zero outside. The third derivative is Lipschitz,
sufficient for the Taylor bound. It evaluates all 64 local link
assignments per output stencil exactly in number, with floating-point
coefficients. A seven-cell full matrix checks the central row at
three pairs of transfers to $10^{-12}$. No global many-body matrix
of the largest system is stored.

Read the normalized packet against the same one multiplied by
$e^{i(k+l)x}$. Columns below are the two forward and one reverse
matrix elements divided by $K$, followed by the separately evaluated
reference term in the reverse test. $L=64$.

| Input | $[Q_0,Q_K]$ | $[D_0,Q_K]$ | $[D_K,Q_0]$ | Reference part |
|---|---:|---:|---:|---:|
| $p=m=1$ | 1.007646 | 1.419532 | 0.000088 | 0.712587 |
| $p=2,m=1$ | 2.006495 | 2.241657 | 0.000883 | 1.795489 |
| Equal coherent sum of these two, relative phase $i$ | 1.507071 | 1.830595 | 0.000486 | 1.254038 |
| $p=1,m=2$ | 1.007646 | 2.239265 | 0.000056 | 0.450674 |

For the first packet the frozen value is $-0.712499$, the reversed
contact law gives $-1.425086$. The maximum norm residual divided
by $K$ across the three brackets, the four inputs and
$(l,k)=(0,K),(K,0),(-K,2K)$ is below 0.015 at $L=64$.
The single-shift norm there is $1.72\times10^{11}$.
Subtraction at much larger $n$ would require increased precision.
The asymptotic claim comes from the bounds, independently of this grid.

[Slot.lean](../formal-proofs/ObserverGravity/Slot.lean) proves the
local flip formula on the ready vector, count transport, telescoping
of two counts and the **linearized** bond response after clearing
scales. Nonlinear remainders and continuum estimates are analytic.

**Context and limits.** [Bradlyn, Goldstein and Read](https://arxiv.org/abs/1207.7021)
§II relate stress to strain transformations. [Robredo et al.](https://arxiv.org/abs/2102.02226)
Eqs. (20–24) distinguish phonon and momentum stress on lattices.
[Höhn, Russo and Smith](https://arxiv.org/abs/2308.12912) start from
embedding variables and background Minkowski geometry. [Arrighi, Facchini and Forets](https://arxiv.org/abs/1505.07023)
derive curved Dirac limits of programmed quantum walks.
The candidate contribution here is a finite count-and-contact realization, a
finite-count overresponse and an apparatus-inclusive failure test.
No claim of priority or a gravitational degree of freedom. The
slot count behaves like a spatial density in the long-wavelength
calculation. Its operational normalization and transport are
assumptions, not a derivation of coordinate invariance.
