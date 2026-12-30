# T12 · A battery-resolved generating function for ordered interventions

**O01, finite proof for review.** [T11](ising-records.md) shows why
arbitrarily precise equilibrium pressure cannot decide what the readers
can do. Replace the scalar trace by an operator on the input, keep two
ordered intervention histories, and resolve the apparatus energy.
There is a constructive inversion in a commuting model. The
[noncommuting case](orbit-channel.md) has a sharp obstruction.

## Construction

Use [A01–03, A13–15](../assumptions/) and $\hbar=1$. Write $V$ for
appending a fixed pure ready state at battery energy $b$ and blank
neutral memory. Purify an independent mixed blank if necessary. For
any finite menu of ordered contact words $U_u$, including the empty
word, and spectral projections $\Pi_k$ of the **whole** apparatus
Hamiltonian $K$, define

$$
G_{uv}(k)=V^\dagger U_u^\dagger (I\otimes\Pi_k)U_v V,
\qquad
M_{uv}(t)=\sum_k e^{it(b-k)}G_{uv}(k).
$$

The variable $t$ has inverse energy units. The Fourier coefficients
resolve signed transfer. Derivatives divided by powers of $i$ at zero
give moment operators. For arbitrary input vectors $\psi_u$ the
quadratic form of $G(k)$ is
$\|\sum_u (I\otimes\Pi_k)U_u V\psi_u\|^2$. Each $G_{uu}$ is a POVM
with $M_{uu}(0)=I$. The whole positive block matrix need not sum to
identity on the word index. The unnormalized thermal trace
$\mathrm{Tr}(e^{-\beta H} M_{\emptyset\emptyset}(0))$ recovers $Z$.
This generalizes the **data retained** by a partition function. No
arithmetic formula for these coefficients is claimed.

To measure $\mathrm{Tr}(\rho G_{uv}(k))$, put a neutral control in
$|+\rangle$, execute $u,v$ coherently on its two branches with
identity padding, and measure $X$ or $Y$ jointly with the level.
The signed means with the level indicator give the real or imaginary
part. Preparing a tomographically complete family of inputs is an
additional expense. A single unknown input gives only its expectations.

**Failed proposal.** Common delays do not give time tomography.
Every gate commutes with $H+K$, so identical free waits slide to the
end and cancel against the final level measurement. Also
$(H+K)V=V(H+b)$ implies $[H,G_{uv}(k)]=0$. No nonzero source-frequency
operator occurs as an individual effect. Controlling a global delay
on just one branch would change the experiment. Order still matters.
For a verified flip below, $(S_i U_i)V=-(U_i S_i)V$ with tensor
identities suppressed. Comparing those words at zero counting field
gives $-I$ instead of $I$ for identical orders. This identity can
fail off the ready subspace at an unmatched battery endpoint.

## Change one operation · permit a verified flip

Add **A16**. Calibrate a complete commuting sign basis
$|x\rangle=W|x\rangle_{\rm bare}$ with $x_i=\pm1$ and
$H|x\rangle=E(x)|x\rangle$. Assume one exactly conserving protocol
$U_i$ maps each label $x$ to $x^i$ (only sign $i$ toggled) with
certainty. Verify this on all basis inputs, or prove it from a model.
No assumption on output phases, entanglement on superpositions or
final memory is necessary. No numerical energies enter this test.

For each input the output is $|x^i\rangle\otimes|\eta_x\rangle$
since the source marginal is pure. Conservation puts $\eta_x$ at
exact level $b-\delta_i(x)$, where
$\delta_i(x)=E(x^i)-E(x)$. Consequently with $F_i=W X_i W^\dagger$,

$$
D_i=F_i H F_i-H,\quad M_{ii}(t)=e^{itD_i},\quad
U_i^\dagger e^{it(b-K)}U_i V=V M_{ii}(t),\quad
F_i(t)=e^{itH}F_i e^{-itH}=F_i M_{ii}(t).
$$

The middle equality holds column by column **before** compressing
back to the code. A battery phase followed by uncomputation realizes
an additional gate with exact final return. Peak excursion can be one.
Free evolution and this gate are compared in the interaction picture.
$F_i$ itself is a specified mathematical permutation. A physical flip
without the compensating battery is generally forbidden.

**Existence and cost.** In the joint labelled basis exchange
$(x,k)\leftrightarrow(x^i,k-\delta_i(x))$ whenever the destination
level exists. Fix unmatched columns. This is an involution since the
reverse jump has opposite sign. It conserves total energy. The battery
must contain $b$ and every $b-\delta_i(x)$. These levels suffice with
a joint contact on the required support. This construction uses the
gaps. It does not explain how to discover the gate for an unknown
Hamiltonian. The reconstruction below is conditional on access to a
calibrated transducer, not a procedure that learns its own controls.

## What is identifiable?

Integrating the measured signed differences along paths gives $E$ up
to one additive constant per connected component of the flip graph.
Path independence is a testable cycle constraint. Adding a separate
constant on each component preserves every available jump. A single
phase sample can also alias different jumps. Signed level readout
avoids this ambiguity.

For $H=C-\sum_i B_i S_i-\sum_{i<j}J_{ij}S_iS_j$,

$$
\delta_i(x)=2x_i(B_i+\sum_{j\ne i}J_{ij}x_j),\qquad
B_i=\tfrac12\mathbb E[x_i\delta_i],\qquad
J_{ij}=\tfrac12\mathbb E[x_i x_j\delta_i].
$$

The expectation uses a uniform sign string. Equivalently at $x_i=+1$
subtract the jump at $x_j=-1$ from that at $x_j=+1$, holding the rest
fixed, to obtain $4J_{ij}$. Dependence of this difference on another
sign tests the pair ansatz. With label access one can pre-copy the
signs on a maximally mixed input, then read out the level. For a bound
$|\delta_i|\le\Gamma$ the estimators lie in $[-\Gamma/2,\Gamma/2]$.
Hoeffding and a union bound give simultaneous additive error
$\epsilon$ with failure probability at most $\alpha$ using at least
$\Gamma^2\log(2n^2/\alpha)/(2\epsilon^2)$ independent shots **per i**.
This counts neither hardware calibration nor gate verification.

The recovered interaction graph is defined in that sign basis. For
$i\ne j$, direct subtraction on sign strings gives
$\|[F_i(t),F_j]\|=2|\sin(2J_{ij}t)|$. In particular there is no
spreading beyond the dressed star in this commuting model. There is
also a protocol for the whole evolution, up to a global phase, since
each field is counted once and each bond twice in $\sum_i D_i$.

$$
e^{-it(H-C)}=\prod_i M_{ii}(t/4)\prod_i e^{it B_i S_i/2}.
$$

At zero field this uses only the flip protocols, inverses and battery
phases. Each factor restores the entire apparatus. At nonzero field
add the calibrated diagonal rotations. The derivation assumes a
physical tensor partition and an energy and phase reference. It
does not identify the partition from a trace or derive a clock.

## A direct link to the scalar Ising series

For a thermal input to a verified flip, let $Z(K,h)$ denote the
inhomogeneous Ising sum with exponent $\sum K_{ij}x_ix_j+\sum h_i x_i$,
where $K_{ij}=\beta J_{ij}$ and $h_i=\beta B_i$. Write $J^{(i)}$
for the bonds incident on $i$ with all others zero, and $B^{(i)}$
for its field alone. Substitution in the trace gives

$$
\langle M_{ii}(t)\rangle_\beta
=\frac{Z(K+2it J^{(i)},h+2it B^{(i)})}{Z(K,h)} .
$$

The counting field is a **local complex change of couplings**. A
uniform-field bulk pressure does not directly supply this order-one
partition function ratio. Pairing $x$ with $x^i$ gives
$p_i(-w)=e^{-\beta w}p_i(w)$ for the signed jump distribution, hence
$\langle M_{ii}(i\beta)\rangle_\beta=1$. At zero field its first
moments summed over all sites equal $-4\langle H-C\rangle_\beta$.
The bulk energy can therefore cross-check the records while discarding
the dependence on the chosen site and all off-diagonal histories.

## Sharp physical support on the dressed cubic lattice

Specialize to [T11](ising-records.md), even periodic side $L\ge4$,
uniform $J>0$, zero field and a matching along edges. A flip of one
dressed sign needs **twelve physical sites in the touched union**
and **seven battery levels** at a common ready energy. A single joint
contact on those twelve sites suffices. This is not a compilation
into two-site contacts, which preserve both signs by T11.

The six neighbors lie in six different dimers by triangle freeness,
including the dimer of $i$. Their union with their mates contains the
entire star. The matched swap only depends on those labels and acts
within this union after conjugation by the corresponding rotations.
All seven jumps from $-12J$ to $12J$ in steps of $4J$ occur. They
force width $24J$ and the centered ladder realizes it.

**Lower bound even for unreliable flips.** Let $p$ be the failure
probability for the full label transition $x\to x^i$ averaged over
uniform $x$. Keep exact conservation and the fixed ready energy.
At $t_*=\pi/(4J)$ the ideal characteristic operator is

$$
T=e^{it_* D_i}=\prod_{j\sim i}(i S_i S_j)=-\prod_{j\sim i}S_j .
$$

Here the imaginary unit in the product is $\sqrt{-1}$. Let $A$
be the actual diagonal-history characteristic operator at $t_*$.
It is a contraction. Write $\tau$ for normalized source trace.
A successful outcome has exactly the ideal battery phase. Measuring
all output signs and the level jointly is valid since they commute.
Even if every failure contributes the opposite phase,

$$
1-2p\ \le\ \mathrm{Re}\,\tau(T^\dagger A).
$$

Omitting one site in the union of contacts makes $A$ identity there,
after removing common waits. Replace $T$ inside the trace by its
normalized partial trace over this site tensored with identity. Exactly
one factor is affected. It reduces to $c^2 Z$ or $s^2 Z$ on the mate.
The others are unitaries. Hölder's inequality therefore gives

$$
1-2p\le\max(c^2,s^2),\qquad p\ge\tfrac12\min(c^2,s^2).
$$

At $(c,s)=(3/5,4/5)$ this is $9/50$. The estimate is a lower bound
on average error, without a sharpness claim for the error constant.
The same argument does not apply at $cs=0$. The doubled support then
need not be present.

## Checks and comparison

Run **python check.py ising_echo**. The [script](../simulations/ising_echo.py)
checks all 64 centers of the side-four torus with a fixed matching,
all 128 neighborhood signs and the two normalized partial traces.
It builds the actual rotations and 208-dimensional transfers on an
inhomogeneous four-site path with signed bonds $(1,-2,3)$ and fields
$(1,0,1,-1)$. At $t=0.317$ it tests the Gram matrix, recovery,
commutation, coherent return, reconstructed evolution and negative
controls, with absolute tolerance $3\times10^{-12}$. The
[Lean fragment](../formal-proofs/ObserverGravity/Echo.lean) covers
integer energy balance, involution, path integration and the mixed
difference. Operator identities and support bounds are analytic.

[Milz, Pollock and Modi](https://arxiv.org/abs/1610.02152) treat
restricted intervention data. [Dorner et al.](https://arxiv.org/abs/1301.7021)
and [Mazzola et al.](https://arxiv.org/abs/1301.7030) give work
interferometry. [Åberg](https://arxiv.org/abs/1304.1060) uses
energy translations. [Kastoryano and Brandão](https://arxiv.org/abs/1409.3435)
treat local frequency components for commuting interactions.
[Wilming and Werner](https://arxiv.org/abs/2006.10062) relate dynamical
bounds and interaction locality. Gram positivity, characteristic
functions, energy differences and Walsh inversion are standard.
The candidate addition is the operational separation between reading
a dimer, observing an interaction and implementing a verified flip,
including the twelve-site error witness. No claim of priority.
