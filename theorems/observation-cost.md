# T18–19 · What does it cost to observe a bit somewhere else?

**Answer.** With one shared hopping budget the exact minimum time is
a shortest-path distance for scaled-unitary links. An unbroken local
time-reversal symmetry forces this form for a single Kramers pair.
Add one more pair and even the sign of the curvature response can
depend on which state the observer launches.

**Tested claim.** For every pair of calibrated probes in a connected
time-reversal invariant network, agreement of all unloaded distances
implies agreement of the change in each hinge deficit under the same
positive source excitation. A single opposite-sign pair falsifies this
claim. Use [A01–03, A19–20](../assumptions/). T19 fixes a triangulation.
[T20](cost-curvature.md) tests smooth curvature independently.

## T18 · From distinguishability to a metric

Take a finite connected network of ports. Send one of two equiprobable
labels by putting one excitation on the corresponding rail at port $s$.
The Hamiltonian acts identically on both rails and preserves the label.
Read only port $t$ at the end. Both labels have the same excitation energy
$\Delta$. For arrival probability $p$ the two reduced states have a common
vacuum block of weight $1-p$ and orthogonal occupied blocks of weight
$p$. Even the best local decoding succeeds with probability $(1+p)/2$.
Perfect observation thus forces perfect arrival. This task gives the
observer one carrier, one launch, no repeated trials, no side channel,
no intermediate measurements, no prior entanglement and no postselection.

Set $\hbar=1$ and suppress the rail identity. In a fixed static source
sector the one-particle Hamiltonian, after removing free energy, is

$$
H(t)=\sum_{e=(u,v)} b_e(t) H_e,\qquad
H_e=|v\rangle\langle u|\otimes M_e+
|u\rangle\langle v|\otimes M_e^\dagger,\qquad
\sum_e |b_e(t)|\le1 .
$$

The controls are piecewise continuous, real and independent of the bit.
Every single edge can run at full strength. Coherent parallel paths,
loops, interference and sign reversals are allowed. Local scalar phases
do not affect the lower bounds. Onsite rotations of internal labels
require an explicit control. The resource is time at a bounded **sum**
of control amplitudes. Equivalently one can charge integrated absolute
amplitudes and reparametrize time in this drift-free interaction picture.
This does not set the cost of building a switch or keeping a clock.

**Theorem.** Suppose $M_e=J_e U_e$ with $J_e>0$ and $U_e$ unitary
between equal-dimensional fibers. For every internal launch state,
accepting any arriving internal state, the optimum equals the graph
distance $d(s,t)$ with lengths $w_e=\pi/(2J_e)$. In particular the
triangle inequality and path composition follow from an optimization
that allows nonclassical routes.

**Proof.** For a projector $P$ onto one side of a cut, write
$p_P=\|P\Psi\|^2$. Schrödinger evolution and Cauchy–Schwarz give

$$
|\dot p_P|\le 2\sqrt{p_P(1-p_P)}\,\|P H(t)(1-P)\|,
\qquad
|\Delta\arcsin\sqrt{p_P}|\le \int\|P H(t)(1-P)\|\,dt .
$$

For endpoint probabilities use the angle with argument $p_P$ clipped
to $[\epsilon,1-\epsilon]$ and pass to the limit. Purification works
for mixed launch states. Put $f(v)=d(s,v)$ and cut at $f>z$ for every
$0<z<d(s,t)$. The initial mass above each threshold is zero and the
final mass is at least $p$. Each edge crosses a set of thresholds of
width at most $w_e$. Integrating the angular bounds and using the
operator norm triangle inequality yields

$$
d(s,t)\arcsin\sqrt p
\le \int_0^T\sum_e |b_e|J_e |f(v)-f(u)|\,dt
\le \pi T/2.
$$

At $p=1$, consecutive full swaps along a shortest path attain the
bound. Each pulse maps the incoming vector to $-i U_e$ times that
vector at the next port, up to free phases. The receiver reads the rail
even if the internal vector rotated. This proves the claim. An edge
that itself minimizes the distance attains the bound for every $p$ by
a partial pulse. General multistep paths need not do so.

**More general certificate.** The same lower bound with $d(s,t)$
replaced by $D$ holds if a potential on internal basis states is zero
on the launch support and $D$ on the receiver, with

$$
\int_0^D \|P_z H_e(1-P_z)\|\,dz\le\pi/2
$$

for every physical control. Here $P_z$ projects onto values above $z$.
Simultaneously driven orthogonal channels require a crossing **norm**,
not separate control budgets. The proof above applies verbatim.

**Comparing observers.** After a fixed unit calibration, $d_A\le c d_B$
on every pair iff $d_A(u,v)\le c w^B_e$ on every B link. Necessity uses
the one-link upper bound, sufficiency follows by concatenation. This
allows redundant links and different minimizing paths. Under monotone
slowdowns, a distance survives exactly when an old minimizer survives
with every duration unchanged, allowing interchangeable links. See
[Relay.lean](../formal-proofs/ObserverGravity/Relay.lean) for the serial
integer version. No passage from a source energy to a link length has
been assumed in the theorem.

## T19 · A protection mechanism and its failure

For one pair at each port let time reversal act by
$\Theta=J\,\mathrm{conj}$ with $J=iY$ and $\Theta^2=-I$. Assume
each selected source background preserves this symmetry, there is no
mixing with other orbitals at a port and every allowed hopping is even.
The matrix equation $M J=J\bar M$ gives

$$
 M=\begin{pmatrix} z&w\\-\bar w&\bar z\end{pmatrix},\qquad
 M^\dagger M=(|z|^2+|w|^2) I .
$$

Thus T18 gives one distance for **all spin preparations** at every load
that leaves the network connected. The links may have noncommuting spin
rotations. Neither the magnitude nor its energy derivative is fixed.
For example, multiplying the axial rate below by $1+n/7$ for both spins
makes both infer the positive response in the table. Holding it fixed
gives zero. Time reversal of each selectable contact differs from
reversing a whole prescribed pulse sequence.

### Two pairs, still symmetric

Take poles A and B with an axial link, six rim sites forming a cycle
and all twelve pole-to-rim spokes. Each port now has orbital and spin
factors, both two-dimensional. The two observers differ only in launch
orbital $Z=\pm1$. The output accepts **both** orbitals and either spin.
Every response below uses the same clock and speed units. No new fit
is allowed after loading.

Use one source bit of energy $H_S=E n$, $n=0,1$, $E=1$. Set $\Delta=2$.
The contact Hamiltonians use the operator $n$ in the same device.
In these units the matrices are

| Link | Matrix from one endpoint to the other |
|---|---|
| AB | $\frac{\pi}{12}(I+n Z/7)\otimes I$ |
| Each spoke | $\frac{\pi}{10}I_4$ |
| Rim in cycle order | $\frac{\pi}{8}$ times $X\otimes I,\ Z\otimes I,\ I\otimes iX,\ I\otimes iY,\ I_4,\ I_4$ |

Here $X,Y,Z$ are Pauli matrices. Every matrix intertwines
$I\otimes iY\,\mathrm{conj}$. A commuting projector respecting the
port projectors must be block diagonal. The identity spokes identify
all blocks. The first four rim matrices force this common block to
commute with both full two-by-two matrix algebras, hence to be scalar.
This argument is within one rail and source sector. There are no
disconnected orbital media. Even a full rim swap can change the orbital.

**Energy accounting.** Switching the source from its ground state to
its excited state with no probe costs exactly $E$. The hopping annihilates
vacuum, commutes with $H_S+\Delta N$ and preserves the source eigenstate.
The total one-particle hopping norm is bounded by $\pi/8<\Delta$ under
A19. A direct pulse from a localized input has zero mean interaction
energy throughout and RMS $\pi/(2w)$ on the chosen singular mode of
duration $w$. For the attaining sequence every switch is at a localized
endpoint, with zero change in mean energy. Arbitrary driven protocols
can exchange work with the controller. T18 allows them in the lower
bound. Source loading, the prepared carrier, timing and terminal reading
are distinct resources. An external schedule is an input. This is
different from the autonomous apparatus of [T16](clock-tradeoff.md).
The static bit has no recoil. Its interaction strength is specified
independently of its gap.

### Exact optimization including conversion

Let $h=6/(1\pm n/7)$ for the selected orbital. A direct pulse attains
$h$. To rule out a faster route from A to B through the opposite
orbital use the following potential, constant on spin.

| Orbital | A | Each rim site | B |
|---|---:|---:|---:|
| Launch | 0 | $h/2$ | $h$ |
| Other | $h$ | $h$ | $h$ |

Only the launch orbital crosses either cut on AB. An A spoke crosses
the lower cut, a B spoke the upper, and only the orbital-flipping rim
control crosses the upper cut. Their crossing widths are $h/2\le3.5$,
less than 5 and 4 respectively. If $L,S_A,S_B,F,I_0$ are integrated
absolute controls on the axis, the two spoke sets, flipping rim and
orbital-preserving rim, the two angle bounds at perfect arrival give

$$
 1\le L/h+ S_A/5,\qquad
 1\le L/h+ S_B/5+ F/4.
$$

Consequently $40T\ge40h+12(S_A+S_B)+5F+40I_0$. Equality $T=h$
forces only axial time. Reversing the poles gives the same result.
All other distances follow by collapsing A and B to one point in the
lower-bound potential and using paths that omit AB for the upper bound.
A spoke costs 5 and a pair of rim sites $k$ cycle steps apart costs
$\min(4k,10)$ for the shorter arc. Thus every one of the 28 distances
agrees before loading and precisely one splits afterwards. The resulting
tables are metrics since each equals a shortest-path table with its
own axial length. On every triangulation edge a common error tolerance
$\epsilon<1/2$ scales the time by $2\arcsin\sqrt{1-2\epsilon}/\pi$,
leaving angles unchanged.

**Classification on this cell.** Replace the axial block by any square
invertible $M$ with singular times $h_i=\pi/(2\sigma_i)\le8$. For each
right singular vector use the same two cuts, with launch subspace its
line at A and the corresponding line on every rim site. The entire B
fiber has top value. The axial crossing norm is $\sigma_i$, even if
other singular values are larger. Every unitary rim block crosses only
the upper band with norm at most $\pi/8$. The direct singular pulse
therefore remains optimal. Agreement of axial times for all inputs
forces $M^\dagger M$ scalar. Sufficiency follows from T18. This also
classifies agreement of the deficits below for this range. Free local
orbital rotations would instead allow every input to use the largest
singular value. That change of access can hide the split.

### From times to discrete curvature

Assume a Euclidean tetrahedron on each $(A,B,i,i+1)$ glued cyclically
along the corresponding faces. This is a **chosen** Regge interpolation.
Only edge lengths are used. Its continuous interior distances need not
equal the graph's nonedge distances. In the normal section through the
midpoint of AB each rim vertex lies at radius $\sqrt{25-h^2/4}$.
The rim chord has length 4, so the interior dihedral angle and deficit are

$$
 \cos\theta=\frac{68-h^2}{100-h^2},\qquad
 \delta=2\pi-6\theta,\qquad
 2\cos\theta-1=\frac{36-h^2}{100-h^2}.
$$

All tetrahedra are nondegenerate. The deficit is strictly decreasing
in $h$ here. It is a dimensionless integrated angle at the internal
hinge, distinct from a smooth sectional curvature.

| Source | Launch | $h$ | $\cos\theta$ | $\delta$ (radians) |
|---|---|---:|---:|---:|
| 0 | either | 6 | 1/2 | 0 |
| 1 | + | 21/4 | 647/1159 | +0.411984236 |
| 1 | − | 7 | 19/51 | −0.851067077 |

Boundary lengths stay fixed. The rational comparisons prove the signs.
The decimals come from evaluating the angles. A uniform multiplication
of every length leaves the deficit invariant. Rescaling the source gap
alone changes the input energy without changing any of these times.

**Remove only the global budget.** At independent per-edge unit caps
drive all twelve spokes simultaneously and leave the axis and rim off.
The symmetric rim state couples to each pole with strength
$\sqrt6\,\pi/10$, the antisymmetric pole state is dark, and perfect
transfer takes $5/\sqrt3\simeq2.887$. This beats both axial times.
It is an upper bound under the new budget. The old path theorem cannot
be applied to a generic parallel Hamiltonian.

## Evidence and prior work

Run **python check.py observation_cost**. The [script](../simulations/observation_cost.py)
checks all directed potentials with rational arithmetic, the symmetry
and commutant symbolically, and the attaining propagators, energy and
parallel control numerically. [Hinge.lean](../formal-proofs/ObserverGravity/Hinge.lean)
checks cut incidence, conditional timing bounds and the sign algebra.
[Doublet.lean](../formal-proofs/ObserverGravity/Doublet.lean) checks
the scalar Gram identity given the column relations. The quantum and
geometric arguments above are analytic and await independent review.

* [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131) study perfect
  state transfer. [Jonckheere, Schirmer and Langbein](https://arxiv.org/pdf/1102.3208)
  construct a spin network metric using maximum information transfer.
* [Vu and Saito](https://arxiv.org/abs/2207.03319) derive graph transport
  bounds. [Albeverio and Motovilov](https://arxiv.org/abs/2111.05677)
  bound subspace motion using angles. The specific claim here is equality
  for this control norm via integration of cut angles.
* [Jiang, Lu and Zhai](https://arxiv.org/abs/1310.3733) show the related
  single-channel scattering constraint. [Barceló, Liberati and Visser](https://arxiv.org/abs/gr-qc/0111059)
  distinguish effective metrics for multiple modes. [Regge](https://doi.org/10.1007/BF02733251)
  supplies the hinge geometry.

The candidate contribution is the joint timing certificate and the
symmetry-preserving, irreducible counterexample with fixed boundary
data. No priority claim. This experiment tests preparation dependence
in one frame. It supplies neither boosted clocks nor a gravitational
equation of motion.
