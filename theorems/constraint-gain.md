# T25 · Which charge can a propagating tensor constraint measure?

**Conditional result.** In a minimal three-space linear tensor model,
preserving local constraints forces a gapless tensor sector. For positive wave stiffness the remaining modes propagate. The sources
must conserve both a scalar charge and its integrated current. For a rich
collision menu with no independent additive species counts, the charge
on isolated packets is proportional to energy and the matter dispersions
have one common speed. The same Hamiltonian then fixes the leading
frequency readout and a positive curvature gain.

**The gap.** Energy conservation supplies only the first continuity law.
The constrained tensor sector is an input. Even its wave speed is not
fixed by these tests. This is a conditional way around [T22](shift-gain.md)
and [T23](energy-copy.md), not a microscopic derivation of the field.

## Inputs and falsifiers

Use [A26–27](../assumptions/) in a flat preferred frame, with $\hbar=1$.
Use real canonical symmetric tensors $h,\pi$ with the symmetric identity
as Poisson bracket, parity, time reversal, rotations and translation
invariance. Assume one scalar constraint linear in $h$ with at most two
spatial derivatives and three independent spatial constraints with
field part $D_i=\partial_j\pi_{ij}$. This choice makes local coordinate
changes available in the field sector. No auxiliary pairs. Assume the
vacuum constraints are first class and preserved at every nonzero
momentum. Take an ultralocal quadratic kinetic term and self-adjoint
potential through two derivatives. No nonlinear deformation algebra
(A08), light speed, energy charge, Newton constant or field mass is
specified.

Use smooth classical sources at first order, or matrix elements in
dilute matter with the response of the trajectories to the field
postponed to higher order. Source profiles can have isolated packet
limits. Assume an ordinary Hamiltonian coupling in the **same** variables
for preparing and reading matter. The constraints below hold on sourced
solutions. They are not asserted as operator identities between independent
quantum tensor factors. Test compact packets on open space with flux at
infinity. Periodic mode tests refer only to nonzero modes.

Falsifiers within this class would be a consistent tensor gap with all
four gauge directions retained, or a nonlinear-in-energy packet charge
surviving every stipulated collision. A vanishing coupling or a vanishing
wave stiffness is a separate, allowed degeneracy.

## 1 · Determine the linear vacuum constraints

Write $x=k^2$ and $I$ for the spatial identity. The most general scalar
symbol here is $r\,\mathrm{tr}h+u x\,\mathrm{tr}h+v k^Thk$.
Compatibility with $D$ requires it to vanish on
$h=k\xi^T+\xi k^T$. Thus $r=0$ and $v=-u$. Absorb the nonzero
normalization into the unknown source $Q$. In position space set

$$
 C(h)=\partial_i\partial_j h_{ij}-\Delta\,\mathrm{tr}h,\qquad
 C^*n=(\partial_i\partial_j-I_{ij}\Delta)n .
$$

The energy functional for prescribed sources is

$$
 H=\int \left[
 \frac a2\big(\pi:\pi-\lambda(\mathrm{tr}\pi)^2\big)
 +\frac12 h:K h+n(Q-C)+\beta_i(S_i-D_i)-h:T\right]d^3x ,
 \qquad a>0 .
$$

Add the free matter Hamiltonian when interpreting its perturbation.
$Q,S,T$ specify the unknown sources. The symmetric stress vertex $T$
does not yet have a normalization. Lapse and shift perturbations $n,\beta$
are multipliers. Suppress spatial surface terms for local variations.

Hamilton's equations give
$\dot h=a(\pi-\lambda I\,\mathrm{tr}\pi)+\partial_{(i}\beta_{j)}$
and $\dot\pi=-K h+C^*n+T$. Hence

$$
 \dot C=a\left[\partial_iD_i+(2\lambda-1)\Delta\,\mathrm{tr}\pi\right].
$$

Vacuum data with $D=0$ have arbitrary transverse trace, so
$\lambda=1/2$. This reproduces the trace test in [T06](README.md)
using linear propagation.

**Test the mass term as well as the gradient.** The general potential
symbol in this class, with $v_h=hk$, is

$$
 K h=(M+A x)h+(N+H x)I\,\mathrm{tr}h+
 B(kv_h^T+v_h k^T)+
 G(kk^T\,\mathrm{tr}h+I\,k^Thk).
$$

Require $(K h)k=0$ only for $C(h)=0$ in vacuum. Align $k$ along axis
1. Mixed $h_{12}$ and longitudinal $h_{11}$ give respectively

$$
 M+x(A+B)=0,\qquad M+N+x(A+2B+2G+H)=0.
$$

At two distinct nonzero squared momenta these force
$M=N=0,\ B=-A,\ H=A-2G$. One momentum would miss a mass.
The two remaining independent vacuum tests are identically satisfied.
With $b=A,\ d=A-G$ this means

$$
 K h=bK_0 h+d\left(C^*\mathrm{tr}h+I C(h)\right),\quad
 K_0 h=xh-kv_h^T-v_h k^T+kk^T\mathrm{tr}h-I C(h).
$$

$K_0 h$ is transverse for arbitrary $h$. The $d$ term contributes
$d\,\mathrm{tr}h\, C$ to the integrated Hamiltonian. Replace
$n$ by $n'=n-d\,\mathrm{tr}h$ and $T$ by $T'=T-d I Q$.
This absorbs it exactly, **including** the change of source vertex.
Use primes implicitly from now on.

**Spectrum.** At $k\ne0$, four independent first-class constraints
remove eight of twelve phase-space components. Choose transverse $h$
by a spatial gauge transformation. Then $C=0$ sets its trace to zero.
$D=0$ makes $\pi$ transverse and the scalar gauge transformation removes
its transverse trace. Two transverse traceless polarizations remain,
each satisfying

$$
 \omega^2=ab\,|k|^2.
$$

This is a massless propagating pair if $b>0$. Negative $b$ is unstable,
zero $b$ removes propagation. The constraints forbid an ordinary mass
in this model. They do not prove positive stiffness, radiative stability
under symmetry breaking or the existence of the four constraints.

## 2 · The current becomes a second conserved quantity

Substitute $C=Q$ and $D=S$ into the equations and impose preservation of both.

$$
 \dot Q=a\,\partial_i S_i,\qquad
 \dot S_i=\partial_j T_{ij}.
$$

Thus the charge current $J=-a S$ has a locally conserved flux.
In particular both $\int Q$ and $\int J$ are conserved for localized
sources with vanishing boundary terms. Any independent definition of
$J$ from the first law differs by a solenoidal current. Its integral
vanishes for a compactly supported difference by integrating
$\partial_j(x_i\,\delta J_j)$. Merely conserving $\int Q$ would not
imply this second law.

For a freely moving, localized packet with velocity $v=\nabla_p E_s(p)$,
let $q_s(p)$ denote its unknown integrated scalar charge. Integrate
the two equations against $x_i$ and use rigid translation of the first
moments. In the asymptotic free region,

$$
 \int S_i=-q_s v_i/a,\qquad
 \int T_{ij}=q_s v_i v_j/a .
$$

The second formula uses the first moment of $S_i$ with weight $x_j$.
Bounded stationary internal structure suffices after time averaging.
This is a monopole statement. Arbitrary stresses at nonzero momentum,
radiative losses and source improvements are not determined.

The actual scalar source and its current, summed over asymptotic
packets, must therefore both survive scattering. This is the additional
test that an energy-only continuity equation misses.

**Comparison with the microscopic test.** If a regular band density
of [T24](charge-motion.md) carries $q_s=\alpha E_s$, its leading
uniform-versus-local commutator has coefficient
$q_s\nabla q_s=\alpha q_s v=-a\alpha\int S$. Thus the spatial
generator required by the packet calculation has the right one-body
matrix element to appear in that bracket. The microscopic density
has not been identified with a total constraint. A first-class
vacuum algebra and an unprojected matter commutator act on different
spaces. Showing how their terms combine on a common code is open.

## 3 · Solve the scattering conditions without choosing a charge

Assume connected, inversion-symmetric open momentum domains in at least
two dimensions. Assume differentiable even scalar charges and smooth
isotropic, nonconstant even dispersions. Require sufficiently many
elastic collisions, including across species. Specifically for any
two incoming momenta with unequal velocities, all infinitesimal
momentum transfers tangent to the fixed-energy, fixed-total-momentum
surface are sampled, or a dense subset with continuous extension.
The velocity set must contain a noncollinear triple. Assume ordinary
momentum addition, no Umklapp, no invisible outgoing channels, and
additivity on well separated packets. These are strong assumptions
about the scattering data, testable independently of a metric.

**Collision lemma.** Any differentiable additive scalar invariant $f_s(p)$
under these collisions is $A E_s(p)+B\cdot p+c_s$ with $A,B$ common.
Indeed a transfer $p\to p+\epsilon u$, $p'\to p'-\epsilon u$ can be
continued on the energy surface whenever
$u\perp(v-v')$ and $v\ne v'$ by the implicit function theorem.
Differentiating conservation gives

$$
 \nabla f_s(p)-\nabla f_{s'}(p')\ \parallel\ v-v'.
$$

For a noncollinear triple of velocities the three proportionality
coefficients coincide by summing around the triangle. Any further
velocity forms such a triangle with two of the anchors. This also
identifies gradients at repeated velocities. Therefore
$\nabla f=A\nabla E+B$. Integrate on each connected domain.

Apply this first to the even charge, then componentwise to the odd
current $q_s\nabla E_s$. Rotations reduce the common current matrix to
a scalar. Hence

$$
 q_s=\alpha E_s+\eta_s,\qquad
 (\alpha E_s+\eta_s)\nabla_p E_s=\kappa p .
$$

Every further reaction with multiplicity change vector $\nu$ imposes
$\nu\cdot\eta=0$ by energy conservation. If the reaction vectors span
species space, **all offsets vanish**. Equivalently no independent
linear combination of asymptotic species numbers is conserved.
For a nonzero charge and increasing dispersion this gives

$$
 \boxed{q_s=\alpha E_s,\qquad E_s^2=M_s^2+c_m^2|p|^2,\quad
 c_m^2=\kappa/\alpha>0 .}
$$

Here $M_s$ is the rest energy for a branch extending to rest. A massless
branch can be tested away from $p=0$ by continuity. The argument needs
neither a boost postulate nor a soft graviton amplitude. Conversely
these charges and dispersions pass the two additive conservation tests.
That is not a construction of all the assumed collisions.

**What is doing the work?** Once the charge is additive, the rich
collision menu with full reaction rank already singles out energy
among even scalar invariants. The second conservation law enforces
a common dispersion. Neither fact can be inferred from the mere
existence of a Hamiltonian. Strictly elastic scattering does not
suffice to eliminate species counts.

### Controls

* For $\alpha=0$, $q_s=m_s>0$ and
  $E_s=\Delta_s+|p|^2/(2m_s)$ give $q_s v=p$ and preserve both
  laws in elastic scattering. Even number conversion can preserve
  total mass. This is a Galilean countermodel to an unconditional
  energy source. At the level of prescribed point sources, let the
  three packet tensors above follow straight lines between point
  collisions. The two distributional continuity laws hold precisely
  when the incoming and outgoing charge and charge current agree.
* If $\alpha\ne0$ and counts survive, then
  $(E_s+\eta_s/\alpha)^2=(\kappa/\alpha)|p|^2+\mathrm{constant}_s$.
  Redefining energies by a conserved number can hide the offset.
  An independently calibrated energy standard is essential.
* For rest energies 3 and 4, in speed-one units, compare $2A\to2B$
  in the center-of-momentum frame at per-particle energies 5 and 6.
  Add $2A\to3A$ with energies $(5,5)\to(3,7/2,7/2)$ and outgoing
  momenta $0,\pm\sqrt{13}/2$. All legs are on shell. Even allowing
  separate affine slopes, the first two rows leave a common slope
  and offset and the third removes the offset. This finite check
  assumes allowed channels, not nonzero amplitudes in a given theory.
* Two relativistic branches of speeds 1 and 2 can rotate opposite
  unit incoming momenta from one axis to another at fixed total energy
  and momentum. With $q=E$ the current sum changes by $3\sqrt2$.
  Thus ordinary conservation alone permits collisions rejected here.

## 4 · Compare source and readout using one Hamiltonian

On the nonzero energy branch set $c_m=1$ by a common choice of units.
For slowly varying fields, the same interaction
$nQ+\beta\cdot S-h:T$ shifts a dilute packet's energy at fixed
canonical momentum by

$$
 \delta E_s=\alpha n E_s-\frac{\alpha}{a}\beta\cdot p
          -\frac{\alpha}{aE_s}h_{ij}p_i p_j .
$$

This follows from the three monopoles. Equivalently expand the positive
energy square root using the lapse perturbation $\Phi=\alpha n$,
shift coefficient $-\alpha\beta/a$ in the Hamiltonian, and spatial
metric $g=I+2\alpha h/a$. This step uses reciprocity of the Hamiltonian
vertex and a local packet approximation. It is not a derivation that
a controlled bit-transfer cost measures this spatial metric.

For the linearized spatial scalar curvature in these variables,

$$
 \boxed{\frac{R^{(3)}}2=\frac{\alpha}{a} C(h)
       =\frac{\alpha^2}{a}\,\rho}
$$

for matter represented by these sources, to first order and leading
monopole order. A local assignment $Q=\alpha\rho$ throughout an
interaction region would require separate evidence. The sign is
fixed for $a>0$ and the magnitude is free. An isolated composite
participating as a species under the same tests contributes its total
measured energy, including binding. This reasoning alone does not cover
hidden sectors, general coherent states, constraint energy or the
mediator's own nonlinear energy.

**Independent static diagnostic.** For a pressureless stationary source
choose $\pi=\beta=0$, $h=f I$ with decaying boundary data. Then
$C=-2\Delta f$, $K_0(f I)=-C^* f$ and $n=-b f$ up to homogeneous data.
Thus

$$
 -\Delta f=\alpha\rho/2,\qquad
 \Delta\Phi=b\alpha^2\rho/2,\qquad
 \frac{2\Delta\Phi}{R^{(3)}/2}=ab=c_T^2 .
$$

A positive source gives a negative Newtonian potential on open space
for positive $b$. Equal spatial and lapse normalizations in the
Einstein weak-field convention require $ab=1$. For a nonzero source the ratio ties a
static measurement to a wave measurement without adjusting one for
each species. Field self-coupling would be an independent test. If
tensor quanta also participated in the same rich scattering and
charge-current tests, their dispersion would require $c_T=c_m$.
That participation is **not** proved in this linear sector.

## Reproduction and relationship to existing results

Run **python check.py constraint_gain**. The
[calculation](../simulations/constraint_gain.py) checks the tensor
symbols, trace term, reaction ranks and controls. A 13-amplitude
Fourier evolution propagates a prescribed packet harmonic at
$k=(1/2,1,-3/2)$ and $v=(0.4,-0.2,0.3)$, sampling four times
between 1/8 and 2. At speeds 0.5, 1 and 2 the largest constraint
residual was below $3\times10^{-15}$. Varying only the trace
coefficient to 0.4, adding mass squared 0.1 or increasing the stress
vertex by 10% gave residuals 2.163, 0.132 and 0.0396 respectively.
A finite difference checks the packet Hamiltonian. These are linear
mode tests, not a dynamical scattering simulation.

[Tensor.lean](../formal-proofs/ObserverGravity/Tensor.lean) checks
the two-radius scalar and tensor coefficient tests and the trace
condition. [Charge.lean](../formal-proofs/ObserverGravity/Charge.lean)
checks the finite affine reaction reduction. The continuum arguments
are analytic and need review.

* [Spohn](https://arxiv.org/abs/math-ph/0605069) treats collision
  invariants for periodic phonon dispersion. Our tangent argument
  uses an open momentum domain and richer cross-species kinematics.
* [Hertzberg and Sandora](https://arxiv.org/abs/1704.05071) already
  derive the charge-plus-energy form and shifted dispersion using soft
  graviton consistency. [Hertzberg, Litterer and Sandora](https://arxiv.org/abs/2005.01744)
  impose locality of the exchange action. Merely preserving these
  linear constraints is weaker. Their additional test matters precisely
  because we retain $ab$.
* [Deser](https://arxiv.org/abs/gr-qc/0411023) studies nonlinear
  self-coupling. [Gourgoulhon](https://arxiv.org/abs/gr-qc/0703035)
  develops the GR constraint and evolution system. Here we specify a
  restricted linear ansatz and do not assume its nonlinear completion.

No priority claim for tensor uniqueness, the dispersion or gravitational
universality. The proposed test is the combination of weak vacuum
constraint propagation, independent reaction and packet measurements
and the residual speed comparison. [Next experiment](../open-problems/P09.md).
