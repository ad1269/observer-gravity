# T22 · A massless displacement with no long-range curvature gain

**P09b, [A01, A22–23](../assumptions/).** The scalar shift conjecture
holds for a regular acoustic branch. A separate two-band test identifies
exactly which linear couplings can mimic energy in forward propagation.
These statements concern weak response. The chain tests the required
pole of [T21](static-response.md). Intrinsic scalar curvature in one
spatial dimension is identically zero.

## Which pole survives?

At fixed nonzero lattice momentum $k$, let $x=4\sin^2(k/2)$. Suppose
a translation-invariant quadratic mediator has one acoustic mode with
static stiffness $c^2 x+O(x^2)$, $c^2>0$, and any other modes have
stiffness bounded below. Assume an analytic soft projector, regular
local source and read vertices and a shift of the zero-mode displacement
alone that leaves the Hamiltonian and readout invariant for **every**
matter configuration. This includes arbitrary localized sources. Work
at first order with no extra singular matter susceptibility.

**Claim.** The static gain from any normalized energy source to any
bounded fractional readout, multiplied by the T21 factor $2x$, vanishes
as $O(x)$. A nonzero limit under these hypotheses would refute it.

**Proof.** Differentiate the shift identity. The static force vertex
projected onto uniform displacement vanishes, as does the read vertex.
Analyticity makes each projected vertex $O(|k|)$. Their product cancels
the $1/x$ static pole. All gapped contributions remain bounded before
multiplication by $2x$. The argument applies along any fixed direction
in higher dimensions under a uniformly elliptic stiffness. It excludes
singular normalization such as division by a vanishing group velocity.
Merely removing the uniform Fourier component by hand does not imply
an analytic zero. A coupling to $\phi_j$ times a density with its spatial
mean subtracted is nonlocal and evades the proof.

## Source and probe in one Hamiltonian

Use unit lattice spacing, oscillator mass and $\hbar$ in reference
units. There are $N$ periodic cells. Write $D\phi_j=\phi_{j+1}-\phi_j$,
$\sigma=D\phi$, $G=D^T D$, and let $\psi_j$ be a two-orbital fermion.
For Hermitian $M,L$ use the bond observable

$$
 B_j(M,L)=\tfrac12(\psi_j^\dagger M\psi_j+
 \psi_{j+1}^\dagger M\psi_{j+1})+
 (D\psi_j)^\dagger L (D\psi_j).
$$

Take the autonomous model

$$
 H=\tfrac12\pi^T\pi+\tfrac12\phi^T K\phi+
 \sum_j [B_j(A,T)-\lambda\sigma_j B_j(M,L)],\qquad
 A=\Delta I+\Omega X,\quad T=\mathrm{diag}(t_1,t_2).
$$

Start with $K=G$. Require $\Delta>|\Omega|$, positive hopping energies
$t_i$, and weak strain. The term $\Omega X$ interconverts orbitals
while preserving total number. With $t_1=t_2$ and $M=L=I$, exchange
by $X$ is exact, including for nonzero conversion. The matter plus
field energy including interaction is conserved in closed evolution.
A static force experiment **clamps** the source, so it is a conditional
susceptibility of this Hamiltonian. No claim is made about the cost of
the clamp or autonomous equilibration.

**Static source.** Prepare one particle in a local spinor $w_s$ at cell
zero and compare to a uniform incoherent mixture of its translations.
Both have exactly one particle and the same total bare energy
$E_s=w_s^\dagger(A+2T)w_s$. Each of the two incident bonds contains
half this energy. The bare energy redistribution is $E_s m_j$, with

$$
 m_j=\tfrac12(\delta_{j,0}+\delta_{j,-1})-1/N .
$$

The corresponding force follows by differentiating the same Hamiltonian.
It is $\lambda E_s s_s D^T m$, with
$s_s=w_s^\dagger(M+2L)w_s/E_s$. This includes kinetic and conversion
energy in the denominator. For bond-centered Fourier phases the
nonzero harmonics of $m$ equal $\cos(k/2)$ in the unnormalized transform.
The input redistributes energy at fixed total. The susceptibility cannot
predict response to a change of the total energy at $k=0$.

**Propagating readout.** Write $e=2-2\cos p$ and
$h(e)=A+eT$. Take a nondegenerate band of energy $E_a(p)$ with normalized
spinor $u_a(p)$ and velocity $v_a=\partial_p E_a\ne0$. For the transfer
from $p-k/2$ to $p+k/2$ a unit bond strain harmonic has orbital vertex

$$
 W(p,k)=M\cos(k/2)+2[\cos(k/2)-\cos p]L.
$$

This follows by inserting the two plane waves into $B_j$.
The forward limit $b_a=u_a^\dagger(M+eL)u_a$ determines the local
band shift $-\lambda\sigma b_a$. In a slowly varying strain measure
either the negative fractional frequency change at fixed momentum or
the negative fractional group-speed change there. Their respective
coefficients per $\lambda\sigma$ are

$$
 u^E_a=b_a/E_a,\qquad u^v_a=\partial_p b_a/v_a .
$$

The derivative acts on the eigenvectors too. One can use a packet
many cells wide and much shorter than $1/|k|$ for the local band
approximation. These are forward response coefficients. A nonuniform
harmonic mixes momenta rather than shifting a global plane wave's
diagonal energy at first order. A ring with periodic displacement
admits no constant nonzero strain. The constant-strain derivative is
a local calibration, also obtained as the limit of $W(p,k)$.

**Dynamics.** At imaginary frequency $i\nu$ the strain response to a
prescribed oscillating bond load is exactly
$R(k,i\nu)=x/(K(k)+\nu^2)$ for $k\ne0$. Continue
$\nu^2\mapsto-(\omega+i0)^2$ for retarded response, away from the
resonance. In the static limit the strain per unit actual bare energy
harmonic is $\lambda R s_s$. For either local observable $r=E,v$ the
two-by-two forward susceptibility and its T21 diagnostic are

$$
 \chi^r_{as}=\lambda^2 u^r_a s_s R,\qquad C^r_{as}=2x\chi^r_{as}.
$$

This is the mediated contribution with source fixed, probe dilute and
free band vertices, to leading order in $\lambda$. It gives the
response of the local band parameters to strain. A moving packet's
full time-dependent scattering includes additional kinematics. Divide
by the actual energy harmonic only where it is nonzero. For a unit
localized source multiply by $E_s\cos(k/2)$ for nonzero $k$.

For $K=G$, taking frequency to zero first gives $R=1$ at every nonzero
$k$. Taking momentum to zero first at fixed nonzero frequency gives
zero. **Both iterated limits of $2xR$ vanish.** The same is true off
resonance for real frequency in these iterated limits. This is not
uniform near the acoustic pole. The uniform displacement is a free
coordinate disconnected from force and readout. Fix its mean and
momentum separately. Static response in real space is the original
bond profile minus its mean. The mediator is gapless and the response
between separated sources has no long-range static tail on the line.

### Numerical controls

At $\Delta=3$, $p=\pi/3$, $M=L=I$, take $w_s$ to diagonalize $h(2)$
and order both source and probe by increasing energy. In the unsplit
degenerate case use orbital labels. The matrices below give
$\chi/(\lambda^2 R)$ with semantically distinct source columns and
probe rows.

| $\Omega$ | $(t_1,t_2)$ | Frequency rows | Group-speed rows |
|---:|---|---|---|
| 0 | (1,1) | (0.3000, 0.3000) and (0.3000, 0.3000) | (0.6000, 0.6000) and (0.6000, 0.6000) |
| 0.5 | (1,1) | (0.3810, 0.3117) and (0.2963, 0.2424) | (0.6667, 0.5455) and (0.6667, 0.5455) |
| 0.5 | (1.5,0.5) | (0.4694, 0.2978) and (0.3284, 0.2083) | (1.1955, 0.7585) and (0.5709, 0.3623) |

Exchange symmetry still holds in the second row. The even and odd
energy eigenmodes are distinct symmetry representations. Their
bare energies differ but the strain interaction does not count the
conversion term. Equal sensitivity per particle is insufficient.

## Which couplings can hide in spectroscopy?

**Finite test.** Let $\Omega(t_1-t_2)\ne0$ and retain the affine
two-by-two band and vertex above. Suppose the same fractional
frequency coefficient $z$ is found on both bands at three distinct
values of $e$. Then for one constant Hermitian $S$,

$$
 M+eL=z h(e)+i[S,h(e)]\quad \text{for every }e .
$$

Conversely this form gives $u_a^E=u_a^v=z$ wherever measured. It
also gives $s_s=z$ on localized eigenvectors of $h(2)$.

**Proof.** The residual after subtracting $zh$ has zero diagonal in
the band basis at each test momentum. Its trace is affine and thus
vanishes identically. Write its remaining Pauli vector as $r_0+e r_1$.
With $d=(t_1-t_2)/2$ the other condition is

$$
 (r_0+e r_1)\cdot(\Omega,0,ed)=0 .
$$

Three roots annihilate the quadratic. Its three coefficients impose
three independent constraints on six real coordinates. The map
$S\mapsto i[S,h(e)]$ on traceless Hermitian matrices is injective,
since only scalars commute with both $X$ and $Z$. Its three-dimensional
image is contained in the residual space, giving equality. Two
momenta yield only four independent tests on the original eight real
coordinates and can miss a nonzero quadratic.

The commutator describes an infinitesimal basis rotation for uniform
strain. It can have nonzero matrix elements in a coherent spinor.
Demanding the same source coefficient for **every** localized spinor
forces $[S,h(2)]=0$, which still permits a rotation about that one
axis. Testing all spinors also at a different kinetic expectation
forces $S$ scalar. Thus a successful forward test alone cannot certify
that all energy, including coherent excitations, sources the field.

## Change only the stiffness

Take $K=G^2$ in the same finite Hamiltonian. Now the acoustic dispersion
is replaced by a quadratic frequency. The static strain response is
$1/x$ and $2xR=2$, though the reverse iterated limit is still zero.
The shift remains exact. Taking $M=A,L=T$ explicitly would give the
same limiting gain $2\lambda^2$ for every tested band and source.
That choice inserts energy coupling. The shift does not select it.
Any residual positive spring term $\eta G$ changes $xR$ to
$x/(x+\eta)$ and removes the static gain at long wavelength.

There is also a cost. Minimize the field energy with the clamped
bond charge $m$ of unit strength. The energy lowering on the ring is

$$
 -\frac1{2N}\sum_{l=1}^{N-1}\cot^2(\pi l/N)
 =-\frac{(N-1)(N-2)}{24N}.
$$

Indeed $\sum_{l=1}^{N-1}\csc^2(\pi l/N)=(N^2-1)/3$ by twice
differentiating the log of the sine product for $\sin(Nt)$ and
comparing the constant terms at $t=0$. The lowering scales as the
square of the applied charge. Fixed charge has no finite dressing
energy in this one-dimensional limit. Preserving weak local strain
requires reducing the forcing or changing the infrared setup.
The static derivative must be taken before increasing system size.
This divergence need not persist in three dimensions.

## Evidence and context

Run **python check.py shift_gain**.
[The script](../simulations/shift_gain.py) checks symbolic ranks and
limits, a 24-cell single-particle matrix, numerical band derivatives
(step $10^{-5}$, tolerance $3\times10^{-9}$), and projected oscillator
solves on 8 through 128 cells at $\nu=0,1/8$. Fourier tolerance
$2\times10^{-7}$ allows for the fourth-order operator's conditioning.
The static acoustic factor $xR$ at $k=2\pi/N$ drops from 0.585786
to 0.002409. For the bending control it stays 1. The general argument
and the interpretation of the measurements are analytic, subject to
independent review.

[Bardeen and Shockley](https://doi.org/10.1103/PhysRev.80.72) relate band
shifts to elastic dilation. [Watanabe and Vishwanath](https://arxiv.org/abs/1404.3728)
analyze low-energy coupling of Goldstone modes to quasiparticles.
[Griffin et al.](https://arxiv.org/abs/1308.5967) discuss enhanced
symmetries for higher-order dispersion. Soft derivative vertices
and tuned dispersion are established mechanisms. The narrower test
here separates the source, frequency and speed coefficients, including
the rotation that three-momentum spectroscopy cannot remove. [T24](charge-motion.md)
replaces the shift by a gauge constraint. [T25](constraint-gain.md)
tests a different, tensor constraint class.
