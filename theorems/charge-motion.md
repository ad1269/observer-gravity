# T24 · Can a commuting local charge follow kinetic energy?

Use [A25](../assumptions/). For $H=\sum_x h_x$ with finite-range
terms, $\dot h_x=i\sum_y [h_y,h_x]$ is a local continuity law.
It supplies no independent field, field energy, gauge redundancy or
restriction on physical initial data. [T23](energy-copy.md) tests
recording the individual terms. Here the partition is allowed to vary.

## A charge test insensitive to regular density improvements

Let $Q(k)$ be a translation-covariant Fourier density, using the
convention that it transfers momentum $k$. Assume its uniform
generator $Q(0)$ is Hermitian and diagonal on a chosen mobile branch
with eigenvalue $q(p)$. In a smooth local choice of states suppose the
one-particle form factor $F(p,k)=\langle p+k|Q(k)|p\rangle$ is regular
with $F(p,0)=q(p)$. Suppress the momentum delta function. Work with
finite-volume normalized states and a smooth band limit. These are
source matrix elements before imposing a physical-state projection.
A total constraint that annihilates all physical states would give
only the zero charge in this test.

The following identity is exact, including possible intermediate states
outside the branch, because the uniform generator acts at either end.

$$
 \langle p+k|[Q(0),Q(k)]|p\rangle
   =[q(p+k)-q(p)]F(p,k).
$$

**Conclusion.** If the commutator vanishes, $q$ is constant on every
connected graph of nonzero form factors. In a smooth connected band
every nonzero value is locally constant and its level set is closed,
so the charge is constant throughout. If $q$ approximates $gE(p)+b$
uniformly then the error is at least
$|g|(\sup E-\inf E)/2$. This estimate is sharp for unrestricted
constant real charges. Purely Abelian generators cannot carry the
whole energy of a dispersing band under these hypotheses.

**Necessary bracket.** For a differentiable band and direction $w$,

$$
 \lim_{\epsilon\to0}
 \frac{\langle p+\epsilon w|[Q(0),Q(\epsilon w)]|p\rangle}{\epsilon}
 =q(p)\,w\cdot\nabla q(p).
$$

For $q=g E$ this is $g^2 E\,w\cdot v$ with $v=\nabla E$. A spatial
divergence added to the density changes $F$ by $O(k)$ for regular
matrix elements, so the leading coefficient is unchanged. An
$o(|k|)$ commutator in this matrix element fails just as an exact
zero does. This is a necessary spatial current, not a proof of the
off-shell deformation algebra. Singular dressings, missing charged
states, boundary terms without a regular local density or a constraint
commutator canceled by additional sectors require separate analysis.

**Ring check.** Take the one-particle chain with gap 3 and hopping
$-1$, so $E=3-2\cos p$. Each site takes a fraction $r$ of its
forward bond and $1-r$ of the preceding bond. Direct evaluation gives

$$
 F=3-(e^{ip}+e^{-i(p+k)})(r+(1-r)e^{ik}).
$$

At $p=\pi/2$ the slope is 6 independently of $r$. The real part of the
finite quotient at $k=2\pi/N$ goes from 6.592819 at $N=16$ to 6.095687
at $N=128$. The endpoint partitions have opposite imaginary corrections.
The particle density has uniform charge 1 and zero commutator. Even
optimizing the constant charge would miss the energy by at least 2
at one end of this band.

## Change the symmetry · a local gauge law with an actual pole

Take a noncompact link coordinate $A$ and its canonical electric
momentum $E_{\rm f}$, in units of lattice spacing, coupling, wave
speed and $\hbar$ equal to one. The field Hamiltonian in three
dimensions is $(\|E_{\rm f}\|^2+\|\mathrm{curl}\,A\|^2)/2$.
Couple matter by the link phase in
$\psi_y^\dagger e^{iA_{xy}}t\psi_x+\mathrm{h.c.}$ with either overall
hopping sign. Under $\psi_x\to e^{i\chi_x}\psi_x$,
$A_{xy}\to A_{xy}+\chi_y-\chi_x$ every term is invariant. With
$\nabla$ the oriented incidence matrix, the generator in these
conventions has density $\nabla^T E_{\rm f}-N_{\rm m}$. The local
Gauss constraints commute with one another and with the full
Hamiltonian. They must still be imposed. Energy conservation holds
independently of the charge sector.

Both orbitals have unit charge, so conversion preserves gauge symmetry.
For example the 12-site ring matter control uses onsite matrix
$\left(\begin{smallmatrix}4&1/2\\1/2&6\end{smallmatrix}\right)$ and
negative hopping with $t=\mathrm{diag}(3/4,5/4)$. The one-particle
energies at zero background range from 2.292893 to 8.581139.
Reading the scalar multiplier coupled to charge therefore gives
different fractional frequency shifts per unit energy. A uniform
potential by itself is gauge dependent. The measurable comparison
is a relative phase against a reference in a different potential,
or the response of a compensated static pair. The ring is a test of
the matter vertex. Transverse radiation is tested in three dimensions.

In the empty matter sector the free transverse modes have
$\omega_T^2=x=\sum_i4\sin^2(k_i/2)$. At fixed nonzero Fourier mode
minimize the field energy subject to $\nabla^T E_{\rm f}=\rho$.
The cost is $|\rho|^2/(2x)$, so both the source and a test charge
couple to a genuine $1/x$ kernel. Here $\rho$ is **charge**, not
energy. The field's own waves can carry energy at zero charge.
The static comparison uses an external source or a pair with total
charge zero. A single uncompensated charge is forbidden on the
periodic lattice. No interacting spectral claim in dense matter
is needed.

**One extra canonical pair.** Add a site variable $\theta\to\theta+\chi$
with momentum $P$ and

$$
 H_{\rm extra}=\frac{\|P\|^2}{2m^2}+
 \frac{m^2}2\|\nabla\theta-A\|^2,\qquad
 \nabla^T E_{\rm f}+P=\rho .
$$

The redundancy persists. The transverse dispersion becomes
$x+m^2$ in squared frequency. Minimizing the electric and site
kinetic terms gives $|\rho|^2/[2(x+m^2)]$. At $m=1/2$ and
$k=2\pi(1,1,0)/512$ the normalized static residue is 0.001203,
compared with 1 for the unscreened theory. This control changes the
field content. For the pure gauge field a local $A^2$ term was
forbidden. Gauge redundancy by itself does not protect a gap
against every enlargement.

## Scope and prior work

Run **python check.py charge_motion**. The [script](../simulations/charge_motion.py)
checks exact symbols, finite ring matrix elements, gauge covariance
and longitudinal and transverse mode calculations. It uses Fourier
blocks in three dimensions, without constructing a full cubic lattice.
[Charge.lean](../formal-proofs/ObserverGravity/Charge.lean) checks
the endpoint identity for integer matrix components, propagation of
equalities along nonzero transitions and the width bound. Smooth
limits, physical sectors and the harmonic analysis remain analytic.

[Kapustin and Spodyneiko, Appendix C](https://arxiv.org/pdf/2105.01626)
analyze lattice energy-current ambiguities.
[Hermele, Fisher and Balents](https://arxiv.org/abs/cond-mat/0305401)
construct a spin liquid with emergent photons.
[Anderson](https://doi.org/10.1103/PhysRev.130.439) treats the gap
issue for gauge fields. [Gromov and Abanov](https://arxiv.org/abs/1407.2908)
discuss background time-translation sources. The band identity is
elementary. Its purpose here is to distinguish a conserved internal
charge from an energy-sensitive current before interpreting a pole as
gravity. [T25](constraint-gain.md) tests a different constraint class.
