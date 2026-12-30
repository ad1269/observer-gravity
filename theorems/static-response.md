# T21 · What must couple to the long-range field?

**Status.** Conditional linear response test [A05, A22](../assumptions/).
It separates common timing, response to energy density and universal
coupling. It changes the local response assumption of [T20](cost-curvature.md)
and keeps the observation rule. No microscopic mediator is derived.

## Why local slowing fails

For this test only, identify the observed metric with a spatial metric
on a time-symmetric slice, fix a common lapse calibration, set $c=1$
and linearize around flat space. Write $g_{ij}=\delta_{ij}+h_{ij}$.
Gauss contraction and the linearized scalar curvature give

$$
 \mathcal C=\sum_{i<j} K_{ij}=R^{(3)}/2
 =\tfrac12(\partial_i\partial_j h_{ij}-\Delta h_{ii})
 \quad\text{to first order.}
$$

The target $\delta\mathcal C=8\pi G\sum_s\delta\rho_s$ uses
independently varied energy densities with the same units. This is an
external comparison with the Einstein constraint, never a cost axiom.
For $k\ne0$ and $P_T=I-\hat k\hat k^T$,

$$
 \widehat{\mathcal C}=\tfrac12 |k|^2\,\mathrm{tr}(P_T\hat h).
$$

Any bounded static susceptibility $\hat h/\hat\rho_s$ gives vanishing
gain at long wavelength. This includes fixed, uniformly integrable
short-range response kernels. A nonzero gain demands a $1/|k|^2$
term in the transverse trace. The other tensor components are
underdetermined. Local microscopic equations can have singular static
response, so this argument does not exclude local Hamiltonians.

For a conformal cost $g=e^{2f}I$ in three dimensions,
$\mathcal C=-2\Delta f$ at first order. A speed law depending
pointwise on the density has gain proportional to $|k|^2$.
T20's uniform-load example shows the problem even at finite amplitude.

## Change one assumption · let the slowness respond through a field

Use the same link weights with $q_a=e^{-f_a}$ for probe $a$.
Replace instantaneous pointwise control by a prescribed static
equilibrium. For a finite number of real fields $\phi$ minimize

$$
 \mathcal E[\phi]=\int
 \left[\tfrac12|\nabla\phi|^2+\tfrac12\phi^T M^2\phi
 -\phi^T\sum_s v_s\,\delta\rho_s\right]d^3x,
 \qquad f_a=u_a^T\phi .
$$

Here $M^2$ is symmetric positive semidefinite, the gradients have been
canonically normalized, and fields and couplings are in common
reference units. Use a periodic box with mean-zero perturbations and
zero field mean. The omitted constant mode matters for global energy.
Work at fixed nonzero $k$ in the linear regime **before** increasing
the box. For a gapless field the perturbation amplitude may have to
shrink faster than $|k|^2$. Equilibration time has not been priced.
The field and interaction energy at the minimum are second order in
the source perturbation at fixed $k$. The quadratic model by itself
does not stabilize arbitrary dynamical matter.

The static gain is

$$
 C_{as}(k)=2 |k|^2 u_a^T(|k|^2 I+M^2)^{-1}v_s
 \ \longrightarrow\ 2(P_0 u_a)^T(P_0 v_s),\qquad
 P_0=\mathrm{proj}_{\ker M^2}.
$$

This follows by diagonalizing $M^2$. A positive squared mass $m^2$
contributes a factor at most $|k|^2/m^2$. Arbitrary bounded local
susceptibilities added to $f$ change the gain by $O(|k|^2)$. A lattice
spring energy gives the same formula for a matched lattice Laplacian
with $|k|^2$ replaced by $4\sum_j\sin^2(k_j b/2)/b^2$ at spacing $b$.
Introducing this field supplies a possible pole. Its existence and
its couplings remain physical inputs.

## A test using the same systems as sources and probes

Add **reciprocity in fixed units**, $u_a=v_a$. This is stronger than
time reversal of the links. It need not follow from a Hamiltonian whose
source energy and signal speeds are different observables. With
$z_a=P_0 v_a$, the limiting matrix is twice their Gram matrix. Hence

$$
 C_{aa}(0^+)+C_{bb}(0^+)-2C_{ab}(0^+)=2\|z_a-z_b\|^2 .
$$

**Criterion.** All limiting gains equal one positive constant iff all
projected couplings are the same nonzero vector. The contrast proves
necessity pairwise. Substitution proves sufficiency. One can vary
every massive coupling while keeping the limiting gain fixed. Even
one massless field only guarantees rank at most one. A matrix of
identical nonzero entries requires more.

* Equal self responses alone fail. Take $z_1=(2,1)$ and $z_2=(2,-1)$.
  The gain matrix has diagonal 10 and off-diagonal 6.
* If every gain is within $\epsilon$ of one number, then
  $\|z_a-z_b\|\le\sqrt{2\epsilon}$. A contrast bounded away from zero
  rules out universality. Significant negative contrast rejects this
  reciprocal positive quadratic class, subject to correction terms.
* Without reciprocity only the projected pairings are tested. For
  example $P_0u_a=(1,t_a)$ and $P_0v_s=(1,0)$ hide every $t_a$.
* A sufficient symmetry is transitivity on the species with the
  massless subspace pointwise invariant and an equivariant coupling
  map. Projection then gives equal vectors. A symmetry permuting
  multiple massless fields can leave unequal vectors and equal
  diagonals. A nonzero common projection still needs explanation.

[Response.lean](../formal-proofs/ObserverGravity/Response.lean)
checks the pairwise identity and equivalence for finite integer
coordinates, including common-denominator rescalings. The projection
limit and the gravitational interpretation are outside Lean.

## Calculation and limits

Run **python check.py cost_curvature**. The [script](../simulations/cost_curvature.py)
solves the static two-field linear systems with columns $(1,1),(1,-2)$
and $M^2=\mathrm{diag}(0,1)$. At $|k|=1/512$ the largest error from
gain 2 is $3.052\times10^{-5}$. Changing only the second massless
coupling to 2 gives a limiting gain spread of 6. Giving the first
field squared mass $1/4$ instead makes the maximum gain tend to zero.
These are deterministic checks of formulas. The protected example
chooses shared couplings by hand. A scalar field can pass this test
with no tensor radiation or deformation algebra.

For background see [Gourgoulhon](https://arxiv.org/abs/gr-qc/0703035)
on the constraint and conformal decomposition and
[Sindoni](https://arxiv.org/abs/1011.4411) on long-range potentials,
symmetry and equivalence in a multicomponent analogue. The pole and
Gram identities are elementary. The use here is a falsification test
for proposals linking cost to gravitation. [P09b](../open-problems/P04.md)
asks whether the required projection follows from microscopic
interactions rather than an input to the readout.
