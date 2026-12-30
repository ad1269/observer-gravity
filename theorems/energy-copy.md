# T23 · Can a separate field carry the local energy constraints?

**P09b, A24.** Energy conservation is exact on the unit transverse
Ising path. Write its Hamiltonian as a sum of $2n-1$ terms $P_i$,
one $X_j$ per site and one $Z_j Z_{j+1}$ per bond, $n\ge2$.
Each term obeys a local continuity equation with antisymmetric
currents $i[P_j,P_i]$ into term $i$ in units $\hbar=1$.

Test a stronger proposal. At a fixed instant let a separate field
supply a Hermitian observable $F_i$ for each local energy. For a
Gauss law this could be a flux divergence divided by the coupling.
Allow **every** such operator on any finite field space and every
joint state. Divide energies by the unit coupling and set

$$
 D_i=F_i\otimes I-I\otimes P_i,\qquad
 e_i^2=\langle D_i^2\rangle,\qquad
 \max_{ij}\|[F_i,F_j]\|\le 2\gamma,\qquad 0\le\gamma\le1.
$$

The test concerns strong constraint defects. Equal means alone are
insufficient. A genuine flux algebra, dynamics or boundary conditions
could further restrict the optimization.

## Sharp tradeoff

The minimum of $\max_i e_i$ is

$$
 \begin{cases}
 \sqrt{1/2-\gamma} & 0\le\gamma\le1/4,\\
 1-\sqrt\gamma & 1/4\le\gamma\le1.
 \end{cases}
$$

In particular an Abelian field cannot copy even one adjacent
anticommuting pair with vanishing error at any system size.

**Lower bound.** Choose anticommuting terms $P,Q$ with corresponding
fields $F,G$. Write $C=F\otimes P+G\otimes Q$,
$q=\langle C\rangle$, $A=\langle F^2+G^2\rangle$. Then

$$
 C^2=(F^2+G^2)\otimes I+[F,G]\otimes PQ,\qquad
 q^2\le A+2\gamma,\qquad q^2\le2A.
$$

The second inequality on $q^2$ follows by bounding the squared norm
of a sum by twice the sum of squares, purifying if needed. The pair's
sum of squared errors $S=2+A-2q$ therefore satisfies

$$
 S\ge 1-2\gamma+(q-1)^2,\qquad S\ge (q-2)^2/2.
$$

The first bound suffices at low $\gamma$. For $s=\sqrt\gamma\ge1/2$,
use the first when $q\ge2s$ and the second otherwise. Both give
$S\ge 2(1-s)^2$ in their respective ranges. At least one squared
error is at least $S/2$.

**Attainment on the whole path.** Pair every matter spin with a
field spin in a Bell state. In one flag sector set $F_i=a P_i^T$
for site terms and $F_i=b P_i^T$ for bonds on the mirror spins.
Swap the coefficients in a second sector. Weight both sectors
equally. Choose $a,b$ as the roots of $t^2-t+\gamma=0$ below
the crossover, and $a=b=\sqrt\gamma$ above. All commutator norms
are at most $2ab=2\gamma$. Since each transposed operator acts on
the Bell pairs exactly like its matter counterpart, each squared
error is $[(1-a)^2+(1-b)^2]/2$, attaining the stated minimum.

This requires $n$ mirror qubits and one shared flag. A fully local
version uses one flag per site, prepared in the equal mixture of the
two uniform strings. Use the local flag on each site term. On each
bond use the corresponding weight when the two flags agree and
**zero** otherwise. Every anticommuting pair then has coefficient
product either $ab$ or zero, including on the unused flag sectors.
All field observables have support on at most two neighboring sites.
This is a static witness. Preparation of correlated flags, enforcement
of constraints and realization as divergences are additional problems.

## Even exact noncommuting copies lose the bare currents

Let $\Pi$ project onto a code with $\|D_i\Pi\|\le\epsilon_i$.
For any bare matter operator $B$, suppressing identities,

$$
 \|\Pi[P_i,B]\Pi\|=\|\Pi[D_i,B]\Pi\|
 \le 2\epsilon_i\|B\|.
$$

Only independence of the two tensor factors entered. At zero defect
every reduced matter state commutes with every $P_i$ by trace duality.
Commutation with each $X_j$ leaves products of $X$ and identity.
Commutation with every bond forces the same choice throughout.
Thus all matter marginals are

$$
 \rho_m=2^{-n}(I+c\prod_j X_j),\qquad |c|\le1 .
$$

All bare term means and exchange-current compressions vanish.
The code is possible, for example with exact Bell mirrors. It
cannot represent a cold matter sector. Indeed choosing $B=P_iP_j$
for an anticommuting neighbor gives $|\langle P_j\rangle|\le\epsilon_i$.
A ground-state marginal would require
$\max_i\epsilon_i\ge n/(2n-1)$ by the variational state with all
$X_j=-1$.

The current bound generalizes to arbitrary bare energies $h_i$.
For $D_i=F_i-g h_i+R_i$ it becomes
$|g|\|\Pi[h_i,B]\Pi\|\le 2(\epsilon_i+\|R_i\|)\|B\|$.
An order-one bare signal at weak coupling cannot survive defects
and mixed corrections both $o(|g|)$. Dressed observables involving
the field, different energy partitions and genuinely mixed sources
require separate tests. The sharp constants concern this partition.
No field spectrum follows from an equal-time constraint.

## Checks and context

Run **python check.py energy_copy**. [The script](../simulations/energy_copy.py)
checks polynomial identities, dense mirror kernels, current
compression and the attaining states through four sites. Its
independent complex-field checks are numerical. The analytic proof
awaits review. [CopyBound.lean](../formal-proofs/ObserverGravity/CopyBound.lean)
checks the rational scalar optimization conditional on the two bounds,
including residual estimates. See [Lean scope](../formal-proofs/).

[Herbut and Damnjanović](https://arxiv.org/abs/quant-ph/0004085)
study exact twins on a state.
[Branciard](https://arxiv.org/abs/1304.2071) studies errors of
compatible approximations. Here the field commutator budget varies
and field actions are separate from matter actions.
[Donnelly](https://arxiv.org/abs/1109.0036) studies representation
sectors of gauge-theory marginals. [Marolf](https://arxiv.org/abs/1409.2509)
derives frozen bulk dynamics from a boundary Hamiltonian.
[Donnelly and Giddings](https://arxiv.org/abs/1507.07921) construct
nonlocal dressed observables. The candidate contribution is the
explicit interpolation for this copy problem and its simultaneous
saturation on a path. No priority claim.
