# T94 · A redistribution test forces transport of the spin axis

**P09d.16 under [A97](../assumptions/).** For the quantum bond in [T93](hidden-stress.md), hold the sum of three positive interaction strengths fixed. If the exact ground energy is affine even on one generic redistribution segment, a common product hop must carry the three local axes consistently, up to joint reversal. For the axis-preserving branch the whole source acts through the sum in its ground sector. We give a quantitative bound even with an interacting environment. An entangling link evades the conclusion about individual spins.

This test measures the cost of changing **couplings** at the source. It is stronger than matching total energies by adjusting a reserve. It is distinct from occupying different eigenstates at fixed couplings. It does not follow from the existence of observers.

## 1 · Isolate one two-value field coordinate

Work at fixed marks. Go to the local spin eigenbases separately at field values $-,+$. The T93 triplet and the rest of the periodic chain have the form
$$
H(d)=
\begin{pmatrix}
 R_-+c_- D(d) & -j\,U^{\otimes3}\\
 -j\,(U^\dagger)^{\otimes3} & R_++c_+ D(d)
\end{pmatrix},\qquad
D(d)=\sum_{i=1}^3 d_i(q_i-1/2).
$$
Here $q_i=0,1$ are upper-level projectors in these frames. Each $R_z$ is any Hermitian operator on the remaining finite system, including the other spins, field hopping away from the source and the neighboring field interactions. Tensor identities are implicit. The field hop has magnitude $j>0$, is identity on the rest and acts by the **same** unitary $U$ on each source spin in the local frames. Only the scalars $c_z$ are required positive. All these data are independent of $d$. In T93, $j=\Omega/2$ and $c_z=\|(I+g z M)n\|$. A bare field flip usually has a nontrivial $U$ because the two spin bases differ.

Let $A,D$ denote two strength vectors, with positive entries and equal sums. Use $\delta=D-A$ with all three differences nonzero and of distinct absolute values. Define the partition excess
$$
\eta= E((A+D)/2)-[E(A)+E(D)]/2,\quad E(d)=\min\operatorname{spec}H(d).
$$
The function is concave by minimization of affine expectation values. Write $p=|U_{00}|^2$, $r=3j^2 p(1-p)$ and $W$ for a positive upper bound on the two endpoint spectral widths. Let $\rho$ be half the smallest spacing of the seven values $\{0,\pm\delta_1,\pm\delta_2,\pm\delta_3\}$ multiplied by $\min(c_-,c_+)$.

**Finite theorem.**
$$
\boxed{\displaystyle \eta\ \ge\ \frac{\rho^2}{4W}\frac{r}{W^2+r}.}
$$
Thus $\eta=0$ forces $p=0$ or $1$. In a continuous family satisfying this equality from aligned zero deformation, $p=1$ throughout. A single exact measurement cannot distinguish axis reversal from alignment by this bound. The constants can be conservative.

## 2 · Proof without a nondegenerate ground-state assumption

Take any unit midpoint ground vector $v$. Denote the two positive endpoint Hamiltonians after subtracting their ground energies by $B_0,B_1$. Then $\langle B_0+B_1\rangle_v=2\eta$, and $B_i^2\le W B_i$. With $\gamma=E(D)-E(A)$,
$$
\|(H(D)-H(A)-\gamma)v\|^2
=\|(B_1-B_0)v\|^2\le4W\eta .
$$

Within a fixed field sector the difference has eigenvalues $c_z$ times subset sums of $\delta$, since $\sum_i\delta_i=0$. Zero corresponds to $000,111$. Each of the other six values belongs to one basis string. For each $z$ let $P_z$ retain the eigenspace of the value nearest $\gamma$, breaking a tie arbitrarily, including all environment states. Let $P$ be their direct sum. Every discarded eigenvalue is at distance at least $\rho$ from $\gamma$. With $y=\|(I-P)v\|^2$ we have $\rho^2 y\le4W\eta$.

**Three spins are useful here.** Between either pair of retained source spaces the squared norm of the compressed product link is bounded by
$$
p^3+(1-p)^3=1-3p(1-p).
$$
For two single strings the square is a product of three factors $p$ or $1-p$. For one polarized pair and one nonpolarized string the sum of squares is $p(1-p)$, no larger. For two polarized pairs the two-by-two block consists of the cubed entries of $U$. Its columns remain orthogonal because the two summands in their original inner product cancel and the power is odd. Each squared column norm is exactly $p^3+(1-p)^3$. This argument remains valid tensored with the environment.

The diagonal blocks of the midpoint Hamiltonian $H_m$ preserve $P$. The two directions of the hop land in orthogonal field sectors, so
$$
\|(I-P)H_m Pv\|^2\ge r(1-y).
$$
Since $v$ is a midpoint eigenvector the same norm is bounded above by $W^2 y$ by moving the discarded part to the other side of the eigenvector equation. The midpoint spectral width is at most $W$ by the variational bounds on its two extreme eigenvalues. Combining the two estimates proves the theorem. There is no perturbative approximation in this argument.

**Converse.** If the link preserves the axis, diagonal phases can be absorbed into one field block because all remaining terms in that block commute with them. For a fixed string, both $c_z$ are positive, so the lowest energy comes from $000$. The reduced field and environment depend on the strength vector only through $\sum d_i$. For a joint reversal, relabel the upper block by complementing all three bits. Its coefficient of $D(d)$ changes sign. The lowest eigenvalue as a function of the scalar $D(d)$ is concave and hence minimized at one of the two endpoints $\pm\sum d_i/2$, again independent of the partition. This does not guarantee the same chosen environment state if ground states are degenerate.

**Failure beyond the hypothesis.** A link that mixes $001$ and $010$ by a nontrivial unitary while fixing $000$ leaves the fully polarized ground result intact. Indeed in each block $D(d)\ge-\sum d_i/2$, and the environmental Hamiltonian with scalar hopping is attained on the common $000$ sector (a unitary on the source can be removed from the scalar lower bound). The link can entangle excited states. No ground-sector comparison forces its excited action.

## 3 · Repair in the actual ring

Take $M=I+\omega\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ with $\omega=.5$. Define
$$
c_z=\sqrt{(1+gz)^2+g^2\omega^2},\qquad
\vartheta_z=\operatorname{atan2}(gz\omega,1+gz).
$$
At the reference marks the spin axes lie in the $X,Z$ plane. Let $\mathcal U$ rotate each spin about $Y$ by $-\vartheta_z$ conditional on its bond field. Conjugate by the T93 mark frames at other readings. Replace **only** the transverse field kinetic operator $K=-\Omega\sum X^f_e/2$ by $\mathcal U K\mathcal U^\dagger$. The physical spin probe remains fixed. This is a distinct interaction from the bare model, with the same frozen Hamiltonians. It realizes $U=I$ in the local eigenframes.

In the rotated description, every spin index is conserved. On the all-lower branch the exact field problem is
$$
K-\kappa\sum_{e\sim l}Z^f_e Z^f_l
-\frac12\sum_e c_{Z_e^f}\sum_\nu d_{e\nu}.
$$
It retains arbitrary quantum fluctuations of the four field spins. The measured sensor polarization is the average of
$$
 m_z=\frac{b_r(1+gz)+a_r gz\omega}{c_z}
$$
over its two field values. This follows by transforming the probe into the rotated description. Choosing an apparatus that follows the spin axes instead would remove the angular reading. A common law coupling the reference to the field has still to be explained. Each fixed excited index block also reduces exactly, now with the corresponding **signed** sum. These conserved labels are a severe restriction on matter dynamics.

### Numerical comparison

Choose $A=(.44,.70,.96)$, $D=(.2,.9,1)$, $g=.12$ and the T91 ring. This is the fixed-sum experiment. T93 §4 separately rematches the full energy after relaxation.

| Kinetic link | Midpoint excess | $E(D)-E(A)$ | Change of opposite polarization |
|---|---:|---:|---:|
| Bare field flip | $5.0080093\times10^{-6}$ | $-4.5475676\times10^{-5}$ | $-3.9088462\times10^{-7}$ |
| Axis transported | $4.4\times10^{-14}$ | $1.4\times10^{-14}$ | $1.9\times10^{-15}$ |

The bound for the bare link with $p=.9963081113$, $W=21.94853$ gives $1.16916\times10^{-10}$, positive but far below the observed excess. The second row is consistent with exact equality. Increasing the first gap by .26 at fixed other strengths in the repaired model changes the remote polarization by $+.000175094$ and **lowers** total ground energy by .133922. Raising a gap strengthens binding in our sign convention. This is not an injection of positive energy. Occupying an upper branch in T93 is the positive-energy control.

**Reproduction.** Run **python3 check.py hidden_stress split_rigidity**. [Ring calculation](../simulations/hidden_stress.py) compares the full 1,024-state spin and field problem with the independent 16-state reduction at tolerance $10^{-11}$. [Bound checks](../simulations/split_rigidity.py) include the ring width by the operator triangle inequality, all retained-block types, 128 seeded complex links (seed 9401), reversal and an entangling counterexample. [Lean](../formal-proofs/ObserverGravity/Relations.lean) checks the polarized sector classification, cubic loss and final scalar implication given the spectral estimates. It does not prove the operator inequalities.

**Scope and precedent.** Ground energy concavity is a variational fact. See also [the density-functional analysis of the Dicke model](https://arxiv.org/abs/2409.13767) for related spin and field inverse questions. Spin dressing, basis-dependent derivative couplings and the need to transform the kinetic term have long precedent, including [adiabatic gauge potentials](https://arxiv.org/abs/1602.01062) and [scattering equivalences](https://arxiv.org/abs/1001.4523). The specific finite redistribution bound and its use as a test of a common product link appear worth independent review. No priority claim.

**Next falsifier.** Test whether the link can be constrained without varying couplings, using energy exchange between occupied levels of one autonomous Hamiltonian. Introduce mixing within the source, keep the same reference and test the response of the reference's own energy. An insensitivity postulate for arbitrary redistributions is still additional physics. No gravitational field equation, long-range law or universal proper time has been deduced.
