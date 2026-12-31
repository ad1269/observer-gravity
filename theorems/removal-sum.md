# T62 · What does a quantum boundary actually measure?

**P09d.7 and R1e/R3e under [A65](../assumptions/).** Replace the fixed loads in [T53](harmonic-binding.md) by positive operators on the same matter register. Give the field a coherent boundary. An exact extra term appears in the integrated signal. It measures the energy in transitions out of the ground space induced by removing a field quantum. Two incompatible local couplings to one qubit suffice. In three dimensions the error can survive at arbitrary distance. A finite receiver can distinguish two sources of **equal total ground energy** by this error alone in the leading far field.

## 1 · Model and sum rule

Use unit spacing and $\hbar=1$. A finite connected interior graph has positive Dirichlet Laplacian $L$, with $b=L\mathbf 1$ counting links to fixed exterior amplitude $u>0$. For canonical boson annihilators $c_i$, finite matter and positive semidefinite operators $h_i$ on it, use

$$
a_i=c_i-u,\qquad H(u)=\kappa a^\dagger L a+\sum_i c_i^\dagger c_i h_i,\qquad \kappa>0.
$$

The $h_i$ have energy units. They may act on a shared degree of freedom. There is no free spectator energy. The external boundary fixes phase and amplitude, with no cost assigned for preparing it. This model has quadratic free dispersion and differs from the two-wave model and from the real-coordinate quantization of [T61](quantum-load.md). Neither relativistic dynamics nor a free physical clock follows.

The unloaded ground energy is zero. At fixed finite size the form bounds total occupation up to additive and multiplicative constants, hence has compact resolvent. In the $c$ basis the diagonal block at total number $N$ is at least $\kappa\lambda_{\min}(L)N$, and only adjacent blocks couple, with norm $O(\sqrt{N+1})$. For an eigenvector, at large $N$ its block norm is bounded by $C/\sqrt N$ times the sum of the two neighboring norms. Squaring and summing with successive powers of $N$ gives all number moments. This justifies the commutators below without a Fock cutoff.

For a normalized ground vector $\Psi$ let $Y=H-E$, $E$ its energy. From $[H,c_i]=-\kappa(La)_i-h_i c_i$ we obtain two independent expressions for a measurable flux,

$$
\Phi=\kappa \sum_i b_i(u-\operatorname{Re}\langle c_i\rangle)
=\operatorname{Re}\sum_i\langle h_i c_i\rangle .
$$

The ground energy derivative is $2\Phi$ where differentiable. Multiply the commutator by $c_i^\dagger$ on the left and sum. Since $c=a+u$, the result is

$$
\boxed{D=u\Phi-E=\sum_i\langle c_i\Psi,Yc_i\Psi\rangle
=\sum_{i,j}(E_j-E)|\langle j|c_i|\Psi\rangle|^2\ge0 .}
$$

This is an unnormalized removal spectrum. A coherent part can have large weight at zero cost. Positivity uses the ground state. An excited state can have downward transitions. Defining $M_k$ by replacing the energy factor with its $k$th power, Cauchy–Schwarz gives $D M_3\ge M_2^2$. The same positive moments use $a_i$ in place of $c_i$. The equation $(Y+\kappa L)a\Psi=-f$ with $f_i=h_i c_i\Psi$ is a finite graph version of the [pull-through method](https://arxiv.org/abs/math-ph/0211051).

## 2 · Equality, including degeneracies

Equality holds exactly for sums of ground products of coherent fields and common matter eigenvectors. To see necessity, $D=0$ forces every $c_i\Psi$ into the ground space, hence $[H,c_i]\Psi=0$. Each commutator commutes with every annihilator. The span of all annihilator words on $\Psi$ therefore lies in the finite-dimensional ground space. The commuting restrictions have a simultaneous eigenvector, necessarily $|\alpha\rangle\otimes v$ with a coherent field. The commutator equation implies

$$
(\kappa L+\operatorname{diag}\langle v,h_i v\rangle)\alpha=\kappa u b.
$$

Every component of $\alpha$ is positive by the connected maximum principle. The vector equation then makes $v$ an eigenvector of every $h_i$. Projection on this matter line commutes with $H,c_i$ and the scalar oscillator ground there is unique by completing the square. The projection of $\Psi$ is nonzero since its annihilator words generated the product. Remove that component and repeat on the remaining matter space. Conversely each such product maps back into the ground space under any $c_i$, as does its span.

Commuting loads always pass. Noncommutation alone is insufficient for failure, since a common lowest line could survive. No common eigenvector guarantees failure in every ground vector.

### Why a second-order test misses this

Replace every $h_i$ by $t h_i$. Fix a finite box and suppose $S=\sum_i h_i$ has simple lowest eigenpair $(e,v)$. As $t\downarrow0$ the first-order splitting of the empty field is $u^2 S$. The analytic branch from $v$ is the ground state for small positive $t$. Indeed the perturbation is bounded in the total-number graph norm and the finite vacuum cluster is isolated. Its spectral projection is analytic by the resolvent series, also into the graph domain. In the projected finite matrix divide by $t$ to obtain a simple eigenvalue at zero coupling. Here the graph norm and the norm of the free Hamiltonian plus identity are equivalent at fixed volume.

Put $G=(\kappa L)^{-1}$ and $w_i=\sum_j G_{ij}h_j v$. The first-order perturbation outside the vacuum is a single quantum from the linear term. In the displaced basis with vacuum $\Omega$ this gives $a_i\Psi=-t u\,\Omega\otimes w_i+O(t^2)$ in the free form norm. An unknown first-order change of the vacuum spin drops out. The free Hamiltonian kills this leading vector, so the cross term with the remainder contributes only at fourth order in the sum rule. Consequently

$$
D=t^3 u^4\sum_i\|(S-e)^{1/2}w_i\|^2+O(t^4).
$$

This coefficient is positive unless every $h_j$ preserves the lowest line, since $G$ is invertible. For the two projectors below the spin factors orthogonal to $v$ are opposite with squared norm $1/8$. The coefficient at $u=1$ is $\sqrt2\|G_{\cdot 1}-G_{\cdot 2}\|^2/8$. The expansion has only been justified at fixed volume. The next proof avoids exchanging these limits.

## 3 · A lower bound independent of boundary distance

Use cubic Dirichlet boxes containing the origin and one neighbor, $u=1$, $\kappa=40$, with $Z=|0\rangle\langle0|$ and $X=|+\rangle\langle+|$ on those two sites acting on one qubit. All other loads vanish. Write $e=1-1/\sqrt2$, $\gamma=\sqrt2$ for the bottom and gap of $Z+X$, $c_0=e/2$. The coherent unloaded field times the lower spin gives $E\le e$. Each site satisfies

$$
\|a_i\xi\|^2\le g\langle a^\dagger L a\rangle_\xi,\quad
g=G_{\mathbb Z^3}(0)<.253
$$

by the Dirichlet inverse bound and [T59 §4](boundary-load.md). With $\eta=.013$ we have $\kappa\eta>2g$. Expand each load as a norm square and bound the cross term by Young's inequality. The cost of the two negative $\eta^{-1}\|a_i\xi\|^2$ terms is absorbed by the springs. Thus $H\ge(1-\eta)(Z+X)$ and all unit vectors on $Y\le x$ have upper-spin norm at most

$$
t(x)=\sqrt{\frac{x+\eta e}{(1-\eta)\gamma}}.
$$

In particular $(1-\eta)e\le E\le e$. Also $\|a_i\Psi\|\le\beta=\sqrt{.253e/\kappa}$, so the blank amplitude in the interior does not collapse as in T61.

To force finite-frequency weight set $w=(Z-c_0)\Psi$, $\delta=.03$, $B=100$. On the lower spin the centered projector maps entirely to the upper spin with norm $\sqrt{c_0(1-c_0)}$. A pure upper-spin vector has projection onto $Y\le\delta$ of norm at most $t(\delta)$ times its norm by duality. Subtract the possible error from the upper-spin part already in $\Psi$. This gives

$$
\|1_{Y>\delta} w\|\ge
\sqrt{c_0(1-c_0)}\sqrt{1-t(0)^2}\sqrt{1-t(\delta)^2}-(1-c_0)t(0).
$$

Since field operators commute with $Z-c_0$, the spring energy on $w$ is at most $(1-c_0)^2 e$ and each load costs at most $(1-c_0)^2(1+\beta)^2$. Therefore $\|1_{Y>B}w\|\le(1-c_0)\sqrt{(e+2(1+\beta)^2)/B}$. Subtract this tail and another $\beta$ to replace $w$ by $f_Z=Zc_{\rm origin}\Psi$. The elastic difference $c_0\Psi$ drops out of the window. The remaining norm exceeds .12.

Since $L\le12I$ on the site index and commutes with $Y$, the pull-through equation yields

$$
D\ge\sum_i\langle f_i,Y(Y+12\kappa)^{-2} f_i\rangle
\ge\frac{\delta(.12)^2}{(B+12\kappa)^2}>10^{-9}.
$$

The bound is deliberately conservative. It requires no lower bound on the spectral gap of the entire graph. It is specific to the stated pair, drive and stiffness.

## 4 · An equal-energy record at a deadline

Here is an operational test of the defect, including the quantum fluctuations. Compare §3 with a *scalar* contact $h$ at the origin in the same box of radius $L_{\rm box}$, choosing

$$
h=\frac{E}{1-(L^{-1})_{00}E/\kappa}.
$$

Completing the square gives exactly the same energy $E$ and flux $E$ for the scalar comparator, since $u=1$. The constructed comparison tunes a scalar using the other branch's measured energy. Alternatively fix $h$ from the limiting energy and $g$ if asymptotic equality suffices. The energies decrease to a positive limit under box inclusion by extending the trial vector with coherent sites of amplitude one. The scalar and operator loads can be two conserved sectors of one local block-diagonal Hamiltonian.

Let $R\to\infty$, $L_{\rm box}/R\to\infty$. At every site $x$ of the [T60](deadline.md) collection box $[R,2R)\times[0,R)^2$, uniformly in both branches,

$$
\|a_x\Psi\|\le C/R,\qquad
\operatorname{Re}\langle a_x\rangle=-\frac{\Phi}{4\pi\kappa |x|}
+O(R^{-2}+L_{\rm box}^{-1}).
$$

For the norm, write the pull-through inverse as the time integral of $e^{-sY}e^{-s\kappa L}$. The first factor is contractive, the second has nonnegative entries, and the two source norms are uniformly bounded. Integration gives the static Green bound. For the mean, take the ground matrix element. The finite-box kernel differs from the infinite one by $O(L_{\rm box}^{-1})$ by the harmonic maximum principle on the boundary. The two fluxes differ by at least the fixed lower bound in §3. Thus the difference of real means has one sign and magnitude $\Theta(1/R)$ throughout the mask for sufficiently large $R$. No assumption that the operator branch is coherent was made.

**Receiver.** Give the receiver one simultaneous snapshot, a synchronized local link network and a clock of $T+1$ positions as in T60. Use whole swaps of signal sites into empty unit-frequency memories. Write $m=\min(R,\max(0,T-R+1))$. The optimum binary probability gap is

$$
\boxed{\mathcal D=\Theta\big(\min(1,m^{3/2}/R)\big).}
$$

* At most $m^3$ sites can return. For $N$ such sites displace the common coherent background away in the proof. The expected remaining number is $O(N/R^2)$, bounding the probability outside the vacuum. The trace distance to vacuum is at most its square root by purification. Apply the triangle inequality and data processing.
* A cube of side at least $m/3$ can return. Choose $N$ points from it, restricting $r=\sqrt N/R$ to a sufficiently small positive ceiling. Passively collect the average mode $b_*=\sum_x c_x/\sqrt N$ along the tree of T60. Write $\alpha=\sqrt N$, $d=b_*-\alpha$. The same norm bound gives $\langle d^\dagger d\rangle=O(r^2)$, while the branch difference in $\operatorname{Re}\langle d\rangle$ is $\Theta(r)$.
* Measure the occupation $n_*=b_*^\dagger b_*$ with a binary effect $(1+\sin[\tau(n_*-\alpha^2)/\alpha])/2$ for fixed small $\tau>0$. This needs no additional phase reference. In the displaced number basis of $d$, the exponential of the phase sends the vacuum to a phase times a coherent state of amplitude $\alpha(e^{i\tau/\alpha}-1)$. Its vacuum-to-one and one-to-vacuum entries are both $i\tau+O(\tau^2)$ by the displacement formula and the real symmetric number matrix. The norm of its vacuum-to-higher row or column is $O(\tau^2)$ uniformly for $\alpha\ge1$. In either reduced state the excited block has trace $O(r^2)$, its coherences with vacuum have norm $O(r)$, and the one-to-vacuum entry differs from $\langle d\rangle$ by $O(r^2)$ by Cauchy–Schwarz on number levels at least two. Consequently the sine expectation difference is $2\tau\,\Delta\operatorname{Re}\langle d\rangle+O(\tau^2 r+r^2)$. First choose $\tau$ small, then the ceiling on $r$. This gives the lower bound even for a single sample site. For larger masks take a subarray of order $R^2$.

A nonvanishing gap thus first requires $T-R+1$ of order at least $R^{2/3}$ and order $R^2$ returning sites. With a cap $W$ on the mean work of independent **whole swaps**, the energy cost is $\Theta(N)$ for both branches. The memories receive order one each from the prepared background, the field energy cannot decrease below its ground value, and only order $N$ bounded-expectation terms are changed. Up to constants for budgets above the cost of one site, replace $m^3$ by $\min(m^3,W)$. The large coherent background is a resource. Passive processing, ideal number-dependent readout, the scheduled links and the cost of the clock are separate. No hard battery cutoff, autonomous scheduling or generalized entropy bound follows. The exponent differs from T60 because the infrared fluctuations differ. The tiny analytic coefficient does not promise practical readout at accessible sizes.

## 5 · A controlled limit that restores the static law

Keep the matter support $S$ fixed. Define the unit-drive coherent variational energy

$$
e_{\rm cl}=\min_z\left[\kappa(z-\mathbf 1)^\dagger L(z-\mathbf 1)
+\lambda_{\min}\!\left(\sum_i |z_i|^2 h_i\right)\right].
$$

The function $E(u)/u^2$ is nondecreasing since its derivative is $2D/u^3$ wherever differentiable. It is locally absolutely continuous since $E(u)$ minus its explicit boundary quadratic is an infimum of affine functions. Uniformly in box size,

$$
u^2e_{\rm cl}-C\le E(u)\le u^2 e_{\rm cl},\qquad
C=\kappa\operatorname{tr}L_{SS}+\sum_i\|h_i\|.
$$

Use a coherent product for the upper bound. Complete the spring square in the complementary oscillators and drop the positive term. The Schur complement on $S$ is bounded by $L_{SS}$ and gives precisely the classical minimization over exterior amplitudes. Resolve the identity on $S$ with normalized coherent states, measure $\prod_i d^2z_i/\pi$. The upper symbol of $c_i^\dagger c_j$ is $\bar z_i z_j-\delta_{ij}$ by the number basis integrals. Thus the symbol is bounded below by the classical minimum minus $C$, also for entangled trial states.

In displaced coordinates hold the same state of the $a$ modes while changing $u$ to $v$. The trial energy gives $E(v)\le E(u)+2\Phi(v-u)+M(v-u)^2$ with $M=\sum_i\|h_i\|$. Use $v=u-1$ for $u>1$ to obtain

$$
0\le D\le C+\tfrac u2(C+M-e_{\rm cl}).
$$

Thus $D/u^2=O(1/u)$ uniformly for fixed support and bounded degree. The macroscopic drive can hide the discrepancy in normalized units. The absolute error need not decrease. This limit spends a growing background occupation and does not justify exact universality at finite drive.

## 6 · Reproduction and proof boundaries

Run **python3 check.py removal_sum** with [removal_sum.py](../simulations/removal_sum.py). Join two sites with a single edge and give each one boundary link. Use $\kappa=1$ and the same pair of qubit projectors. Retain displaced levels 0 through 18 and 0 through 24, seed 62 for the eigensolver start. Energies, fluxes and their difference change by less than $5\cdot10^{-9}$ between cutoffs. Compare direct boundary quadrature, local source, centered derivative of energy with step $10^{-4}$, and the first removal moment. The last is an exact infinite-oscillator identity, checked to $2\cdot10^{-9}$ here.

| $u$ | $E$ | $u\Phi$ | $D$ | $M_2^2/M_3$ |
|---:|---:|---:|---:|---:|
| .5 | .051954 | .052689 | .000735 | .000259 |
| 1 | .215248 | .223610 | .008362 | .004719 |
| 2 | .922957 | .974017 | .051060 | .018050 |
| 4 | 3.933295 | 4.059514 | .126219 | .114425 |

The predicted cubic coefficient is $\sqrt2/36=.03928371$ for this graph. At $u=1$, halving $t$ from .1 to .003125 gives $D/t^3$ rising from .03167829 to .03900579 with cutoff 12. Linear extrapolation of the last two differs from the prediction by less than $10^{-5}$.

**Direct two-port control.** Extend to a four-site path with loads on the inner pair and boundary links at the endpoints, $u=\kappa=1$. Collect just the symmetric endpoint mode, eliminating any antisymmetric mean. Compare with the energy-matched scalar on the left inner site, for which the Green diagonal is 1.2. At total displaced cutoff 16 the energy is .189787969 in both, the fitted scalar .245758340 and the operator flux .197693154. At $\tau=.4$ the §4 effect gives probabilities .447434121 and .449305899 respectively. In the operator branch trace out the antisymmetric, inner and spin modes before evaluating the effect. The scalar output is coherent with amplitude $\sqrt2-E/\sqrt2$. Cutoffs 12 and 16 agree within $5\cdot10^{-8}$, with effect matrix sizes 40 and 64 agreeing within $10^{-11}$. This finite demonstration includes possible differences in higher moments. The asymptotic proof separately isolates the mean.

Commuting control $Z,.7(I-Z)$ gives error below $10^{-10}$ at $u=1$. The coherent variational estimate is .255479 at unit drive. The script also evaluates §3's inequalities for $\kappa=40$. The table, the three-dimensional lower bound and the receiver theorem have different evidence. The table and two-port check use oscillator diagonalization. No finite-size fit is used in §§3–5. [Lean](../formal-proofs/ObserverGravity/BoundaryLoad.lean) checks positivity and the finite integer moment inequality conditional on the spectral identity. The operator and readout arguments are analytic. The sum-rule technique is standard. The proposed test is the equal-energy pair, its uniform error and a resource-accounted way to read it. Independent replication remains open.
