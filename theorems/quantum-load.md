# T61 · A quantum boundary charge can be exact while interior clocks stop

**P09d.7 under [A64](../assumptions/).** Does the static homogeneity argument survive quantizing the field that sets local energy scales? Ordinary kinetic energy produces an exact virial defect. Changing the kinetic law can give exact matching of every bound energy level to the integrated boundary flux, including zero-point and binding energies. A local inequality then forces the mean squared field to decay exponentially with depth. This kills a bulk clock coupled through that field, even at the critical kinetic ordering. The pointwise obstruction uses local positive energy densities. A collective bound needs only positivity of the whole localized matter term. It does not apply to every possible completion of [T58](paired-wave.md).

## 1 · Experiment

Take a finite connected graph with interior sites and nonempty boundary. Each edge has at least one interior endpoint. Fix the boundary values $x_j=u>0$. The dimensionless field $x_i$ represents the static square-root field before quantization. Use unit lattice spacing, $\hbar=1$, $\kappa,m>0$. A finite matter register has positive semidefinite operators $h_i$, which need not commute. A held excitation of cost $\epsilon$ at $i$ adds $\epsilon$ to $h_i$. Include the full field energy,

$$
H(u)= T+\frac{\kappa}{2}\sum_{ij\ {\rm edges}}(x_i-x_j)^2
+\sum_{i\ {\rm interior}} x_i^2 h_i = T+V .
$$

The load uses the same degree-two coupling for every species. This is a microscopic assumption. No independent rest cost gets added or removed. For normalized eigenstates compare the energy $E$ with the integrated force on all boundary links,

$$
F=\kappa\sum_{ij\ {\rm boundary\ links}}(u-\langle x_i\rangle),\qquad
\mathcal Q=\frac{u F}{2},
$$

where $i$ is interior in the second sum. On an isolated differentiable eigenbranch $F=\partial_u E$. These boundary measurements do not assume that a bulk $1/r$ field exists. Energy differences and flux differences use the same blank state. An additional weak clock level of bare cost $\epsilon$ at $i$ has first-order shift $\epsilon A_i$, with $A_i=\langle x_i^2\rangle$, on a simple branch. This is independent of $F$ as a measurement.

## 2 · Ordinary quantization

For $T=\sum_i p_i^2/(2m)$ and $p_i=-i\partial_{x_i}$ use the full line at each site. Scaling $x$ up by $s$ scales $p$ down by $s$. Stationarity of an eigenstate at $s=1$ gives

$$
0=-2\langle T\rangle +2\langle V\rangle-uF,\qquad
E-\mathcal Q=2\langle T\rangle .
$$

The defect survives subtracting a common blank unless the two kinetic expectations agree. Already for one site with boundary degree $z$ and scalar load $h\ge0$ the levels are
$E_n=u^2 \kappa z h/(\kappa z+2h)+(n+1/2)\sqrt{(\kappa z+2h)/m}$. The flux measures only the first term. The change in the vacuum and each quantum of oscillation are missed. Restricting the canonical problem to a Dirichlet half-line leaves the virial identity intact, although the displayed full-line spectrum then changes.

## 3 · Change the kinetic law

Try a site-diagonal second-order kinetic energy $p\,a(x)\,p$. For this term to scale like $V$ when both $x$ and $u$ are rescaled, $a(sx)=s^4 a(x)$ is necessary. Within this scaling ansatz allow an ordering term and use the positive half-line,

$$
T=\sum_i T_i,\qquad T_i=\frac{p_i x_i^4 p_i+c x_i^2}{2m},\qquad c\ge -9/4.
$$

Use the Friedrichs form starting from smooth compactly supported vectors. The degenerate coefficient at zero allows this sign sector. For $D_i=x_i^2\partial_{x_i}+\tfrac32 x_i$ one has $2m T_i=D_i^\dagger D_i+(c+9/4)x_i^2$ as forms by integration by parts. This includes the limiting nonnegative ordering. Simultaneous dilation now gives $\operatorname{spec}H(su)=s^2\operatorname{spec}H(u)$. The virial identity gives $2E=uF$ for every bound eigenstate, without subtracting any load-dependent vacuum.

For either kinetic law the dilation identities can be taken in quadratic forms. For normalized eigenvector $f$ and unitary dilation $U_s$ of one or all sites, write $q$ for the form and $q_s(v,w)=q(U_s v,U_s w)$. Then $(q_s-q)(f,U_s^{-1} f)=0$ by the weak eigenvector equation. Divide by $s-1$ and take the limit. The forms are differentiable on a common domain and $U_s$ is continuous there by density. The springs to the fixed boundary control $\sum_i\|x_i f\|^2$ up to a constant times $\|f\|^2$ on each finite graph, so this argument works at the critical ordering too.

## 4 · Local rigidity

Fix an interior vertex $i$ of degree $z$, and abbreviate

$$
A=A_i,\qquad C=\sum_{j\sim i}\langle x_i x_j\rangle,\qquad
S=\sum_{j\sim i} A_j,\qquad H_i=\langle T_i+x_i^2 h_i\rangle .
$$

Use $A_j=u^2$ at boundary sites. Dilating just this one vertex gives
$2H_i=\kappa(C-zA)$. In particular $C\ge zA$. A separate integration by parts gives

$$
\langle x_i x_j\rangle=-2\,\mathrm{Re}\langle (x_i-x_j)f,D_i f\rangle.
$$

This equality extends from the form core by the preceding bounds. Cauchy–Schwarz, $\|D_i f\|^2\le 2mH_i$, and the local virial identity imply

$$
C^2\le 8mzH_i(zA-2C+S)=4m\kappa z\,D(S-zA-2D),\qquad D=C-zA\ge0.
$$

Since $S-zA-2D=\sum_{j\sim i}\|(x_i-x_j)f\|^2\ge0$ and $8D(S-zA-2D)\le(S-zA)^2$, it follows that

$$
\boxed{\left(z+\sqrt{\frac{2z}{m\kappa}}\right) A_i\le \sum_{j\sim i} A_j.}
$$

Let $z_*$ bound the interior degrees and $\rho=(1+\sqrt{2/(m\kappa z_*)})^{-1}<1$. Each interior value is at most $\rho$ times the largest neighboring value. The maximum is on the boundary. Iterating along the first $\operatorname{dist}(i,\partial)$ steps gives

$$
A_i\le u^2\rho^{\operatorname{dist}(i,\partial)} .
$$

For example, with $m=\kappa=u=1$ and degree six the ceiling at depth 32 is $4.64\cdot10^{-7}$. It applies even to the unloaded state. A finite positive scalar load $\epsilon$ changes the ground energy by at most $\epsilon u^2\rho^{\operatorname{dist}(i,\partial)}$ by the unloaded variational trial state. Thus exact matching of *energy differences* to the boundary can be achieved by making the measured energy of a buried load vanish. Increasing $m\kappa$ with the box size or allowing sign-indefinite local energies changes the question.

## 4b · A collective bound for interacting matter

The pointwise argument above used positive $h_i$ separately. Replace the entire matter term by any positive operator $M(x)$ depending on a finite cluster $K$ of field sites and homogeneous of degree two under their simultaneous dilation. Use a nonnegative closed form on a common core invariant under dilation of regions containing $K$, with strong form continuity. This includes a fixed-support collection of coupled modes with nonnegative instantaneous spectrum, for example positive paired oscillator and fermion blocks with all parameters scaled as in the static construction. This is a conditional eigenstate estimate. The existence proof in §5 only needs to cover the original finite register.

Take any interior set $B$ containing $K$. Let $Z=\sum_{i\in B}z_i A_i$, $C=\sum_{i\in B} C_i$, $S=\sum_{i\in B} S_i$ with the neighbor sums of §4, and $H=\langle\sum_{i\in B}T_i+M(x)\rangle$. Joint dilation on $B$ gives $2H=\kappa(C-Z)$ even when the separate matter derivatives have no fixed sign. Cauchy–Schwarz on the directed edges with first vertex in $B$ gives

$$
C^2\le 8m z_* H(Z-2C+S).
$$

The same optimization as in §4 yields $Z\le \alpha(S-Z)$ with $\alpha=\sqrt{m\kappa z_*/2}$. All interior edges of $B$ cancel in $S-Z$, leaving

$$
Z(B)\le\alpha\sum_{i\in B,\, j\sim i,\,j\notin B}(A_j-A_i)
\le\alpha\sum_{i\in B,\, j\sim i,\,j\notin B}A_j.
$$

Until a boundary vertex is reached this is at most $\alpha[Z(B^+)-Z(B)]$ where $B^+$ adds all nearest neighbors. At the full interior $Z$ is at most $\alpha b u^2$ for $b$ boundary links. Consequently, if $B$ is at least $d$ steps from the boundary,

$$
Z(B)\le \alpha b u^2\left(\frac{\alpha}{1+\alpha}\right)^{d-1}.
$$

Also $4H\le\kappa(S-Z)$ since $Z-2C+S\ge0$. Thus on cubic boxes with a localized matter cluster the expectation of the entire matter Hamiltonian is forced to vanish exponentially up to an area prefactor, by using the next larger region in the same estimate. Even the **ground energy increment** due to inserting the whole cluster is squeezed to zero when a fixed unit matter vector has $\langle M(x)\rangle\le C_K\sum_{i\in K}x_i^2$. Use positivity for the lower bound and the unloaded ground state times that vector for the upper bound. A quantized scale field with this kinetic law therefore cannot transmit a finite excitation cost from a fixed interior trap to arbitrarily remote boundaries. The derivation does not cover a distributed interacting matter sector reaching the boundary unless its regional virial terms are separately controlled.

## 5 · Are there any bound states?

A possible failure is escape to $x_i=0$ at finite potential energy. Set $y_i=1/x_i$ and use the unitary map $f\mapsto f(1/y)/y$ at each site. Then $2mT_i=p_{y_i}^2+(c+2)/y_i^2$. With one interior vertex, scalar $h$ and $K=\kappa z$, the full problem is a shifted [radial Coulomb operator](https://arxiv.org/abs/2001.10598). Set $\nu=1/2+\sqrt{c+9/4+m(K+2h)}$. The bound levels are

$$
E_n=Ku^2/2-\frac{m(Ku)^2}{2(n+\nu)^2},\qquad n=0,1,\ldots
$$

Indeed substitute $y^\nu e^{-t/2} L_n^{2\nu-1}(t)$ with $t=2mKuy/(n+\nu)$ into the half-line equation. These satisfy the Friedrichs boundary condition. The continuum starts at $Ku^2/2$.

**Ground existence in a finite box.** For each nonempty set $R$ of escaping sites define $B_R$ as the infimum on the complement with $x_i=0$ on $R$, dropping their kinetic terms and retaining boundary constants. Each remaining component is anchored. Write $B_*=\min_R B_R$. The bottom of the essential spectrum is at least $B_*$:

1. Use product localization in $y$ with a smooth partition of unity in squares for each coordinate. One factor is supported on $y_i\le 2M$ and the other on $y_i\ge M$. The derivative penalty for the kinetic terms is $O(M^{-2})$ at fixed volume. On the all-bounded piece the form controls $H^1$ by the spring estimate for $\sum x_i^2$ and the formula for $T_i$ in $y$. The embedding into $L^2$ is compact.
2. On any other piece let $R$ be the large coordinates, for which $0<x_i\le M^{-1}$. Drop their nonnegative kinetic and load terms. Setting those $x_i$ to zero in the springs changes the lower bound by at most $C(1+\sum_{j\notin R}x_j^2)/M$. The complement springs bound that sum up to a constant, so the form is at least $B_R-O(1/M)$ on unit vectors. Taking $M$ large in this localization bound yields the claim by the variational principle.

Choose an inclusion-maximal minimizing $R$. If its complement is nonempty, every further escape threshold is strictly higher than $B_R$, so the same lower bound applied on the complement gives a ground vector there. If empty, take any unit vector in the matter space. Extend this trial vector by normalized packets supported in $M< y_i <2M$ on $R$, dilated from fixed smooth packets. The kinetic, load and internal spring costs there are $O(M^{-2})$. At least one edge joins $R$ to a positive fixed boundary or a nonescaping coordinate of strictly positive mean. The spring cross term lowers the trial energy by order $1/M$. Hence the full infimum lies strictly below $B_*$ and is attained. This proof is for finite graphs. It gives no uniform gap as their size increases.

## 6 · Reproduction and scope

Run **python3 check.py quantum_load** with [quantum_load.py](../simulations/quantum_load.py). Set $m=\kappa=u=1$. With one boundary link and $h=.25$, the first three Coulomb energies and their fluxes agree with the formula to $10^{-9}$ and $10^{-8}$ for $c=-9/4,-2,0$. The check uses 36 Laguerre functions.

Join two sites to one another and each to one boundary link. Use one shared qubit with $h_1=.3|1\rangle\langle1|$ and $h_2=.4|-\rangle\langle-|$. Compute ground differences from the identical graph with $h_i=0$. In the canonical case the blank energy is $(1+\sqrt3)/2$. No field vacuum term is discarded between sectors.

| Kinetic law | $\Delta E$ | $\Delta\mathcal Q$ |
|---|---:|---:|
| Canonical, full line | .11751057 | .08251108 |
| Homogeneous, $c=-2$ | .01276667 | .01276667 |
| Homogeneous, $c=-9/4$ | .01626160 | .01626160 |

The Hermite or half-line Laguerre spaces use 8, 12, 16, 20 and 24 functions per coordinate. Products in the Laguerre basis reduce to polynomial Gauss–Laguerre integrals. The last loaded values of energy and boundary charge differ from the preceding ones by less than $5\cdot10^{-7}$. The residual of the appropriate subtracted virial identity is below $10^{-7}$. These are convergence checks, not rigorous spectral error certificates. The graph bound is analytic. [Lean](../formal-proofs/ObserverGravity/BoundaryLoad.lean) checks cleared virial algebra and the scalar step in the local inequality, given the premises. The operator, existence and scaling arguments are outside Lean.

**Consequence for the program.** A boundary charge formulation needs a separate nonvanishing bulk clock test. A local factor ordering that makes the kinetic term homogeneous and independently nonnegative fails that test here. A signed compensation among neighboring sites or a constraint could evade the positivity step. Check the joint stability, ground-state preparation and clock response before treating a cancellation as a physical solution. No implication for generic quantum gravity or causal horizons follows.
