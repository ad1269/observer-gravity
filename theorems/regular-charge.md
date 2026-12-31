# T64 · When does the monopole determine the exterior?

**P09d.9 and R3g under [A67](../assumptions/).** In the coherent oscillator model of [T62](removal-sum.md), equality of the limiting flux is necessary and sufficient for arbitrarily accurate local conversion of pure ground preparations at regular drives, with a specified order of limits. The statement holds for almost every common drive of any two fixed load families. It allows noncommuting loads, makes no uniform gap assumption, and does not require a ground vector in an infinite-volume Fock representation. A finite controller also gives a time bound when the limiting energies agree. Two explicit examples at unit drive have high transition amplitudes even with no oscillator gates.

The important qualification concerns **regularity of the ground energy**. Equality of a mean across a level crossing need not describe the charge of any one branch. The examples in §6 avoid imposing regularity by a symmetry argument.

## 1 · Experiment and theorem

Use unit spacing and $\hbar=1$. On the cubic box $\Lambda_L=[-L,L]^3\cap\mathbb Z^3$ let $\Delta_L$ be the positive Dirichlet Laplacian, $G_L(y)=(\kappa\Delta_L+y)^{-1}$, $G_L=G_L(0)$, $\kappa>0$. Keep fixed positive semidefinite finite-register operators $h_i$ on a fixed finite cluster $S$. Take $u>0$, $a_x=c_x-u$. In a common displaced basis the Hamiltonian at possibly complex drive $z$ is

$$
H_L(z)=\kappa a^\dagger\Delta_L a+
\sum_{i\in S}(a_i+z)^\dagger h_i(a_i+z).
$$

The complex continuation just tests the two force quadratures. A global phase rotation gives $E_L(z)=E_L(|z|)$ for its ground energy. Ground vectors in each finite box exist and have all number moments by T62 §1. Define $M=\sum_i h_i$, $M_0=\sum_i\|h_i\|$. Extending by the $a$ vacuum shows that $E_L(v)$ decreases to $E_\infty(v)\ge0$ at real $v$. Moreover $E_L(v)-M_0v^2$ is concave as the infimum of concave trial energies. Thus the limit is continuous and convergence is locally uniform.

Call $u$ regular when $E_\infty$ is differentiable there and has a quadratic lower tangent,

$$
E_\infty(u+s)\ge E_\infty(u)+2\phi s-C s^2,\qquad
\phi=E_\infty'(u)/2
$$

for sufficiently small real $s$. This holds almost everywhere. The one-sided derivative of the concave part is monotone and has a finite derivative almost everywhere. At such points integrate its local linear bound. A common set of full measure suffices for any fixed countable list of families. This argument does not certify a prescribed drive or a continuum of drive-dependent tunings.

Let $\Psi_L$ be any normalized ground vector and $\Phi_L$ the total T62 flux. At every regular $u$ we obtain

$$
\boxed{\quad
\Phi_L-\phi=o(L^{-1/2}),\qquad
\limsup_{L\to\infty}\sum_{|x|>r}
\|(a_x+G_L(x,0)\phi)\Psi_L\|^2\le C/r .
\quad} \tag{1}
$$

Here and below $x$ ranges over the finite box, $|\cdot|$ is Euclidean distance, $r$ exceeds the source radius by a fixed factor, and constants can depend on the fixed family and drive. Thus the **whole exterior**, including its joint measurements, approaches the coherent state of the predicted monopole as $L\to\infty$ then $r\to\infty$. This is stronger than agreement of distant one-point functions.

## 2 · Force estimates at differentiability points

First assume only differentiability at $u$. Allow arbitrary $v\to u$ and $L\to\infty$. Write $Y=H_L(v)-E_L(v)$, $F_i=h_i(a_i+v)$, $F=\sum F_i$, $p_i=\langle F_i\rangle$, $f_i=F_i\Psi_L$ in the corresponding ground state. The $f_i$ are uniformly bounded since $\|f_i\|^2\le\|h_i\| E_L(v)$ and $E_L(v)\le M_0 v^2$. The ground expectation of the annihilator equation gives

$$
m_x=\langle a_x\rangle=-\sum_i G_L(x,i)p_i,\qquad
\sum_i p_i=\Phi_L(v).
$$

The imaginary part of the sum vanishes by first variation along the drive phase. For every unit vector $\xi$ in the range of $P_y=1_{Y\le y}$, a trial at $v+s$ gives

$$
E_L(v+s)-E_L(v)
\le y+2\operatorname{Re}\big(\bar s\langle\xi,F\xi\rangle\big)+M_0 |s|^2.
\tag{2}
$$

Take $s=\pm t,\pm it$, first sending $(L,v,y)\to(\infty,u,0)$ at fixed $t>0$, then $t\downarrow0$. Differentiability and radiality squeeze every such expectation to $\phi$. Bounding the two Hermitian compressions separately yields

$$
\|P_y(F-\phi)P_y\|\to0,\qquad \sum_i p_i\to\phi.
\tag{3}
$$

No division by a spectral gap is involved.

The pull-through formula from T62 is

$$
a_x\Psi_L=-\sum_i G_L(Y)(x,i) f_i .
$$

We use the following bounds for $d=|x|$ beyond the cluster, uniformly in $y\ge0$,

$$
0\le G_L(y)(x,i)\le C d^{-1} e^{-c d\min(\sqrt y,1)},\qquad
|G_L(y)(x,i)-G_L(y)(x,0)|\le C d^{-2}.
\tag{4}
$$

The finite positive kernel is dominated by the infinite one by killing walks. For the latter choose the largest coordinate as longitudinal in [T62b §2](permanent-record.md). Its transverse integral has denominator $2\kappa\sinh\theta$ with $\theta\ge c(|p|+\min(\sqrt y,1))$, giving the first bound. A single lattice difference costs at most $C\sinh\theta$ in the numerator, giving the second in infinite volume. The difference between free and Dirichlet kernels solves the homogeneous massive equation inside. Taking a difference in **source** coordinates, its boundary values are $O(L^{-2})$ by the free gradient bound. The maximum principle gives the same estimate inside. Sum over bounded displacements.

Equations (3)–(4) imply on every shell $d\asymp R\to\infty$, uniformly for boxes containing the shell,

$$
\|(a_x-m_x)\Psi_L\|=o(1/R). \tag{5}
$$

Indeed replacing all source columns by the one at zero costs $O(R^{-2})$. For the remaining column use (3) on $(F-\phi)\Psi_L$ below $y=1/R$ and the exponential in (4) above it. Subtracting the actual mean can only improve the bound. Equation (5) alone is too weak to sum over the exterior.

## 3 · The finite-size term must cancel

Define $d_L=G_\infty(0,0)-G_L(0,0)=O(1/L)$ using the massless kernel. At differentiability points we claim the expansion

$$
E_L(v)-E_\infty(v)=d_L\phi^2+o(1/L)
\quad\text{along every sequence }v\to u . \tag{6}
$$

Choose a larger box $B$ with $B/L\to\infty$ and $E_B(v)-E_\infty(v)=o(1/L)$. Write $D=(G_B-G_L)_{SS}$. By the maximum principle in (4), changing one source coordinate of the harmonic boundary correction by a bounded displacement costs $O(L^{-2})$. Symmetry handles the other index. Thus $D=d_L\mathbf1\mathbf1^T+O(L^{-2}+B^{-1})$ on the cluster.

Start with a ground vector on $B$, mean $m=-G_Bp$ and centered vectors $\eta_x=(a_x-m_x)\Psi_B$. The spring expectation is the sum of the classical mean energy and $\kappa\sum_{\{x,x'\}}\|\eta_x-\eta_{x'}\|^2$, extending by zero outside. Make a trial state for $L$ as follows.

1. Remove the mean by a displacement. Couple each centered oscillator to an independent vacuum port by a passive splitter of amplitude $\theta_x=\cos\alpha_x$. Choose $\alpha=0$ for $|x|\le L/3$, $\alpha=\pi/2$ beyond $2L/3$ and edge differences $O(1/L)$. Discard auxiliary ports and the exterior. On the cluster the centered state jointly with the matter is unchanged. A mixed trial state suffices.
2. Normal ordering makes the new centered spring cost exactly that of $\theta_x\eta_x$. Add the nonnegative cost for $\sin\alpha_x\,\eta_x$. On an edge the two costs together differ from the old cost by $2(1-\cos(\alpha_x-\alpha_{x'}))\operatorname{Re}\langle\eta_x,\eta_{x'}\rangle$ before multiplying by $\kappa$. Thus the increase is at most $C L^{-2}\sum_{\rm shell}\|\eta_x\|^2=o(1/L)$ by (5).
3. Restore the mean $m'=-G_L p$. The mean spring change is $-p^\dagger Dp$. On the cluster $m'-m=Dp$, so the contact change is $2p^\dagger Dp+O(L^{-2})$ by expansion of the squares. This uses the original $p$, without assuming stationarity of the trial state.

It follows that $E_L-E_B\le p^\dagger Dp+o(1/L)=d_L\phi^2+o(1/L)$ by (3). Conversely extend a ground state on $L$ by displaced vacuum to $B$ and leave its centered fluctuations untouched. Reset its mean from $-G_Lp$ to $-G_Bp$, now using the smaller state's $p$. The change is $-p^\dagger Dp+O(L^{-2})$. This proves the reverse inequality and (6). The trial channels here bound energies only. They are not proposed as physical controls.

## 4 · Summing the soft modes

Now use regularity. Return to $v=u$ and define the positive spectral measure $\mu_L([0,y])=\|P_y(F-\phi)\Psi_L\|^2$. For each fixed $\epsilon>0$ and sufficiently large $L$ depending on it,

$$
\mu_L([0,y])\le C y \quad (\epsilon/L\le y\le y_0),
\tag{7}
$$

where $C,y_0>0$ are independent of $\epsilon$. Indeed radiality gives the same quadratic lower tangent with linear term $2\phi\operatorname{Re}s$ in the complex plane near $u>0$. In (2) take $s=\pm\sqrt y,\pm i\sqrt y$. For sequences $y\to0$ with $Ly\ge\epsilon$, (6) at $u$ and $|u+s|$ cancels the leading boundary term. The remaining error is $o(1/L)=o(y)$. For $y$ bounded away from zero use local uniform convergence. Hence both Hermitian compressions of $F-\phi$ to $P_y$ are bounded by $C\sqrt y$. This sequential argument gives (7) over the full interval since any violating sequence has a subsequence with a limiting $y$. In particular $|\Phi_L-\phi|^2\le C\epsilon/L$ eventually for every $\epsilon$, proving the first part of (1).

In the exterior squared norm in (1), the sum of the squared errors from replacing all source columns by the one at zero is $O(1/r)$ by (4). For the remaining term integrate against $\mu_L$. Summing (4) over shells gives

$$
\sum_{|x|>r}|G_L(y)(x,0)|^2
\le C\min(L,y^{-1/2}e^{-c r\sqrt y})\quad (0<y\le y_0\le1).
$$

At zero use $CL$, and above $y_0$ use the fixed exponential bound. The interval $[0,\epsilon/L]$ costs at most $C\epsilon$ by (7), including any ground-space weight. A dyadic interval $(b/2,b]$ above this cutoff costs at most $C\sqrt b\,e^{-c' r\sqrt b}$ using its upper endpoint in (7). Their sum is $O(1/r)$ and the total spectral mass is bounded. Taking $L\to\infty$ and then $\epsilon\downarrow0$ proves (1).

## 5 · Local comparison and a finite controller

Compare two fixed families at the same regular drive on a common field, with any required register padding. For each choose a pure ground vector $\Psi_A,\Psi_B$ in the finite box. Let $a_{L,r}$ be the supremum of $|\langle\Psi_B,U\Psi_A\rangle|$ over contractions on the register and oscillators within radius $r$. This equals the root fidelity of the exterior reductions by the purification variational formula. A direct proof of the needed estimates follows.

* **Equal limiting fluxes.** Project the exterior onto the common coherent profile $c_x=u-G_L(x,0)\phi$. Failure probability is bounded by expected displaced number, with limsup $O(1/r)$ in both branches by (1). A unitary inside can align the two normalized conditional vectors. The two residual terms with exterior orthogonal to that profile contribute at worst the geometric mean of their probabilities. Consequently $\liminf_L a_{L,r}\ge1-C/r$.
* **Different limiting fluxes.** The two predicted coherent exteriors have overlap magnitude $\exp[-|\phi_A-\phi_B|^2\sum_{|x|>r}G_L(x,0)^2/2]$, tending to zero for each fixed $r$ by the cubic Green asymptotic on shells of increasing radii $o(L)$. The actual states are within $O(r^{-1/2})$ in limiting vector norm of their projected products. Any operation on a fixed ball acts inside every larger ball. Sending the comparison radius to infinity gives $a_{L,r}\to0$ for each fixed $r$.

For the first case also require equal limiting energies. For any fixed small deficit $\delta>0$, choose $r$ and then a ball number cutoff $K$ large enough for a local contraction $U$ with $\operatorname{Re}\langle\Psi_B,U\Psi_A\rangle\ge1-\delta$ for all sufficiently large boxes. Its entries may depend on $L$. To see the cutoff claim, the site bound of T62 §3 gives a uniform bound on the expected number within a fixed ball, using $E_L\le M_0u^2$. Projecting the unitary on both sides onto total ball occupation at most $K$ loses at most the sum of the square roots of the tail probabilities. The finite matrix is extended by zero above cutoff.

Use two branch labels with diagonal blocks $H_A,H_B$ and a time-independent off-diagonal coupling $gU$ from A to B, with adjoint in the reverse direction, $g>0$. Compare with ideal hopping $g$ between the two labeled vectors at common energy $E_A$. On this two-dimensional subspace the generator error is bounded by $g\sqrt{2\delta}+|E_B-E_A|$ since $U$ and $U^\dagger$ both approximate the required transitions. Duhamel integration from the first vector to time $\pi/(2g)$ gives vector error at most

$$
\frac{\pi}{2}\left(\sqrt{2\delta}+\frac{|E_B-E_A|}{g}\right)
$$

up to phase. Total energy is conserved and the spring energy is bounded by the initial total energy plus $g$. No resolvable spectral gap is required. For nonvanishing success without volume-specific tuning one may retain a finite controller index initialized uniformly over a fixed finite norm net of the cutoff contractions and use the corresponding block coupling. At least one block works up to the net tolerance, so the target probability after ignoring the index is bounded below by its success probability divided by the net size.

This is a static local interaction on a finite region chosen for the tolerance. Arbitrary bounded cluster couplings enlarge the label-only menu in T62b. Their synthesis from two-site gates, the controller size as tolerance shrinks, the prepared boundary, and reading an autonomous clock at the desired time are separate costs. No bare-state preparation theorem is obtained.

## 6 · Two exact tests at unit drive

Here $g_0=(\Delta_\infty^{-1})_{00}<.253$, $\kappa=40$, $u=1$, $Z=|0\rangle\langle0|$, $X=|+\rangle\langle+|$, and $e=1-1/\sqrt2$. These tests use exact intertwiners, with no exception for singular drives. Take the target to be the image of the initial ground vector under the indicated intertwiner.

**Translation.** Put $Z,X$ at $-e_1,0$ and compare with the translated pair at $0,e_1$. Reflect the first coordinate and apply spin Hadamard. This maps one Hamiltonian to the other, preserving the integrated flux. Let $P_-$ project onto antisymmetric site vectors under reflection. Its second-quantized reflection is parity of $N_-=a^\dagger P_-a$.

For a site pair $x_\pm$ with first coordinate $\pm1$ and equal transverse coordinates,

$$
\|G_L(y)(\delta_{x_+}-\delta_{x_-})\|^2\le 4g_0/(3\kappa^2).
$$

On the positive half-box the difference is the Dirichlet Green column killed on the reflection plane, dominated by the corresponding free massless half-space column. Reflect back to the full lattice. Fourier symmetry gives $\|\Delta_\infty^{-1}(\delta_{e_1}-\delta_0)\|^2=g_0/3$ since summing over the three directions cancels one Laplacian denominator. Use the triangle inequality for two steps. The same proof applies to each coordinate.

In the pull-through equation the site at zero projects away and $P_-\delta_{-e_1}=(\delta_{-e_1}-\delta_{e_1})/2$. Thus $\langle N_-\rangle\le g_0 e/(3\kappa^2)$ by $\|f_{-e_1}\|^2\le E_L\le e$. The spin Hadamard alone has amplitude at least $1-2\langle N_-\rangle>.999969$ since odd probability is bounded by expected number. Reflecting also within a ball leaves only the exterior parity, with expected odd occupation bounded by $C/r$ by (4).

**A pair unrelated by any cubic lattice isometry.** Fix
$i=(-1,-1,0)$, $j=(-1,0,-1)$, $k=(-1,1,1)$.
Keep $Z,X$ at $i,j$ and move a third load $h=I/4$ from $k$ to $-k$. One may instead use a third projector times $1/4$. A signed permutation plus translation preserving the pair must preserve the first coordinate axis up to sign since $j-i=(0,1,-1)$. The third point has the same first coordinate as the pair in one case and a different one in the other.

Nevertheless, let $V$ be the span of $p(\Delta_L)(\delta_k-\delta_{-k})$ over polynomials $p$. The symmetry exchanging coordinates 1 and 2 and flipping coordinate 3 fixes $i$ and interchanges $k,-k$. Exchanging 1 and 3 and flipping 2 does the same for $j$. Thus $V$ is orthogonal to $\delta_i,\delta_j,\mathbf1,\delta_k+\delta_{-k}$. The orthogonal involution $I-2P_V$ commutes with $\Delta_L$, fixes the first two sites and constant background, and maps $\delta_k$ to $\delta_{-k}$. Its bosonic action intertwines the two Hamiltonians and preserves flux. It need never be implemented.

Indeed $P_V\delta_k=(\delta_k-\delta_{-k})/2$. Telescoping the three coordinate flips and using the preceding Green estimate in pull-through gives

$$
\langle a^\dagger P_Va\rangle
\le 3g_0\|f_k\|^2/\kappa^2
\le 3g_0\|h\|(e+\|h\|)/\kappa^2 .
$$

Thus the **identity** on the physical field and spin has amplitude above .999871 between these two preparations. The §5 controller needs only a label hop in this case. Its target infidelity at the stated time is below .00064, using $\pi^2\langle a^\dagger P_Va\rangle$. For the translation the analogous spin-assisted bound is .00016. These are conservative inequalities, independent of box size. A hidden orthogonal symmetry still relates the second pair. This test breaks spatial isometry while deliberately retaining spectral equivalence.

## 7 · Scope and independent checks

This is an analytic result. To audit it, first reproduce [T62](removal-sum.md) with **python3 check.py removal_sum**. The finite-volume susceptibility, local charge and spectral-gap limits must not be interchanged. The key check in the proof is the $o(1/L)$ remainder in (6), since a plain $O(1/L)$ bound would leave order-one uncertainty in the softest modes.

The [pull-through method](https://arxiv.org/abs/math-ph/0211051), [susceptibility bounds for spin-boson ground states](https://arxiv.org/abs/2102.13373) and [spectral vertex symmetries](https://arxiv.org/abs/1709.07975) have precedents. The claim here is restricted to the displayed oscillator model and its local comparison experiment. No proof of universal gravitational coupling, preferred dimension, relativistic dynamics or priority is intended.

## 8 · A dynamical lower bound for different charges

For different regular charges, extend the quadratic preparation bound in [T62b §6](permanent-record.md). Require that the Heisenberg equation for the oscillators has the same free part throughout, with all extra forcing supported on a fixed cluster and its component norms on the evolving initial state bounded uniformly in time and volume. This includes the stated finite-cutoff controllers at fixed tolerance. The number loads are bounded in this sense by the site and spring-energy bounds, and commuting an annihilator with a fixed ball number cutoff coupling gives a bounded operator. The control cannot directly drive the distant field.

Set $\alpha_x=-G_L(x,0)\phi_A$. Equation (1) plus the finite inner-site bound gives

$$
\sum_x\|(a_x-\alpha_x)\Psi_A\|^2=O(1).
$$

Use the nonnegative smooth weights of sum one on the full distant cube of side $R$ in T62b. In the equation for $a(t)-\alpha$, the extra constant forcing $\kappa\Delta_L\alpha$ lives at one site. Unlike T62b's coherent initial branch the free homogeneous term need not vanish. Its weighted norm is at most $O(\|w\|)=O(R^{-3/2})$ by Cauchy–Schwarz and free unitarity. The forced part is $O(t/R^3)$ by T62b's smooth propagation bound. Taking the adjoint adds at most $\|w\|$ by the canonical commutator. The scaled real quadrature therefore has root mean square error $O(R^{-1/2}+t/R^2)$ relative to the initial predicted profile. By (1) the target has error $O(R^{-1/2})$ about its own profile. The two centers stay a positive distance apart when $1\ll R\ll L$. A threshold between them and the probability inequality in T62b §5 force vanishing overlap for $t=o(R^2)$. Choose $1+\sqrt t\ll R\ll L$ along any subsequence with $t=o(L^2)$. A success probability bounded away from zero thus requires $\Omega(L^2)$ time in this control class.

This lower bound is for full state preparation, including long-wavelength modes. It is independent of a local speed limit. The equal-charge upper bound in §5 also needs energy matching and broad access within a ball. Neither result is a general dynamical equivalence for restricted gate sets. Related almost-everywhere infrared results in other models include [Hasler and Siebert](https://arxiv.org/abs/2207.09559) and [the Nelson model](https://arxiv.org/abs/2302.06998).
