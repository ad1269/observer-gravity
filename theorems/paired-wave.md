# T58 · A propagating scalar with a paired vacuum and a local reader

**Construction under [A61](../assumptions/).** Change the field content of [T54](wave-vacuum.md). A local free fermion hopping problem paired with two real scalar waves cancels the entire source-dependent vacuum energy. In three dimensions, for weak positive contacts, the [T53](harmonic-binding.md) visibility criterion still selects the static energy law. For special signed contacts a [T57](local-reader.md) reader can start from the unloaded ground state and use only local label changes. Its time at a given tolerance stays bounded in the ordered long-range limit. We assume the spectral pairing, geometry, controller and initial ground state. A free excitation already violates energy universality.

## 1 · Local model

Use unit lattice spacing, $\hbar=1$ and fixed frequency units. Let $D$ be an oriented edge incidence matrix on a cubic torus with $n$ sites, $L=\Omega I+JD^TD$, $J,\Omega>0$, $K=\operatorname{diag}(k)$, $S=L+dK$, $d>0$, $a>0$, $b\ne0$. For the first experiment $k$ consists of weak nonnegative changes on a fixed finite support. Choose a local rectangular matrix

$$
B=\begin{pmatrix}\sqrt J D\\\sqrt\Omega I\\\sqrt{dK}\end{pmatrix},
\qquad B^T B=S,\qquad
F=\begin{pmatrix}0&B^T\\ B&0\end{pmatrix}.
$$

Use two independent canonical real fields and complex fermion modes $f$ on the columns and rows of $B$. In the sector with exactly $n$ fermions take

$$
H=\sum_{\ell=1}^2 \tfrac12(\pi_\ell^T\pi_\ell+\phi_\ell^TS\phi_\ell)
-\sqrt2 b k^T\phi_1 +a\sum_x k_x+ f^\dagger F f .
$$

The unloaded wave dispersion starts linearly as the gap closes. Write $A=\sqrt S$, $U=BA^{-1}$. Each frequency $\omega$ of $A$ gives fermion energies $\pm\omega$ by singular value decomposition. The columns of the vertical stack of $I$ and $-U$, divided by $\sqrt2$, span the negative band. Fill it completely. The remaining flat zero modes are empty. At positive gap the ground state is unique at this filling. Without the number restriction the zero modes can store additional records at zero energy.

The two zero-point contributions give $+\operatorname{Tr} A$. Filling the negative band gives $-\operatorname{Tr} A$. No adjustment depending on the load is made. The ground energy and the independently measured static charge are

$$
h=S^{-1}k,\qquad q=k-dKh=Lh,\qquad Q=\sum_x q_x,\qquad
E=a\sum_x k_x-b^2 k^Th,\qquad E-aQ=(ad-b^2)k^Th .
$$

The scalar mean is $\sqrt2 b h$ in field 1. A weak additional held contact measures $\partial_x E=a-2b^2 h_x+db^2 h_x^2$, using the right derivative at zero. For $ad=b^2$ this is $a(1-dh_x)^2$. The complete T53 static scalar equation follows including its binding term. The nonanalytic microscopic amplitude $\sqrt{k_x}$ and additional degrees of freedom are explicit changes relative to [T56](wave-kinetic.md). This is a designed spectral match. See [Attig et al.](https://arxiv.org/abs/1809.08248) and [Roychowdhury et al.](https://arxiv.org/abs/2207.09475) for the existing lattice square-root construction. We have not proved a supersymmetry of the controlled, sourced Hamiltonian.

## 2 · Does the partner keep a permanent record?

Take volume to infinity at each fixed gap before $\Omega\downarrow0$. Use sufficiently small loads with fixed support. The comparison is the magnitude of the *full* overlap, including the filled bands. Require a strictly positive lower limit. The following estimates also apply to the second experiment below. They are finite-volume estimates with constants uniform for sufficiently large boxes at each gap.

Consider two blocks $i,j$ and define $A_i,U_i,B_i$ as above. Put $V=S_i-S_j$, $C=B_i-B_j$. Both changes are supported on fixed sets with small coefficients. Let $P_i(r)$ project onto frequencies $0<\omega\le r$ of $A_i$. For a site vector $e$ in a fixed neighborhood, in three dimensions,

$$
\|A_i^{-1}e\|^2=O(1),\qquad
\|P_i(r)A_i^{-1} e\|^2\le
2 e^T[S_i^{-1}-(S_i+r^2I)^{-1}]e=O(r).
$$

For the second estimate take the volume limit first for fixed $r>0$. The free diagonal difference is bounded by a constant times $\int_0^1 r^2/(p^2+r^2)\,dp+O(r^2)$ for $r\le1$. Other entries are bounded by the diagonal. On the support use the map $G\mapsto(I+GdK_i)^{-1}G$ on restricted free Green matrices, uniformly Lipschitz for small loads because the free diagonal is bounded. Enlarge the support to include $e$. This also gives $S_i\ge cL$ for some $c>0$ by the finite-support quadratic form bound. The first estimate uses the same bound without a difference.

**Fermions.** On a label change from $j$ to $i$, the expected number of holes in final negative modes of frequency at most $r$ is bounded by $\|(U_i-U_j)P_i(r)\|_{\rm HS}^2/2$. Project each normalized negative vector onto the complement of the initially filled subspace and use the corresponding column in that subspace as a trial vector. Now

$$
U_i-U_j=C A_i^{-1}+U_j(A_j-A_i) A_i^{-1}.
$$

For eigenvectors indexed by $m,n$ of $A_j,A_i$, the last factor $(A_j-A_i)A_i^{-1}$ has matrix element $-V_{mn}/[(\omega_{jm}+\omega_{in})\omega_{in}]$. Expand $V$ into a fixed number of site dyads. The denominator is at least $\omega_{jm}\omega_{in}$. The site estimates bound the squared Hilbert–Schmidt norm on the low columns by $O(r)$. The same holds for $C A_i^{-1}$. Without the frequency cutoff the bound is $O(\|C\|^2+\|V\|^2)$ with fixed supports. Thus even with flat modes the total hole probability is small for sufficiently weak perturbations. Fixed number is essential.

**Bosons.** In the two frequency bases the pair creation coefficient on changing vacua has magnitude

$$
|Y_{mn}|=\frac{|V_{mn}|}{2\sqrt{\omega_{im}\omega_{jn}}(\omega_{im}+\omega_{jn})}
\le\frac{|V_{mn}|}{4\omega_{im}\omega_{jn}} .
$$

This follows by writing the annihilators as $(A^{1/2}\phi+iA^{-1/2}\pi)/\sqrt2$ before adding the mean displacement. The same site estimates bound the expected squeezed occupation by $O(\|V\|^2)$ overall and $O(r)$ on the low modes. The displacement contributes $b^2\|P_i(r) A_i^{1/2}(h_i-h_j)\|^2$. For equal charges at every gap, the Fourier numerator of $h_i-h_j$ is $O(|p|)$, so the squared displacement norm before the $A_i^{1/2}$ factor is bounded by a constant times the squared load size. The extra factor gives $O(r)$ on low modes. When only the limiting charges agree, the residual monopole is $O(\sqrt\Omega)$ for fixed contacts by the same finite-support Green estimate. Its squared contribution to the unweighted displacement norm is $O(\sqrt\Omega)$ since $\int d^3p/(\Omega+p^2)^2=O(\Omega^{-1/2})$ with a fixed ultraviolet cutoff.

Any state other than the ground state in this sector has a boson or a hole. The sum of their expected numbers bounds the squared norm outside the ground state. It is uniformly small for weak equal-charge pairs. For unequal limiting charges the displaced oscillator alone gives vanishing overlap by [T54 §3](wave-vacuum.md), since $A_i\ge\sqrt c\sqrt L$. Additional factors have magnitude at most one. Thus equal limiting charge is necessary and sufficient for positive lower visibility in this weak menu.

Demanding such visibility for **all** weak equal-energy pairs selects $ad=b^2$. The positive one-contact versus two-contact witness of T53 applies unchanged. This conclusion has no force if the hardware permits only translations, if arbitrary zero-mode occupations are allowed or if an uncoupled battery can pay the difference.

## 3 · A signed reserve that can be operated locally

The square root of $dK$ in §1 rules out signed changes. Change just the factorization for the following restricted experiment. Program a small, finitely supported real profile $v$ with $\sum v_x=0$. Define, componentwise,

$$
\psi=1-dv>0,\qquad q=Lv,\qquad k=q/\psi .
$$

Then $Sv=k$, $Q=\Omega\sum v_x=0$ and the state has $E=0$ at the tuning. There are both signs of contact change. Allow common rest offsets so a signed change is a draw on a reserve. On each edge $xy$ take a row of $B$ with entries $\sqrt{J\psi_y/\psi_x}$ and $-\sqrt{J\psi_x/\psi_y}$. At each site use the row $\sqrt{\Omega/\psi_x}$. This replaces the two site blocks in §1. Off-diagonals of $B^TB$ equal $-J$ on neighbors. Diagonal changes satisfy

$$
J\sum_{y\sim x}(\psi_y/\psi_x-1)+\Omega(1/\psi_x-1)=d k_x .
$$

Thus $B^TB=S$ with strictly local, small changes from the unloaded matrix. For example compare $s(1,-1,0)$ and $t(1,1,-2)$ on three neighboring sites, zero elsewhere. Changing $s,t$ changes the binding and the bare reserve. Only an enlarged fixed neighborhood is controlled. This gives a local recipe for these compact profiles. It would generally require nonlocal information to implement this factorization for arbitrary prescribed signed $k$.

**Readout.** Use the six labels, locked battery and time-independent links of [T57 §4](local-reader.md). Replace each coherent minimum by the corresponding two Gaussian ground states and filled Slater determinant. Start at $v=0$. Both middle profiles are degenerate with the unloaded ground state. Set the gains by their full overlaps with that state, choosing their phases positive. Hops act only on labels. The two conditional Hamiltonian changes act on the fixed contact neighborhood. The initial waves and filled band are supplied in their ground state. Preparing that initially entangled state and calibrating the gains are costs outside this construction.

For one bare hop let $\mu((0,r])$ be the squared norm in target excited energies at most $r$. Any such excitation needs a boson of frequency at most $r$ or a hole of depth at most $r$. Section 2 gives $\mu((0,r])\le C_* r$ in the volume limit, extending to all $r$ by increasing $C_*$. For hopping scale $g$,

$$
\int_{(0,\infty)}\frac{g^2\,d\mu(x)}{(g+x)^2}
=2g^2\int_0^\infty\frac{\mu((0,r])}{(g+r)^3}\,dr
\le C_* g.
$$

At fixed $g$, the integral also bounds the volume limsup by dominated convergence for the upper envelopes. There are finitely many links with bounded gain factors. The resolvent correction $Y$ in [T57 §5](local-reader.md) has norm $O(\sqrt g)$. Its Duhamel bound therefore gives $O(\sqrt g)$ evolution error through $T=\pi/(\sqrt2g)$ uniformly in the ordered gap limit. The completed bit has probabilities approaching $\cos^2(\theta/2),\sin^2(\theta/2)$. This is an existence bound with a calibrated input phase. T57's volume-independent site cutoff proof does **not** automatically transfer to these squeezed fields.

## 4 · Controls and limits

[Simulation](../simulations/paired_wave.py), **python check.py paired_wave**. Diagonalize the complete fermion matrix independently of the scalar modes. Check the energy, the empty zero bands, the occupied-subspace determinant, and the two Gaussian overlap factors. For the positive controls, $t_i=\operatorname{Tr}(dK_i L^{-1})$. The code uses $\|U_i-U_0\|_{\rm HS}^2=2\operatorname{Tr}[(L^{-1/2}-S_i^{-1/2})\sqrt L]\le t_i$ by the inverse square root resolvent integral and the first-order inverse bound for a positive perturbation. Hence the squared overlap of filled bands is at least $1-t_i-t_j$. The centered two-field Gaussian factor $\sqrt{\det A_i\det A_j}/\det[(A_i+A_j)/2]$ is at least $\exp[-(t_i+t_j)/2]$ by monotonicity, $\log(1+x)\le x$, and $\operatorname{Tr}[(A_i-\sqrt L)L^{-1/2}]\le t_i/2$ from concavity at $L$. The latter bound already gives the stronger exponent $-(t_i+t_j)/4$.

On the side-four cubic box at $\Omega=.01$, $a=.75,b=.25,d=1/12$, both energies are .1125, the fermion overlap is .996774 and the displacement factor .999975. Two signed profiles on a 27-site ring both have zero net energy within $10^{-14}$ while their bare costs differ. Multiplying the fermion operator by 1.01 leaves a measured connected residual $6.57\cdot10^{-7}$ on a nine-site ring. The analytic defect is the unmatched fraction of the trace in T54. The cancellation is fragile.

**Clock simulation.** [paired_reader.py](../simulations/paired_reader.py) includes both real fields, the ten states of two fermions in five orbitals, and six labels on a two-site link. Set $a=.75,b=.5,d=1/3,J=.25,\Omega=.55$, $v=\pm.5(1,-1)$ and $g=.03$. Use the untruncated overlap .93371708 to set the gain. At $T=74.048$ the simulation gives the following unconditional probabilities for completion with the programmed bit at phase zero or $\pi$. The unpaired control removes the fermions, retains both waves, subtracts only the common unloaded cost and recalibrates the overlap.

| Maximum occupation per unloaded normal mode | Paired | Unpaired |
|---:|---:|---:|
| 3 | .99955269 | .84165118 |
| 4 | .99955925 | .84231073 |

The cutoff-four paired matrix has dimension 37,500 before endpoint symmetry reduction. Its middle dressed target weight at $T/2$ is .499674. The remaining energy detuning is .00000195 versus .02294047 without fermions. Direct six-label evolution at cutoff one checks both reconstructed phase outputs to $10^{-10}$. These finite numbers compare at a common time. They give no upper bound on a retimed or redesigned controller.

## 5 · A localized quantum that the distant probe misses

At fixed $k$, excite the unforced second scalar by one quantum. This changes the energy while leaving the mean field unchanged. Could the frequency itself shift enough under a far probe to restore the law? Choose a single positive contact with $d k_0=5$, $J=1$ in three dimensions. In the infinite bulk stagger the wavefunction by $(-1)^{x_1+x_2+x_3}$, mapping $\Delta$ to $12I-\Delta$. A mode above the upper band edge then has

$$
5 G_\delta(0)=1,\quad G_\delta=(\Delta+\delta I)^{-1},\quad
u_x=\frac{(-1)^{x_1+x_2+x_3}G_\delta(x)}{\|G_\delta(\cdot)\|_2},\quad
\omega^2=\Omega+12+\delta .
$$

Here $G_\delta(x)$ denotes the kernel from the origin. The root exists since $G_0(0)>.2$ and the diagonal decreases strictly to zero. For an elementary lower bound, the first three even return terms of the simple cubic walk give $(1+1/6+90/6^4)/6>.2$. The positive gap $\delta$ yields exponential decay by the Neumann series. The additional probe response is $d |u_x|^2/(2\omega)$ by eigenvalue differentiation. Its $1/r$ coefficient is **zero**. This is a stationary localized energy change in a sector coupled to the same contacts. It lies outside the weak-source reader estimate but inside the exact static pairing.

At zero gap [paired_wave.py](../simulations/paired_wave.py) finds $\delta=.400790735$ by bulk integration and the side-64 momentum sum agrees to $10^{-10}$. The added quantum costs 3.52148 while its added response falls from .007201 at the origin to $8.84\cdot10^{-10}$ at eight links. Even tiny per-site loads can trap a mode with sufficiently large support. On an $m^3$ cube use the alternating Dirichlet sine trial vector. Its Rayleigh quotient exceeds the band edge for $d k_0>6[1-\cos(\pi/(m+1))]$.

**Scope.** This solves a ground-sector matching problem. It gives no universal gravitational law for excitations, no spin-two field, no derivation of the background and no explanation of the pairing. [Lean](../formal-proofs/ObserverGravity/SurfaceReader.lean) checks the cleared graph identity and finite paired sum. The spectral, overlap and readout arguments are analytic. [T58b](wave-shell.md) tests distant access to these same waves.
