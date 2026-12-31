# T65 · Equal energy and mean charge can hide disjoint records

**P09d.9 and R1g/R3g under [A68](../assumptions/).** Drop the regularity condition of [T64](regular-charge.md) and allow a finite register with tuned crossings in each box. Can two pure ground states in the same coherent field have exactly the same energy and integrated mean flux, yet become perfectly distinguishable in a receding region? **Yes.** A single distant bit suffices, hence every bounded local transition amplitude vanishes. The construction uses three conserved sectors at a crossing. No independent field, uncoupled energy offset or statistical independence of detectors is used.

The calibration of the contacts and superposition varies with the box. We also give a fixed-contact version with asymptotic matching in §4. Neither violates T64. Equality for regular drives compares the charges of individual preparations in which the far observable concentrates.

## 1 · Three sectors

Use [T62](removal-sum.md) with $\kappa=40$, unit lattice spacing and $\hbar=1$ in a centered three-dimensional Dirichlet box of radius $L$. Set $G=(40\Delta_L)^{-1}$ and first take $u=1$. The source register is a direct sum of one scalar sector and two qubit sectors. The Hamiltonian is block diagonal in these sectors. The probes see only the common oscillator field.

* **High.** Use the T62 projectors $Z,X$ at $0,e_1$. Denote its ground energy by $E$. Every ground vector has $D_H=\Phi_H-E\ge d=10^{-9}$, and $(1-.013)e\le E\le e=1-1/\sqrt2$.
* **Low.** Use just the scalar contact $s_0=E/(1-G_{00}E)$ at zero. By completing the square this gives the same ground energy and $D_0=0$.
* **Middle.** Use $tZ,tX$ at $-e_1,e_1$ with $t=10^{-12}$, and $sI$ at zero. Tune $s\in[0,1]$ to match $E$. At zero the energy is at most $te$. At one the scalar part alone costs $1/(1+G_{00})>e$. The energy is continuous by the variational principle and the uniform site bound on these trial ground states. A solution exists.

For any ground vectors in the three sectors we will show

$$
0<b=10^{-45}\le D_M\le B=3t<d/4 .
$$

Take $p=D_M/D_H$. Then $\Psi_M$ and $\Xi=\sqrt{1-p}\,\Psi_0+\sqrt p\,\Psi_H$ have the same exact energy and mean flux. Any field-only measurement on $\Xi$ has the mixture law because the sector labels are orthogonal. Coherence of this vector in finite volume is allowed as an input. Its local preparation is not assumed.

## 2 · A uniform middle interval

Keep the scalar tuning fixed while varying $.99\le u\le1.01$. Complete the scalar square and translate the oscillators by its coherent minimum,

$$
c_x=d_x+u\left(1-\frac{sG_{x0}}{1+sG_{00}}\right),\qquad
K=40\Delta_L+s|0\rangle\langle0|.
$$

The Hamiltonian becomes $u^2s/(1+sG_{00})+H'$, where $H'=d^\dagger Kd+t\sum_{i=\pm e_1}(d_i+v)^\dagger P_i(d_i+v)$, $P_-=Z,P_+=X$. By reflection the two drives $v$ coincide, and $.98\le v\le1.01$ by $0\le G_{x0}\le .253/40$. With $Y=H'-E'$ the removal moment is unchanged by the translation. Thus $D_M=\sum_i\|Y^{1/2}d_i\Psi\|^2$. Multiplying the translated annihilator equation as in T62 gives $D_M=vt\operatorname{Re}\sum_\pm\langle P_i(d_i+v)\rangle-E'$.

Here are details of the small lower bound, since mere positivity in each box would not suffice. Write $\eta=.013,\gamma=\sqrt2,c_*=e/2,\beta=\sqrt{.253te/40}$. The estimates of T62 §3 give

$$
(1-\eta)tv^2(Z+X)\le H',\quad E'\le tv^2e,\quad
\|d_i\Psi\|\le v\beta,\quad
l(y)=\sqrt{\frac{y/.98^2+\eta e}{(1-\eta)\gamma}} .
$$

The first bound absorbs $2t(.253)/\eta<40$ into the springs. On the spectral subspace $Y\le ty$, $l(y)$ bounds upper-spin norm per unit vector. The translated sum rule gives $D_M\le 2tv^2(1+\beta)<B$. For $w=(Z-c_*)\Psi$ subtract the high tail above $100t$ using $\langle w,Yw\rangle\le(1-c_*)^2tv^2(e+2(1+\beta)^2)$. Subtract also the low subspace as in T62 and the $d_-$ error. The norm of $t Z(d_-+v)\Psi$ in $.03t<Y\le100t$, divided by $tv$, is at least

$$
\sqrt{c_*(1-c_*)(1-l(0)^2)(1-l(.03)^2)}
-(1-c_*)\left(l(0)+1.01\sqrt{\frac{e+2(1+\beta)^2}{100}}\right)-\beta .
$$

Even multiplied by $.98$ this exceeds $.12$. The pull-through equation has site matrix $K\le481I$, so

$$
D_M\ge\frac{.03t(.12t)^2}{(481+100t)^2}>b .
$$

All constants are independent of $L,s$. The bound is intentionally tiny. It makes no prediction of feasibility at laboratory distances.

## 3 · Turn branch inequalities into a distant bit

For each sector use the original $F=\sum h_i c_i$ and $Y=H(1)-E$ on that sector. Let $q>0$ be a small fixed step. Integrating $(E(u)/u^2)'=2D(u)/u^3$ gives

$$
E_M(1+q)\ge E+(2q+q^2)(E+b),\quad
E_M(1-q)\ge E-(2q-q^2)(E+B).
$$

The second inequality uses the **upper** bound on $D_M$. Absolute continuity follows from the same bounded trial expectations as in §1. Test both energies on a vector $\xi$ in the form domain at 1 and expand the trial Hamiltonian. With $q\sum_i\|h_i\|\le b$ and $q\le .01$ this gives

$$
(E+b/2)\|\xi\|^2-\frac{\langle Y\rangle_\xi}{2q}
\le \operatorname{Re}\langle \xi,F\xi\rangle
\le (E+2B)\|\xi\|^2+\frac{\langle Y\rangle_\xi}{2q}.
$$

Here the form in the numerators is unnormalized. The high branch has the corresponding lower bound with $d/2$ by [T62b §1](permanent-record.md). The low branch is coherent.

Take smooth nonnegative weights of sum one supported in the distant cube $[R,2R)\times[0,R)^2$, sampled from a fixed smooth bump at scale $R$, $R\to\infty$, $L/R\to\infty$. Define

$$
K_*=\sum_x\frac{R w_x}{4\pi\kappa|x|},\qquad
Q=-\frac{R}{2K_*}\sum_x w_x(a_x+a_x^\dagger)-E .
$$

$K_*$ is bounded above and away from zero. For every fixed smooth compactly supported real $g$, T62b §§2,6 give

$$
\langle g(Q)\Psi,Yg(Q)\Psi\rangle=O(R^{-3}),\qquad
\langle g(Q)\Psi,Qg(Q)\Psi\rangle
=\operatorname{Re}\langle g(Q)\Psi,(F-E)g(Q)\Psi\rangle+o(1).
$$

Indeed the force commutes with the cutoff. In pull-through, replacing the weighted Green function on $g^2\Psi$ by its zero-frequency value costs $O(R\sqrt{R^{-3}})$ and replacing that value by $K_*$ costs $O(1/R+R/L)$. Symmetrization adds at most $O(R^2\|w\|^2)$. The bounds hold for bounded shifts of the cutoff.

Consequently every compact interval strictly below $b/2$ or above $2B$ has vanishing middle probability, by using a cutoff supported on that side and equal to one on the interval. The laws are tight since $\|a_x\Psi\|=O(1/R)$ there and $R^2\|w\|^2=O(1/R)$ bound the second moment. Take a smooth angle $\theta$ in $[0,\pi/2]$, supported in $(b/4,d/3)$, equal to $\pi/2$ on a neighborhood of $[b/2,2B]$. The effect $\sin^2\theta(Q)$ succeeds with probability tending to one on the middle vector. Its probability goes to zero on the high vector by the lower bound $d/2$, and on the low vector because $Q$ concentrates at zero. This proves the claim for $\Xi$. The distant-effect inequality of T62b §5 now rules out any nonvanishing local transition amplitude, even with access to all register coherences. This is a support test, independent of the small mixing probability.

## 4 · Keep contacts fixed

Choose the two scalar strengths by matching **limiting** energies instead, using the same endpoints. Continuity persists in the limit by the uniform local occupation bound on trial ground states. Each energy tends to the same $E_\infty$. Use $E_\infty$ as center in the detector. Every sector estimate above still applies with its own finite energy, hence the same separated intervals up to $o(1)$. For all sufficiently large boxes choose $p_L=(\Phi_M-\Phi_0)/(\Phi_H-\Phi_0)$, which lies strictly between zero and one. The mean flux matches exactly, the energy mismatch and energy standard deviation tend to zero, and the perfect exterior discrimination persists. This version compares prepared low-energy vectors, not necessarily exact finite-box ground states of the direct sum. Opposite slope bounds on the low and high limiting sectors force a corner in the lower envelope at unit drive.

## 5 · Price a collective receiver

The same estimates apply to the high versus low experiment alone with a suitable cutoff. Distinguish three resource models. All take the coherent boundary, exact calibration and branch preparation as inputs.

**A collective interaction.** With a degenerate two-level pointer initially in $|0\rangle$ use $U=\exp[-i\theta(Q)\otimes\sigma_y]$. This couples to one quadrature. Applied instantly on a ground state, the mean increase of field plus source energy is exactly

$$
\frac{\kappa R^2}{4K_*^2}(w^T\Delta_L w)
\left\langle \theta'(Q)^2\right\rangle = O(R^{-3}).
$$

Sum the double commutator identities for sine and cosine. The mode is spatially extended. Small mean work does not give a deterministic work bound. For an always-on Hamiltonian $H+\theta(Q)\otimes\sigma_y/T$ run for time $T$, compare to replacing the angle by the constant $0$ or $\pi/2$ on each input. Duhamel bounds the vector error by $\|(\theta(Q)-\theta_{\rm ideal})\Psi\|=o(1)$ independently of $T$ on the exact ground preparations. Total energy is conserved and the mean increase of bare energy is at most $\pi/(2T)$ throughout, by the bounded interaction and zero initial interaction expectation. This grants a nonlocal collective Hamiltonian and supplied readout time. The instantaneous $R^{-3}$ estimate by itself would not justify this dynamical claim.

**Hard battery with global spectral access.** In each finite box, let $J$ embed the exact common ground space with pointer ready. Resolve $UJ$ into $V_y=P_{E+y}UJ$ using the bare Hamiltonian and keeping the pointer. Choose a battery initially at $W>0$ with levels $W-y$ for every $0\le y\le W$ in this spectrum. Compact resolvent makes the list finite. Retain $V_y$ on those levels, coherently appending the corresponding battery level and a success flag. Complete the map with the failure component
$J(I-\sum_{y\le W} V_y^\dagger V_y)^{1/2}$ at battery level $W$ and an orthogonal flag. Flags are degenerate. This is an isometry on the ready subspace into the same total energy eigenspace, and extends to an exactly energy-conserving unitary by completing bases there and acting trivially elsewhere.

The final pointer projector commutes with bare energy, so removing energies above the ceiling alters its distribution by at most the failure probability, bounded by $C/(WR^3)$ by the preceding mean estimate. Thus even $W\to0$ with $WR^3\to\infty$ suffices in this enlarged class. It can dephase the output across energies. Global energy projections, exact level spacings, battery dimension, time and coupling complexity are unpriced. An unrestricted global apparatus could also read the sector directly for zero work. The point here is to reproduce the statistics of the specified quadrature bit by energy filtering, not to prove a local hard-battery protocol.

**Strict support obstruction.** Suppose instead that a unitary on a finite interior detector region and ancillary battery, off the source cluster, commutes strongly with the *bare* field-plus-source and battery Hamiltonian. Leave room for an exterior layer in the positive first coordinate direction. Such a gate cannot read the field at all. For any site $x$ on the last occupied coordinate plane of its support, $y=x+e_1$ is outside and only $x$ among its neighbors can be in support. The $0\leftrightarrow1$ matrix elements at $y$ of the commutation equation isolate $[U,c_x]$ and $[U,c_x^\dagger]$ from the hopping term. All other terms vanish in this comparison or commute separately. In finite volume the Hamiltonian domain is the total-number domain by the linear confining bounds on the number blocks in T62 and their sublinear off-diagonal couplings. A finite battery preserves this domain statement. Strong commutation thus permits the calculation on finite-particle inputs. Commuting with both ladders implies identity on that oscillator by the vacuum and its ladder descendants. Peel the region one plane at a time. Only ancillary action remains.

The last obstruction is for a bare-energy commuting gate with strict spatial support. A local interaction operating while the field evolves need not induce such a gate. That distinction leaves a concrete experimental question about local dynamical receivers. Independent whole swaps in T62b spend order $R^3$ work on a full cube because they collect the prepared background. For fixed source cluster the background has order $L^3$ mean bare occupation since the mode amplitudes approach one away from the cluster. Its preparation energy depends on the Hamiltonian used before imposing the boundary. Counting its quanta as unit-cost fuel would be an additional assumption.

## 6 · Checks and scope

Run **python3 check.py matched_load soft_charge**. [soft_charge.py](../simulations/soft_charge.py) checks the window constants, T64's parity bounds and hidden symmetry on a five-cubed lattice, and the collective energy prefactor for a product of fourth powers of sines. It tests the isometry accounting separately on a small real example, seed 65. Heat-kernel quadrature checks T63 §6 in dimensions 1–5. The infinite-lattice statements are analytic.

A separate five-site illustration uses the T63 path, $\kappa=1$, high contacts at $-1,0$, middle strength $.2$, and tuned scalar contacts. At total displaced cutoff 12, all energies are $.18156099$, with low, middle and high fluxes $.18156099,.18196750,.18898240$. The high weight is $.05477574$ and the endpoints' trace distance is $.00125291$. Cutoffs 10 and 12 agree within $5\cdot10^{-8}$ on these quantities. The scalar fit avoids the exactly unloaded endpoint where the relative-residual eigensolver can miss the vacuum. This is a finite illustration. It cannot resolve the tiny uniform analytic bound and does not establish any asymptotic limit.

[MatchedLoad.lean](../formal-proofs/ObserverGravity/MatchedLoad.lean) checks finite spectral algebra, a local amplitude bound and a separate equal-mean support example. The many-body estimates and battery construction are analytic. The setup is related to [gravitational splitting](https://arxiv.org/abs/1903.06160) only as a question about exterior access. A scalar oscillator has no gravitational gauge constraint. No claim of priority, horizon entropy or gravitational hair follows.
