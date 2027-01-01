# T90 · Same moving mass, same static field, different quantum transitions

**P09d.15 × R1m × R3m under [A93](../assumptions/).** Does the way an interaction stores energy become invisible once we test inertia, scattering and distant clocks? Two conclusions follow in the models below.

1. Within a one-parameter family, identical distant fields for two bodies of equal **relaxed** energy force the interaction to scale just like the reserve. This can be tested with an actual clock phase and a failing detector.
2. Outside that family there is a counterexample even with exact spectral and scattering agreement at **every frozen value** of the field. A quantum transition of the field tests how the internal states at the two values are identified. We bound the resulting energy shift at finite coupling.

These are model calculations. The free dispersion, the three-dimensional scalar medium, and the kinetic term of a separate two-value experiment are supplied. The collision has one external momentum coordinate. The internal Hilbert space is reused at a fixed site for the static experiment. We have no common local spacetime Hamiltonian describing a gravitating body in flight.

## 1 · Make two different bound systems

Use [T83](role-exchange.md) with $\hbar=c_*=1$, $f_i=\sqrt{\rho_i}$ and $V=|f_2\rangle\langle f_3|+\mathrm{h.c.}$ in distinct channels. Write $M=M_0+gV$ and add a uniform reserve $rI$ to all internal levels. Here $g>0$. Below mass 2 the ground energy $b=b(g)$ of $M$ obeys

$$
A_i(b)=\int_i^\infty \frac{\rho_i(m)}{m-b}dm,\quad
g^2 A_2 A_3=1,\quad q=\partial_b\log(A_2 A_3),\qquad b'=-2/(gq).
$$

The two-component eigenvector equation gives this determinant. The product increases from zero to infinity, so the pole is simple and unique. The variational principle gives concavity in $g$ and $2-g\le b<2$. The derivative is strictly negative, with $|b'|\le1$ because $\|V\|=1$. Its product with $g$ is the mean interaction energy by differentiation in the normalized eigenstate. A separate elementary level at 2 is the zero-coupling comparator.

Set $r=2-b(g)$ and use the successful moving control $H_P=\sqrt{P^2+(M+r)^2}$. The two bodies then have identical ground dispersion at **every** $P$. Internal spectroscopy can distinguish them.

| $g$ | Pole | Reserve | Mean $gV$ | Energy at $P=1.5$ |
|---:|---:|---:|---:|---:|
| .35 | 1.98712842 | .01287158 | −.04530857 | 2.5 |
| .65 | 1.90597966 | .09402034 | −.26780673 | 2.5 |

**Separated clock.** At fixed spectator momentum $k$ use two free levels $\sqrt{k^2+m_c^2}$ with $m_c=1,1.25$. Add this Hamiltonian on a separate tensor factor also in the free comparison. The spectator evolutions cancel in each wave operator, giving $S_P\otimes I$. The [T87](inverse-band.md) exclusion at $r=0$ survives this extension. At nonzero reserve the free masses and the matching target both shift. No spectator can fix a bad pair amplitude through a common shift of energy.

For a failed embedding, replace only the interaction $H_P-h_P(M_0+r)$ by $H_{P+k}-h_{P+k}(M_0+r)$ with $h_P(m)=\sqrt{P^2+m^2}$. At $k=3$ the pair energies become 2.50954021 and 2.56736968 by numerical diagonalization. The clock beat still reads .08772234 in either embedding. It cancels the common shift. Measuring the pair pole against an independent channel is necessary. This separated check falls short of a relativistic three-body construction with all pair interactions on.

## 2 · Can the elastic correction change sign?

Yes. Conjugate $H_P$ at $r=0$ by $\exp(gA_P)$ with $A_P=\alpha(P)(|f_2\rangle\langle f_3|-\mathrm{h.c.})$ and $\alpha(0)=0$. A finite-rank difference from identity vanishes in norm on any freely evolving packet at large positive or negative time, by the Riemann–Lebesgue lemma in the free energy representation. Thus the wave operators are left multiplied by the same unitary and scattering is identical. The pole also stays fixed. In a series $H_P=h_P(M_0)+gB+g^2 C+\cdots$, the changes are $[A_P,h_P]$ and $[A_P,B]+[A_P,[A_P,h_P]]/2$. In T83 notation the new 23 coefficient per form factor is $D+\alpha(h_P(m)-h_P(W))$. The **change** of the 22 elastic diagonal per density is

$$
\int \rho_3(m)\left[2\alpha D+\alpha^2(h_P(m)-h_P(W))\right]dm,\qquad
D=\frac{W+m}{h_P(W)+h_P(m)} .
$$

At $W=5,P=3.75,\alpha=-.1$ the coefficient goes from **+.03337685 to −.12649336**. T83 fixed the off-shell vertex. A separate reflection on $f_2$ flips the sign of the expectation of an untransformed $V$, while conjugating the probe too restores it. The flat scattering data alone cannot define which matrix element a field must couple to.

## 3 · Compare distant clocks, including the field energy

Embed the same internal Hamiltonian at one site of the static [T59](boundary-load.md) positive cubic lattice. The classical field tends to 1, $x=\psi_0>0$. Use $K=\kappa/G_{00}=40$, where $G$ inverts the lattice Laplacian. After minimizing the gradient energy at fixed $x$,

$$
\psi_R=1-(1-x)G_R/G_{00},\quad
\Phi=K(1-x),\qquad F=K(1-x)^2+H(x).
$$

Here $\Phi$ is the integrated flux times $\kappa$ and $F$ includes the entire relaxed field. The conditional matter operator is

$$
x^2(M_0+r)+g[\lambda x^2+(1-\lambda)]V,\qquad 0\le\lambda\le1 .
$$

All choices agree at $x=1$. Its ground energy is $H=x^2[r+b(t)]$, $t=g[\lambda+(1-\lambda)/x^2]$. At stationarity $xH'/2=Kx(1-x)$, yielding

$$
\boxed{F-\Phi=H-xH'/2=(1-\lambda)g b'(t).}
$$

Since binding lowers the energy, ignoring its response **increases** the apparent source at fixed energy.

**First control with exactly the bodies from §1.** With $\lambda=1$ both relax to $F=\Phi=40/21$. At $\lambda=0$ the weak body gives $(1.899971,1.956677)$ and the strong body $(1.876093,2.185915)$. The released energies differ. A field difference alone could therefore be attributed to different final energies.

**Stronger control with matched final energy.** In a separate ensemble adjust only the reserve to get $F=2$. For any two distinct positive couplings in the tested range, equality of fluxes is now equivalent to $\lambda=1$. Indeed equal flux implies equal $x$, so $t/g$ is common. The positive quantity $g|b'(t)|$ is then strictly increasing in $g$ by concavity. The boxed identity rules out equality unless $1-\lambda=0$. Conversely uniform coupling gives $\Phi=F$. One remote rate at known $R$ suffices on the positive field branch. Within this model a comparison with the elementary level yields $1-\lambda=|\Phi-F|/(g|b'(t)|)$, conditional on knowing the slope.

**Existence and stability.** For $0<g\le.65$, solve the boxed equation with $F=2$ on $1-(2+g)/K\le x\le1-2/K$ by continuity and $-1\le b'<0$. Set $r=[2-K(1-x)^2]/x^2-b(t)$, which is nonnegative there since $K(1-x)\le2.65$ and $K(1-x)^2\le2(1-x^2)$. This enforces stationarity. To check the minimum write $u=2-b$ and differentiate $A_2=\sqrt{\pi/u}\,e^u\operatorname{erfc}(\sqrt u)$ in $b$. Then $A_2'/A_2=1/(2u)-1+1/(uA_2)\ge1/(2u)$, while $q'\le 2q/u$ by differentiating the integrals. Consequently
$$
b''(t)=2/(t^2 q)-4q'/(t^2 q^3)\ge -14/(t^2q)\ge -7/t .
$$
Writing $v=t-\lambda g$, the curvature is
$$
F''=2K+2[r+b(t)-v b'(t)]+4v^2 b''(t)>0 \quad(x\ge.7),
$$
using $b(t)\ge2-t$, $v\le t$, $t\le .65/.7^2$. Below .7, $F\ge K(1-x)^2-g>2$. This proves global minimality, also for the unchanged bodies whose minima are at most 2. The minimum energy increases strictly with $r$ at these positive minima. No dissipative relaxation dynamics is claimed.

| $\lambda$ | Reserve .35 / .65 | Flux .35 / .65 | Rate .35 / .65 at eight sites |
|---:|---:|---:|---:|
| 0 | .123748 / .233132 | 2.057363 / 2.312323 | .99593873 / .99543602 |
| .5 | .120755 / .214892 | 2.025562 / 2.144473 | .99600145 / .99576696 |
| 1 | .118135 / .199283 | 2 / 2 | .99605186 / .99605186 |

The elementary comparator has $r=.105263$, $\Phi=2$ throughout. Matching the relaxed energy is a preparation cost. There is no free switch between these ensembles.

## 4 · A record of the potential difference

Take two independently held copies of the static apparatus and three pairs of weak, equal-gap clocks. In each pair prepare one excitation coherently shared between the two clocks. Rates are $N=\psi_R^2$ by assumption. Compare a weak body to another weak one (blank) or to the strong one, at the same $\lambda$. Over a common exposure $T$ measured in inverse bare gap units the relative factor per pair is $\exp[iT(N_{\rm weak}-N_{\rm other})]$ with a choice of bit orientation. This cancels the common phase. The excitation energies in the different fields need not be equal.

Transfer each clock pair coherently into the arm bit just after the first Hadamard of [T89](local-loop.md). Equivalently prepare the inverse Hadamard of that state before the contact and use a phase-free switch. The order and counters are charge correlated as in T89. A calibrated preparation, energy and phase reference for transfer, synchronized exposure, negligible probe backreaction and storage in degenerate labels are inputs. The three pairs are read in **one** successful contact, independent of the mechanical launch. This is a composition of probability laws with a specified interface. The time and work for operating this interface are not derived.

Use the [T88](common-source.md) zero-delay narrow aperture at separation 96. Keep both signs, all switch outcomes and one miss. If $Y=6.420527\times10^{-6}$ is the acceptance, the signed mean per launch is $Y\cos[3T(N_{\rm weak}-N_{\rm other})]/4$. For $T=2083.06992$ chosen for the $\lambda=0$ alternative, the total variation from the blank is $1.605132\times10^{-6}$, $7.180993\times10^{-7}$ and zero for $\lambda=0,.5,1$ respectively, in either orientation. The first setting gives opposite deterministic parity on the informative events. Even then 2,869,028 independent launches are required for a 99% chance of at least one such event. This is a cost of this particular apparatus. The aperture is asymptotic. T88's finite deadline bound applies to a different receiver. A single periodic null can alias other phases, so infer equality of rates only from calibrated exposures.

## 5 · The counterexample that survives every frozen comparison above

Start at $\lambda=1$ and retain the flat-matched reserve. In a **separate** dynamical test allow just two values $x_0=1,x_1=.9$ of a quantum control. For all positive frozen $x$ compare
$$
H_x=x^2(M+r),\qquad \widetilde H_x=U_x H_x U_x^\dagger,\quad
U_x=\exp[i\theta(x)|f_3\rangle\langle f_3|],\quad \theta(x)=10\pi(1-x).
$$
The spectra, frozen scattering including phases by §2, and static ground energy functions are identical between the two theories for each body. So are the minimizers, fluxes and probe rates of §3 at any common reserve. An additional internal probe held fixed across bases could distinguish the states already. We restrict the static record to the comparisons specified above.

**Make the field change.** For either theory subtract the calibrated scalar bias $2x_i^2$ from each block to align its ground energy at zero. Write the resulting blocks $H_i^+$ with normalized simple ground vectors $u_i$. Keep a physical unitary link $L$ from 1 to 0 fixed in the apparatus, initially identity, and take $J>0$,
$$
\mathcal H =
\begin{pmatrix} H_0^+ & -J L \\ -J L^\dagger & H_1^+\end{pmatrix},
\qquad s=|\langle u_0,L u_1\rangle| .
$$
This is time independent. The bias is common to both bodies. The two lowest levels split by $2Js+O(J^2/\Delta)$ for $J\ll\Delta$, by restricting the hopping perturbation to the isolated ground doublet. Here $\Delta=.9^2(2-b)>0$ is a common lower bound on the excitation gaps for that body. The signal is a spectral beat, accessible for example from weak hopping between wells. This is a supplied quantum coordinate, without a derivation from T59 field dynamics.

**Finite-coupling certificate.** For all $J>0$ the bottom energy satisfies
$$
\boxed{\frac{\Delta J}{\Delta+2J}(1-s)\ \le\ E_{\min}+J\ \le\ J(1-s).}
$$
The upper bound uses a phase-aligned equal superposition of the ground vectors. For the lower bound let $P$ project onto the ground doublet and $Q$ onto vectors $(Lw,w)$, the symmetric hopping subspace. Then $\mathcal H+J\ge\Delta(I-P)+2J(I-Q)$. On the doublet $PQP$ has diagonals $1/2$ and off-diagonal modulus $s/2$. Thus $\|PQ\|^2=(1+s)/2$. Factor $\Delta P+2JQ$ as the row $(\sqrt\Delta P,\sqrt{2J}Q)$ times its adjoint. In reverse order the norm is bounded by the larger eigenvalue of the scalar matrix with diagonals $\Delta,2J$ and off-diagonal $\sqrt{2J\Delta}\|PQ\|$. Subtract that eigenvalue from $\Delta+2J$. The smaller eigenvalue is at least determinant over trace, giving the result. In particular exact saturation at $-J$ forces **agreement of the transported ground rays**. A deficit at most $\epsilon$ gives $1-s\le\epsilon(1/J+2/\Delta)$. This does not fix a link on the orthogonal complement or its phase around a loop.

For the first theory $s=1$. For the rotated theory with the **same bare link** $U_{.9}$ reflects the contact vector. If $c_i=\langle f_i|u_0\rangle$ in a real convention, then $c_3=-gA_3 c_2$, $b'=2c_2c_3$, so
$$
p=|c_3|^2=-g b' A_3/2,\qquad s=|1-2p|.
$$
Here $p$ is a contact weight, not the population of the whole channel.

| $g$ | $p$ | Predicted small-$J$ splitting / $2J$ | Numerical at $J=10^{-5}$ | Link transformed too |
|---:|---:|---:|---:|---:|
| .35 | .01339323 | .97321355 | .97321355 | 1 |
| .65 | .07509984 | .84980032 | .84980032 | 1 |

**Control for a change of coordinates.** If the second theory uses $L'=U_{x_0} L U_{x_1}^\dagger$, the two full Hamiltonians are unitarily equivalent. All effects disappear with the corresponding states and measurements transformed. An unchanged physical link makes the two models distinct. This is the assumption that a static test misses. No modification of actual gravity is predicted.

## 6 · Checks, precedent and limits

Run **python3 check.py storage_probe**. [Code](../simulations/storage_probe.py) uses the closed pole integrals above and $A_3=e^{3-b}E_1(3-b)$, and compares the interaction expectation to eigenvectors. Radial Gauss grids on $[0,6]$ with 84 and 112 nodes per channel reproduce the pole to $10^{-10}$. The rotated link and bare link spectra use $J=10^{-4},10^{-5}$. The finite bounds are checked on the bare link. The lattice uses the T59 heat kernel at orders 384 and 512. The reserve match is checked by a finite difference, a grid and numerical minimization. All numerical results are convergence evidence. [Lean](../formal-proofs/ObserverGravity/Storage.lean) checks the cleared stationary identity, strict ordering at equal field, matching implication, spectator cancellation, reflection algebra and implication of a supplied lower bound.

Related work includes [Haugan on energy conservation and equivalence](https://doi.org/10.1016/0003-4916(79)90238-0), [Zych and Brukner on internal energy operators](https://arxiv.org/abs/1502.00971), [Ekstein](https://doi.org/10.1103/PhysRev.117.1590) and [Polyzou](https://arxiv.org/abs/1001.4523) on scattering equivalence, and [relativistic reaction theory](https://arxiv.org/abs/1404.2365). Overlap-dependent tunneling has extensive precedent, for example [Franck–Condon blockade](https://arxiv.org/abs/cond-mat/0606512). See also [adiabatic gauge potentials](https://arxiv.org/abs/1602.01062). The candidate contribution here is a common, explicitly solvable binding model, its two-source converse with field energy included, and a dynamical falsifier with a gap bound after all the specified static tests pass. No priority claim.

**Next test.** Let two neighboring scalar amplitudes change in either order. Use a common physical link law and resolve the phase on the closed square even if every edge passes the ground-ray test. Include a finite energy and phase reference. Determine what commutation of distinct microscopic operations would actually impose. A phase on a graph of configurations is not yet spacetime curvature.
