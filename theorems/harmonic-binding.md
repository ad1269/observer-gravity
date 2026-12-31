# T53 · When does equal energy preserve a relative record?

**Result under [A56](../assumptions/).** In a number-conserving free oscillator medium with linear source and local frequency shift, require that every two sufficiently weak held configurations of equal dressed energy retain nonzero interference visibility when the medium goes long range. This condition is equivalent to one tuning. At that tuning the far scalar charge tracks the full static energy change, including arbitrary binding, throughout the stable branch. A square-root field obeys the lattice analogue of Einstein's 1912 static scalar equation. The input about visibility is a conjectured selection principle. [T54](wave-vacuum.md) tests the change to propagating waves.

## 1 · Repair the saturation failure

[T52b](relative-beat.md) found a third-order error from the bounded spin. Keep held contact eigenvalues $k_i$ and replace the saturating medium by harmonic sites $c_i$. This changes the higher occupation sectors, including the interaction of two defects. On a finite cubic torus put $L=\Omega I+J\Delta$ with $\Delta$ the positive graph Laplacian, $G=L^{-1}$, $\Omega,J>0$, $K=\operatorname{diag}(k)$, and use

$$
H(k)= c^\dagger (L+dK)c - b\sum_i k_i(c_i+c_i^\dagger) + a\sum_i k_i .
$$

Take $a>0,b\ne0$, real $d$ and $L+dK>0$. All energies are in common units with $\hbar=1$. Identical rest costs are subtracted. The $k_i$ can be controlled by conserved dimer sectors of the same apparatus. They need not be unrestricted external forces. Preparing or converting sectors is a separate resource. The free medium conserves number, the linear force does not. No state-dependent ground energy has been subtracted. In this Hamiltonian the number term has an exact common empty vacuum.

Set $h=(L+dK)^{-1} k$, $q=k-dKh$, $Q=\sum_i q_i$, $S=\sum_i k_i$ and $T=k^T h$. Then $h=Gq$. Completing the square in $c-bh$ gives a coherent ground state $|bh\rangle$ and

$$
E=a S-b^2T,\qquad Q=S-dT,\qquad
\boxed{E-aQ=(ad-b^2)T}.
$$

This includes the positive cost $b^2h^TLh$ in the medium and all source interactions. At $ad=b^2$ the statement $E=aQ$ holds exactly on any finite graph. For fixed finite support in the three-dimensional bulk, take $\Omega\downarrow0$ on the stable branch where the finite-support inverse $I+dKG$ remains nonsingular. All formulas for $E,q$ use only these finite-support matrix entries. The far field is $h_x\sim Q/(4\pi J|x|)$ for $Q\ne0$ and the leading $1/r$ term vanishes if $Q=0$.

By differentiating the ground energy, an additional infinitesimal contact at $x$ measures

$$
\partial_{k_x} E = a-2b^2 h_x+db^2h_x^2 .
$$

Thus the observable leading shift is $-2b^2 Q/(4\pi Jr)$. It couples exactly to $E/a$ at the selected tuning. The result concerns the static dressed ground **energy difference in the coupled sectors**. An independent battery, free oscillator excitation, inert rest offset, or independently variable gap has no such guarantee.

## 2 · A route to the tuning from relative records

An observer compares two alternatives, labeled 1 and 2, after preparing an equal superposition with the source in each corresponding ground state. Recombine the alternatives without observing the medium. The fringe contrast is

$$
\mathcal V=\exp[-b^2\|G(q_1-q_2)\|^2/2].
$$

It also fixes a coherent oscillation frequency. At finite volume and positive gap, degenerate alternatives mixed by a weak off-diagonal amplitude $\epsilon$ acting only on the labels have a first-order splitting $2|\epsilon|\mathcal V$. Take the small-mixer limit first. This demands coherent control over both alternatives and their relative phase. It is a stronger comparison than sharing classical bit histories.

**Infrared criterion.** Fix compact support and take the thermodynamic limit before removing the gap in dimension three. Then visibility has a positive limit iff the limiting $Q$ values agree. Indeed, with $\lambda(p)=4J\sum_i\sin^2(p_i/2)$, its exponent uses the integral

$$
\int_{[-\pi,\pi]^3}\frac{|\widehat{q_1-q_2}(p)|^2}{(\Omega+\lambda(p))^2}\frac{d^3p}{(2\pi)^3}.
$$

A nonzero monopole difference gives leading divergence $(Q_1-Q_2)^2/(8\pi J^{3/2}\sqrt{\Omega})$. With zero limiting difference, the limiting numerator vanishes quadratically in momentum. The finite-support entries of $G$ differ from their limits by $O(\sqrt\Omega)$, by integrating $\Omega/[\lambda(\Omega+\lambda)]$. The same bound holds for $q$ by the finite inverse. Hence the change in the cloud vector due to that correction has norm $O(\Omega^{1/4})$. The remaining integral converges. Individual coherent states can leave the initial Fock representation even when their **relative** overlap stays positive.

**Selection theorem.** Assume the same calibrated set of allowed weak configurations contains a variable contact at each of two distinct sites, with fixed other hardware. For every pair of sufficiently weak configurations, demand

$$
E_1(0)=E_2(0) \quad\Longrightarrow\quad
\lim_{\Omega\downarrow0}\mathcal V>0
$$

where 0 denotes the bulk gap limit. This demand is necessary and sufficient for $ad=b^2$ within the model. Sufficiency follows from §1. For necessity compare strengths $(s,0)$ and $(t,t)$ at sites separated by $r\ne0$. Near zero the derivative of the first energy in $s$ is $a$, so exact equal-energy choices exist with $s=2t+O(t^2)$. Their $T$ values differ by $2(G_{00}-G_{0r})t^2+O(t^3)$. The leading factor is strictly positive by the integral of $(1-\cos(p\cdot r))/\lambda(p)$. Equal energy and equal charge with distinct $T$ force $ad=b^2$. The same witness can be retuned to exact finite-gap equality before taking the limit. No common response was assumed in the overlap calculation.

**How strong is this premise?** It forbids the unobserved low-frequency cloud from retaining a perfect record of a rearrangement at fixed energy. Ordinary quantum mechanics permits such a record. It could amount to an additional superselection sector. If the menu only translates one fixed object, or if a freely adjustable uncoupled battery may count toward the compared energy, the conclusion changes. Translation alone passes for every $d$. With a battery, equal total energy can be engineered at unequal $Q$, failing the premise even at the tuning. A physical derivation must address what makes an alternative comparable and which reference costs participate.

## 3 · What equation did we obtain?

At the tuning, write $\psi=1-dh$. Then $q_i=k_i\psi_i$, and

$$
\frac{\partial E}{\partial k_i}=a\psi_i^2,\qquad
L(1-\psi)=dK\psi,\qquad
E=a\sum_i k_i\psi_i^2+\frac{b^2}{d^2}(1-\psi)^T L(1-\psi).
$$

In the gapless bulk $\psi\to1$ at infinity. With the **positive** lattice Laplacian the equation is $-J\Delta\psi=dK\psi$. The squared response $\Phi=\psi^2$ satisfies the exact local identity

$$
-J(\Delta\Phi)_i=2d k_i\Phi_i+
J\sum_{j\sim i}(\psi_i-\psi_j)^2 .
$$

The second term is the energy in relative field variations, with the edge contribution shared on summation. For example, summing the right side and multiplying by $a/(2d)$ gives the total energy in the preceding formula at zero gap. The left side is a boundary flux. One must keep the boundary or take the infinite lattice limit before dropping the gap.

For slowly varying positive fields, lattice spacing one and $\nabla^2$ the usual continuum Laplacian, the corresponding equation is $\nabla^2\psi=(d/J)k\psi$. With $c=1$, $\rho=ak$ and $G_{\rm eff}=d/(2\pi Ja)$ this agrees in form with [Giulini's reconstruction of Einstein's Prague theory, equations 20 and 23–24](https://arxiv.org/abs/1306.5966). The variational response is $\Phi$. The spatial lattice, sources, sign of the medium and static sector are supplied. This comparison does not constitute a controlled continuum limit. The scalar theory and its self-energy identity have precedents. There is no derivation here of spatial curvature, a massless spin-two field, Lorentzian dynamics or Einstein's 1915 equations.

## 4 · Cost, controls and reproduction

Each coherent displacement costs mean occupation $b^2\|h\|^2$. This diverges for nonzero limiting $Q$ in three dimensions despite finite energy. At $J=1$, $a=3/4,b=1/4$, compare $(1,1)$ with a continuously energy-matched $(s,0)$ on neighboring sites. At gap $10^{-14}$ the computed results are

| $d$ | $s$ | Charge difference | $-\log\mathcal V$ |
|---:|---:|---:|---:|
| 0 | 2.03035434 | 0.03035434 | 11.45921 |
| 1/12 | 2.02816901 | below $10^{-12}$ | 0.00249003 |
| 1/6 | 2.02621961 | −0.02621961 | 8.55025 |

[Python](../simulations/harmonic_binding.py), **python check.py harmonic_binding**. Infinite-volume heat integrals at gaps $10^{-2},10^{-6},10^{-10},10^{-14}$ use the scaled Bessel function and report estimated relative errors below $10^{-9}$. Energy matching residual below $10^{-13}$. A six-site ring checks the exact field identity and derivatives. Two coupled oscillators at local occupation ceilings 1, 2, 3, 4, 6 give variational energy errors 0.00410, 0.0000946, 0.00000139, $1.53\cdot10^{-8}$, $1.02\cdot10^{-12}$. These illustrate convergence at one fixed gap. Projecting oscillator hopping onto two levels is not the SWAP system of T52. Fixed-gap Taylor terms through total degree $2p+1$ survive a local cutoff $p$ because reaching a discarded state and returning requires at least $2(p+1)$ number-changing insertions. This argument gives no uniform bound as the gap closes.

[Lean](../formal-proofs/ObserverGravity/HarmonicBinding.lean) verifies cleared scalar identities, the algebraic selection step, square response and graph product rule. Coherent states, infrared integrals, branch control and the physical interpretation are outside Lean. Compare [the van Hove model](https://arxiv.org/abs/2407.20603), [bosonic orthogonality](https://arxiv.org/abs/cond-mat/0404590) and [mobile impurities](https://arxiv.org/abs/2004.07166). The specific proposed equal-energy visibility test needs independent review. A different free dispersion changes what it can select, as [T54](wave-vacuum.md) demonstrates.
