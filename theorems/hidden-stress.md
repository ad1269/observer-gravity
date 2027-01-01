# T93 · Can a change in hidden energy reach another clock?

**P09d.16 × R1n × R3n under [A96](../assumptions/).** [T91](relational-faces.md) leaves a real interaction energy invisible to every reduction of the paired registers. Change one assumption. Give the same bonds a shared quantum deformation. The distant phase now depends on an independently computable susceptibility. One can make the leading source depend only on energy throughout a specified class while keeping a nonzero reading. A finite-coupling test then breaks that agreement.

This is a periodic chain with four registers, six spin qubits and four field qubits. Nothing in the inverse reconstruction forces us to include the field or give it the law below. Treat these as proposed microscopic interactions. In particular neither the phase nor a deformation of a material bond is an Einstein metric.

## 1 · Fixed Hamiltonian for each setting

Keep the T91 ring and designate bond 0 (2 to 0) as source, bond 2 (3 to 1) as sensor. They have no endpoint in common. Index the bonds by the T91 table. Attach one binary strain $Z^f_e$ per bond. Bond adjacency here means sharing a register. Use $\hbar=1$ and
$$
H_f=-\frac{\Omega}{2}\sum_e X^f_e-\kappa\sum_{e\sim l} Z^f_e Z^f_l,\qquad
H=H_f-\frac12\sum_{e,\nu}d_{e\nu}[(I+g Z^f_e M)n_e]\cdot S_{e\nu}.
$$
Each adjacent pair is counted once, $\Omega=2.4,\ \kappa=.45$, $n_e=(a_e,b_e)^T$ and $S=(\cos\theta X+\sin\theta Y,s Z)^T$ with the same dependence on marks as in T91. $M$ is a real two-by-two matrix. Thus only interactions, signs and ratios are specified. $g=0$ recovers T91 with a decoupled strain ground state. A fixed zero of energy is used throughout. At nonzero $g$ the elementary response is still specified at the Hamiltonian level. It includes a field-dependent interaction, with no weak-measurement or classical-field replacement.

All mark sectors have identical spectra. The spin frame unitary for each spin is $U_h=R_Z(\theta)X^{[s=-1]}$ relative to zero angle and positive sign, tensored over spins. If $v$ is any eigenstate in the reference sector, the paired state with conditional vectors $U_h v$ is stationary. At zero coupling this choice differs from the T91 spinors by local mark phases. Use T91's three different preparations of the excited source. For small $g$ continue the isolated eigenstates issuing from each one. These are alternative prepared states, with no change to the Hamiltonian. Their **unperturbed** energies differ by .26 in adjacent trials. We separately test equal total energy in §4.

**Local clock statistic.** For the sensor change the circular mark by $\delta=2\pi/3$, preserving the incoming head sign. Use regular six-mark faces with alternating head signs. Only the sensor spin rotates in this step. Let $m=\langle v|Z_{\rm sensor}|v\rangle$. Its overlap is
$$
\cos(\delta/2)+i s m\sin(\delta/2).
$$
It is independent of every unmeasured mark even if the strain and other spins are entangled. Comparing the two head polarities therefore gives $\tan(\Phi/2)=\sqrt3\,m$ by the T91 passive measurement. This is a change in a relative coherence, **not** the frequency of a freely running clock. The cyclic order and the unweighted ring distance have not changed.

The T92 active loop gives the same ratio. Flip the head sign by a one-mark move on its register. Its relative unitary is independent of the circular mark of the sensor, so its overlap cancels between routes. The code multiplies all four full-state overlaps and retains the two-route acceptance. In particular this check does not equate an unconditioned plus count with a phase.

**Resource difference at nonzero coupling.** Local batteries paired to independent spins implement T92 at $g=0$. The same measurement of a full eigenbranch at $g\ne0$ would require more. For example give the finite body a complementary battery with ready energy $B$ at least the spectral width. For each selected initial eigenindex $p$ reserve labels for final $q\ne p$ at $B+E_p-E_q$, reusing the ready label for $q=p$. A copy of the change-of-basis unitary acts in each of these mutually orthogonal energy shells, with identity on the complement. Even repeated battery energies can use distinct labels. Write a flag for leaving the ready label. The required level count is at most $1+D(D-1)$ for $D=1024$. This construction presumes full spectral information and nonlocal coupling. The active rates at nonzero $g$ use this idealization, computed from overlaps, without a simulation of that many battery levels. The passive statistic above only needs the selected registers and coherence access. Neither access model is a proof of local measurement synthesis.

## 2 · Predicted signal from a static energy derivative

Use $H_f$ eigenvectors $|0\rangle,|k\rangle$ with energies $\epsilon_k$ and define
$$
\chi_{rs}=2\operatorname{Re}\sum_{k>0}
  \frac{\langle0|Z^f_r|k\rangle\langle k|Z^f_s|0\rangle}{\epsilon_k-\epsilon_0},
\quad L_e=n_e^T M n_e,\quad D_e=(M n_e)_2-b_e L_e.
$$
$L_e$ is a fractional energy derivative at unit deformation parameter. $D_e$ is the derivative of the polar component of the normalized direction. Write $E_e=\sum_\nu d_{e\nu}(q_{e\nu}-1/2)$ for the spin energy in the unstrained branch. The diagonal source is $\tau_e=L_e E_e$. For two preparations differing only by $\delta E_s$ in bond $s$, and a lower-branch sensor $r\ne s$,
$$
\boxed{\delta\langle Z^f_r\rangle=-g\chi_{rs} L_s\,\delta E_s+O(g^3),\qquad
       \delta m_r=-g^2 D_r\chi_{rs} L_s\,\delta E_s+O(g^4).}
$$

**Proof.** Require a simple isolated branch at zero, with the strain in its ground state. Global field flip relates $g$ and $-g$. First-order perturbation of the field reading only sees matrix elements leaving the spin configuration unchanged, which gives the first formula. For the second add a probe term $-f Z_{\rm sensor}$ in the reference sector. At fixed $f$, second-order energy perturbation from intermediate states leaving all spins unchanged is $-\tau^T\chi\tau/2$. Every remaining intermediate state flips exactly one spin. Its denominator is the field excitation plus that spin's signed gap. These terms are additive over individual spins. Their mixed difference between source preparations and derivative in the separate sensor bias is zero. This cancellation does not require a slow field.

Now $m_r=-\partial_f E$ and $\partial_f\tau_r|_0=-D_r$ by differentiating the normalized direction, since the sensor is in the lower branch. All other $\tau_e$ are independent of $f$. Differentiate the cross term and use field parity to obtain the second formula. The expansion concerns a finite system at small $g$. Degeneracies, a change of branch or a divergent susceptibility require a new analysis.

## 3 · Universality at leading order

* Head-only coupling $M=\operatorname{diag}(0,1)$ gives $L=b^2$, $D=b(1-b^2)$. The distant effect can measure the redistribution, but equal increments on different types of bonds have different gains.
* Uniform dilation $M=I$ gives $L=1$, $D=0$. Every field sector preserves all the spin axes exactly, so the field responds to the load but the spin-based phase is unchanged for the continued product branch.
* Demand $L=\lambda$ for every orientation $n$ on an open arc. The symmetric part of $M$ must be $\lambda I$ by the constant quadratic form on unit vectors. The general solution and its sensor gain are
$$
M=\begin{pmatrix}\lambda&-\omega\\ \omega&\lambda\end{pmatrix},
\qquad D=\omega a .
$$
Thus a common leading source permits an independent rotation. The ratio $\delta m_r/(\omega a_r)$ is a calibrated common reading, when nonzero. Requiring universality was an extra test. Uncoupled reserves, field energy and work to build the device are outside the claimed source class.

**Checks.** In [hidden_stress.py](../simulations/hidden_stress.py), diagonalizing the 16-dimensional field gives $\chi_{\cdot0}=(.95270139,.39657925,.25977636,.39657925)$. Full sparse diagonalization keeps all 1,024 spin and field basis states per mark sector. The sensor has $b=.52$. For the ratio $\delta m/(g^2\delta E_s)$,

| Coupling | Predicted limit | Extrapolated first increment | Extrapolated second increment |
|---|---:|---:|---:|
| Head only | −.03548055 | −.03548055 | −.03548055 |
| Head only with disconnected field | 0 | 0 | 0 |
| Uniform dilation | 0 | 0 | 0 |
| $\lambda=1,\omega=.5$ | −.11094610 | −.11094609 | −.11094610 |

The last row gives phases $1.481043,\ 1.480352,\ 1.479634$ radians at $g=.12$. For a T92 stop the middle preparation has .261761 acceptance, .119059 minus and .738239 rejection. The signs are resolved relative to the same branch convention. A change of $10^{-3}$ in phase can demand millions of observations even at this acceptance.

The calculation uses $g=.12,.08,.04,.02,.01,.005$, verifies parity at $\pm.08$, checks the overlap with each original state and extrapolates linearly in $g^2$ using the smallest two. The largest extrapolation error for the polarization coefficient was below $2\times10^{-8}$. Sparse eigensolves use the same starting seed 93093 and require residual norms below $10^{-10}$. There is no certified rounding or branch-isolation bound on the whole interval.

## 4 · Match the total ground energy instead

At finite $g$ the two excited increments need not even cost the same total energy. To test this loophole, keep the receiver and field fixed, and prepare two source materials **in their ground branches**, changing only three source gaps. They can be selected by a conserved material label. Compare $(.44,.70,.96)$ with $(.2,.9,d)$ and solve for $d$ by matching the full lowest eigenvalue, including the quantum field, on $[.95,1.1]$. Use dilation plus rotation as above.

| $g$ | Matched $d$ | Difference in remote strain | Difference in $m$ |
|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 |
| .04 | .9999890163 | −4.117e−7 | −7.007e−9 |
| .08 | .9999579095 | −3.024e−6 | −1.025e−7 |
| .12 | .9999115807 | −8.894e−6 | −4.494e−7 |

All energy mismatches were below $10^{-11}$. Disconnecting the field removes the remote effect. Pure dilation gives identical matched readings. These tiny effects are **numerical evidence** against exact composition independence of the bare kinetic law, without any claim of a measurable anomaly in nature. [T94](split-rigidity.md) gives a separate exact test that avoids tuning the final energy and changes only the field hopping rule.

**Context.** Interacting conditional clocks have been studied by [Smith and Ahmadi](https://arxiv.org/abs/1712.00081). Static susceptibility and perturbation theory are standard. The model-specific question is whether a single measured phase decodes the response of matter whose energy was invisible to all the original paired-register measurements. A spin susceptibility is a long way from a gravitational constraint. See [Grumiller, Kummer and Vassilevich](https://arxiv.org/abs/hep-th/0204253) on the specific role of dilaton gravity in two dimensions.
