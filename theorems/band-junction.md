# T74 · When a local junction selects energy

**P09d.11 under [A77](../assumptions/).** Can we remove the tailored list of resonances in [T73](bounded-exchange.md)? Give three neutral carriers independent propagation bands and a single local interaction that can fuse two into one. We classify additive scalar observables of the freely propagating particles that are conserved in a specified set of scattering experiments.

**Result.** In the model below all such observables have the form $q_i(E)=aE+b_i$ almost everywhere, with the **same slope** on the three leads. Each accessible process $i\leftrightarrow j+k$ that has an open interval of real conversions adds one equation $b_i=b_j+b_k$. If all three are open, the only solution is $q_i(E)=aE$. A nonzero calibration then fixes $a$. Here the settings are three different choices of which carrier can split. Different maximum speeds remain possible. Below threshold the independent offsets survive the stated tests. Just above threshold the experiments that rule them out become rare.

The existence of an additional nonzero scalar readout, its additivity on free carriers and its conservation by all the settings are hypotheses. The result constrains what such an observable could measure. It supplies neither a gravitational boundary field nor an instrument reading the entire spectrum.

## 1 · Microscopic experiment

Take three semi-infinite spin chains with sites $n=1,2,\ldots$, unit spacing and $\hbar=1$. On each chain the vacuum has no spin flips. Use onsite terms $\mu_i n_{i,n}$ and hopping $-t_i(\sigma^+_{i,n+1}\sigma^-_{i,n}+\mathrm{h.c.})$ with $t_i>0$. The one-particle dispersions and positive energy intervals are
$$
 E_i(k)=\mu_i-2t_i\cos k,\qquad 0<k<\pi,\qquad
 I_i=(l_i,u_i)=(\mu_i-2t_i,\mu_i+2t_i),\quad l_i>0 .
$$
Place a degenerate three-state switch at the junction. In switch state $i$ include just
$$
 V_i=g\big(\sigma^-_{i,1}\sigma^+_{j,1}\sigma^+_{k,1}+\mathrm{h.c.}\big),
 \qquad g\in\mathbb R\setminus\{0\},
$$
where $j,k$ are the other leads (the index $k$ here is a lead label). This is one time-independent Hamiltonian controlled by a conserved register. A setting is prepared before launch and remains unchanged, with no driving work. The junction breaks translation invariance. There is no momentum conservation requirement. The interaction has norm $|g|$ and can store energy during conversion. Incoming and outgoing energy comparisons are asymptotic, when the propagating states have left the junction.

For each setting use the invariant sector $N_i+N_j=N_i+N_k=1$, where $N_a$ counts excitations on lead $a$. Its Hilbert space is the direct sum of a single particle on $i$ and a pair, one each on $j,k$. On this sector $H_0=h_i\oplus(h_j\otimes I+I\otimes h_k)$ and $V_i$ couples the two endpoint vectors $|1\rangle$ and $|1,1\rangle$ with matrix element $g$. The calculation uses no truncation within this sector.

Test bounded measurable real functions $q_a(E)$ on the three bands, defined up to sets of measure zero. On the free single and pair channels let $Q$ multiply by $q_i(s)$ and $q_j(x)+q_k(y)$ respectively. Use **the same** functions for incoming and outgoing particles and for every switch preparation. Require $[S_i,Q]=0$ for the scattering operator in each tested sector. Equality of means for every incoming state suffices by polarization and unitarity. This excludes a setting-dependent redefinition of what the same remote particle carries. It leaves out coherent channel-mixing operators, trapped states, many-body sectors and charge deposited in a changed controller. The zero observable always passes. A physical calibration should use a packet of positive energy width, since a value at one ideal energy is not well defined for this class.

## 2 · Why the needed transitions actually occur

Use the sine transform on a half-line. The local spectral density and resolvent at its endpoint are
$$
 \rho_i(s)=\frac{\sqrt{(s-l_i)(u_i-s)}}{2\pi t_i^2}\,\mathbf1_{I_i}(s),
\qquad G_i(z)=\int\frac{\rho_i(x)}{z-x}\,dx
=\frac{z-\mu_i-\sqrt{(z-\mu_i)^2-4t_i^2}}{2t_i^2}.
$$
The density is zero outside the interval. The root behaves as $z-\mu_i$ at infinity. For the pair put $\rho_p=\rho_j*\rho_k$, $G_p(z)=\int\rho_j(x)G_k(z-x)\,dx$. In particular $\operatorname{Im}G_a(s+i0)=-\pi\rho_a(s)$. In the following, evaluate at $s+i0$.

The perturbation in this sector has rank two. We use the standard trace-class scattering theorem for existence and completeness on the absolutely continuous subspaces and the stationary scattering formula. See [Yafaev §4](https://arxiv.org/abs/1703.06624) and [Pushnitski and Yafaev §2, eq. (2.16)](https://arxiv.org/abs/1209.3582), with the resolvent sign convention above. Here the coupled vectors have continuous densities and finite boundary values off the band thresholds. One can work locally in the spectral intervals away from thresholds and extend almost everywhere. The pair channel orthogonal to its local vector at fixed total energy is unaffected.

On the endpoint vectors the transition matrix solves $T=V+V\,\mathrm{diag}(G_i,G_p)T$, hence
$$
 D=1-g^2G_iG_p,\qquad
 T=\frac{1}{D}\begin{pmatrix}g^2G_p&g\\g&g^2G_i\end{pmatrix}.
$$
In energy-normalized fibers $S=I-2\pi i ZTZ^\dagger$, where $Z$ inserts $\sqrt{\rho_i(s)}$ on the single channel and the vector $w_s(x)=\sqrt{\rho_j(x)\rho_k(s-x)}$ on the pair channel with measure $dx$. The formula follows also by restricting the free spectral transform to the endpoint vectors. The denominator is nonzero on the open pair band. When both densities are positive the two resolvents have strictly negative imaginary parts, so their product cannot be positive real. Outside the single band $G_i$ is real with a strict sign, whereas $G_p$ has nonzero imaginary part. The same observations show $G_i$ does not vanish there.

Two consequences drive the proof.

1. The pair-to-pair block differs from identity by a **nonzero rank-one operator** proportional to $|w_s\rangle\langle w_s|$ over the whole open pair band. Even where a single particle cannot leave on shell, virtual conversion redistributes the pair energy.
2. The single-to-pair probability for an incident particle of energy $s$ is
$$
 P_i(s)=\frac{4\pi^2g^2\rho_i(s)\rho_p(s)}{|D|^2}.
$$
It is positive exactly in the open overlap $I_i\cap(I_j+I_k)$ up to thresholds. This is not the probability for an arbitrary incident pair. Pairs orthogonal to $w_s$ cannot convert.

## 3 · Classification and falsifiers

For a rank-one operator $|w_s\rangle\langle w_s|$ to commute with multiplication by $q_j(x)+q_k(s-x)$, its range must be invariant. Since $w_s$ is positive almost everywhere on the available interval, the multiplier is constant there. Changing variables and using Fubini gives
$$
 q_j(x)+q_k(y)=f_i(x+y)\quad\text{for almost every }(x,y)\in I_j\times I_k .
$$
The function $f_i$ is bounded and measurable, for example by averaging against $|w_s|^2/\rho_p(s)$. Distributionally apply $\partial_x-\partial_y$ on this open rectangle. The result is $q_j'(x)=q_k'(y)$. Test against products of smooth compactly supported functions, one of integral one, to see both derivatives are the same constant. Thus the two charges are affine on their entire bands. Testing all three settings gives a common slope $a$.

A nonzero cross block forces $q_i(s)=f_i(s)$ for almost every $s$ in the overlap. This gives precisely $b_i=b_j+b_k$ if the overlap has positive length. Conversely these equations suffice, since each fiber then commutes with the displayed scattering matrix. The three offset rows are independent. Adding the other two relations eliminates each individual offset. With all three violations at most $\eta$ in absolute value each offset is at most $\eta$, assuming the common affine form. This last bound does not control estimation of the affine form from noisy data.

For identical bands $(1,B)$, the space has dimension four for $1<B\le2$ and dimension one for $B>2$. At $B=2$ the isolated endpoint carries zero scattering measure. Below threshold the particle count of any one lead is a counterexample within these tests. Even above threshold a **single** orientation allows independent offsets, for instance $N_i+N_j$ in that setting. With only two real conversions one offset survives. None of the necessity claims below threshold apply to untested higher-particle sectors.

**Equal gain does not select a speed.** Give the three leads bands $(1,4),(1,5),(1,6)$. All three overlaps are open. Their maximum group velocities $2t_i$ are $1.5,2,2.5$ respectively. This model has exact common additive calibration on the tested scattering states and different propagation laws. It lacks the additional current and tensor assumptions of [T25](constraint-gain.md).

## 4 · One bit can witness conversion, but only rarely near threshold

Replace $V_i$ by $V_i\otimes X$ with $X$ a flip of a degenerate bit prepared in zero. Conjugating the unmarked Hamiltonian by $P_{\rm single}\otimes I+P_{\rm pair}\otimes X$ gives the marked one. For an initial single, the bit therefore reports the pair sector **at any specified readout time**, with no change of the channel probabilities. A bit flip on the reverse event cancels the first one. Only the junction has to couple to the bit. The ready bit and readout time are supplied. Discarding the bit dephases the two sectors. This is the sector version of [T71](nested-clock.md), and an actual local test of a proposed particle-count invariant. It does not read the energy of the outgoing particles individually.

Set $B=2+\delta$ on identical leads. Write $s=2+z$ in the conversion interval, $0<z<\delta$. For fixed $g\ne0$ as $\delta\downarrow0$,
$$
 \rho_i(2+z)\sim c\sqrt{\delta-z},\quad
 \rho_p(2+z)\sim c^2\frac{\pi}{8}z^2,\quad
 c=\frac{1}{\pi(1/4)^{3/2}} .
$$
The second formula integrates $\sqrt{v(z-v)}$ from zero to $z$. The relative errors are uniform on the open interval by the explicit density. The endpoint Green functions are jointly continuous in this limit by the displayed square root and bounded convergence in the convolution. At $B=2,s=2$ the single resolvent is positive and the pair resolvent negative, so $D_*>1$. Consequently, for $C=4\pi^2g^2 c^3(\pi/8)/D_*^2$,
$$
 P_i(2+z)\sim C z^2\sqrt{\delta-z},\qquad
 \max_s P_i(s)\sim C\frac{16}{25\sqrt 5}\delta^{5/2},\qquad
 \frac{\int_1^B P_i(s)\,ds}{B-1}\sim C\frac{16}{105}\delta^{7/2}.
$$
The peak is asymptotically at $z/\delta=4/5$. Preparing independent single-particle probes with energy uniform on the **full** band therefore costs order $\delta^{-7/2}$ launches to see one conversion with fixed confidence. Concentrating within a fixed fractional neighborhood of the peak costs order $\delta^{-5/2}$ launches, ignoring the cost of the narrower packet. These are costs for this binary witness only. Conditioning on entrance energy in the overlap, or measuring scattering phases, changes the experiment. No bound is given on the total time for a finite autonomous observer.

## 5 · Independent numerical checks

Run **python3 check.py band_junction** with [band_junction.py](../simulations/band_junction.py). For $g=.45$ the two limiting coefficients are 3.78619 at the peak and 2.01576 in the full-band mean. At $\delta=2^{-12}$ the scaled probabilities are 3.78226 and 2.01336. The 64- and 128-node quadratures agree to relative tolerance $2\times10^{-7}$ on the specified grid. Endpoint substitutions remove square roots. The code checks the elastic reflection plus conversion probability sums to one. An auxiliary equal-spacing collision table has nullities 4,4,1,1 at $B=1.75,2,2.5,4$. The unequal bands above give 1. This table check uses already identified transitions.

For a separate dynamical test set $B=4$ and truncate the chains at $N$. Launch a single amplitude proportional to $\exp[-((n-n_0)/20)^2-ik_0n]$ where $E_i(k_0)=3.3$. Exponentiate the full sparse Hamiltonian of the selected sector with $N+N^2$ basis states. Independently average the continuum conversion formula with the squared sine-transform amplitude of the packet. The latter is the scattering prediction for the associated free incoming state. A finite launch need not yet be an asymptotic incoming state.

| $N$ | $n_0$ | Time | Finite pair probability | Scattering prediction | Absolute difference |
|---:|---:|---:|---:|---:|---:|
| 160 | 55 | 85 | .2485439580 | .2485440149 | $5.69\,10^{-8}$ |
| 210 | 72 | 108 | .2485440169 | .2485440172 | $2.65\,10^{-10}$ |

These are deterministic consistency checks with finite observation time and finite boundaries. They do not certify a convergence rate. The exact classification uses half-lines and asymptotic scattering before testing invariance. Exact finite bare resonances in T73 need not reproduce that limit. [Transfer.lean](../formal-proofs/ObserverGravity/Transfer.lean) proves a finite difference version of the common slope and exact and approximate elimination of the three offsets. Scattering theory, the measurable functional equation and the threshold law remain analytic.

## 6 · What is established elsewhere and what to test next

The idea that number-changing collisions select energy is established. In particular [Spohn, proposition 12.1](https://arxiv.org/abs/math-ph/0505025) treats a three-phonon functional equation with momentum conservation and ergodicity. See also [pair collisions](https://arxiv.org/abs/math-ph/0605069) and [one-to-two photon conversion in a waveguide](https://arxiv.org/abs/1602.05603). Here a local defect absorbs momentum and the accessible energy partitions follow from an explicit two-channel matrix. The combination of virtual pair redistribution, the three switch settings, unequal speeds and the quantitative cost of witnessing the threshold is a candidate for independent review. No claim of priority.

The next test is to replace the freely set switch by a dynamical degree of freedom and measure the scale with a finite apparatus. A changed switch may retain energy or a hidden charge. Requiring a common setting-independent charge by construction would miss that failure. A candidate gravitational response must also include stored energies, bound modes and the junction interaction, which these asymptotic tests never compare.
