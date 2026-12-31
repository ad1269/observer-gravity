# T50 · Two records at a mobile source

**P09d.4 under [A53](../assumptions/).** Can a local observer expose different contact responses even when two frozen propagation cones agree? Yes. Count arrivals and joint arrivals with a source excitation. Their combination measures the variance of the hopping factors at a single load. A positive variance refutes uniform dilution. A zero result does not certify the dynamics of the loaded medium.

## 1 · One moving charge

Take the [T49](incidence-load.md) steps $r_a$ and bare amplitudes $g_a$. Use one **fixed bright mode** per link. In the active arm multiply the balanced hopping by a real $0\le f_a\le1$, for example $f_a=(1+u y_a)^{-1/2}$. The effective coupling matches the frozen bright amplitude. T49 changes the actual set of active slots. Superposing two slot sets with distinct bright vectors would introduce additional overlaps absent here.

One source of charge $q$ moves on the cells with two internal rails, parked and active. Define $|+\rangle$ and $|-\rangle$ as their normalized sum and difference, choosing active minus parked for the latter, with $Z=+1$ on the active rail. Write $n_x$ for the projector on active at $x$. The hopping from the endpoint difference to oriented link $(x,a)$ is

$$
g_a[I+(f_a-1)n_x]\otimes |x,a\rangle(\langle x+r_a|-\langle x|).
$$

Include its adjoint. Both endpoints share the control at the origin. In units $\hbar=1$ the source has rest energy $3q$, position energy $J\Delta$ with positive axial graph Laplacian, and polarization energy $\Omega|-\rangle\langle-|$. Use $J=1/4$, $\Omega=12$. A single probe costs 5 plus $u/4$ when its cell or link origin coincides with the charge, independently of rail. The initial state has both systems at cell zero and polarization $+$. Its mean total energy including hopping is

$$
5+3q+u/4+2dJ.
$$

The hopping has zero initial mean and need not remain zero. This finite model pays for motion and permits transfer of energy between source and probe. [T51](dressed-source.md) instead puts a polarizable source at **every** site and exchanges internal states.

## 2 · A local measurement

Only count forward links $(0,a)$, which share the same source. Put $G=\sum_a g_a^2$, $p_a=g_a^2/G$, $s=E_p f$ and $z=E_p f^2$. Record $L$ when the probe occupies a forward link. Record $M$ when it also finds the source at zero in polarization $-$. In one application of the Hamiltonian the forward component, apart from a common sign, is

$$
\sum_a g_a|0,a\rangle
\frac{|\mathrm{parked}\rangle+f_a|\mathrm{active}\rangle}{\sqrt2}
$$

with source position zero understood. No diagonal term or source motion alone populates a link. Real matrices, initial amplitudes and projections make the probabilities even in time. Hence

$$
\ell=\lim_{t\to0}\frac{\Pr(L)}{G t^2}=\frac{1+z}{2},
\qquad m=\lim_{t\to0}\frac{\Pr(M)}{G t^2}=\frac{1+z-2s}{4}.
$$

A separate clock initially in state 0 with Hamiltonian $I+X$ has mean energy one and flip probability $\sin^2 t$. Divide by this probability in place of $t^2$ in the limits. This removes the displayed time unit. Estimation still needs repeated ready preparations, a common short observation window and enough rare clicks.

**Reversible detector.** On each basis configuration $j$ in the polarization basis, XOR its two flags into a blank two-bit tape by a permutation $U$. For $V|j\rangle=|j,\mathrm{flags}(j)\rangle$, the fixed Hamiltonian $H'=U(H\otimes I)U^\dagger$ obeys $H'V=VH$. The initial flags vanish. This dresses the affected transitions with local tape updates and preserves their spectrum. The record tracks current occupation and uncomputes on reversal. It is neither a permanent first-hit memory nor a freely added measurement of an unmodified drift. The tape is degenerate and no reset is included.

**Exact calibration alternative.** Prepare a direction register with amplitudes $\sqrt{p_a}$. Conditioned on direction, leave the parked arm in success and rotate the active arm to $f_a|\mathrm{success}\rangle+\sqrt{1-f_a^2}|\mathrm{failure}\rangle$. Retain both outputs. The above $\ell,m$ are now exact success and joint probabilities. This requires a prepared register, a flag, controlled rotations and a polarization reader. It tests a supplied implementation of the contact column. It does not establish short-time data from the drift without timing or gate resources.

## 3 · A one-load discriminator

Tracing out direction in the successful calibration branch gives the unnormalized source matrix $\frac12\left(\begin{smallmatrix}1&s\\s&z\end{smallmatrix}\right)$. Four times its determinant is

$$
V_f=z-s^2=4m-(\ell-1-2m)^2
=\sum_{a<b} p_a p_b(f_a-f_b)^2,
\qquad z=2\ell-1,\quad s=\ell-2m .
$$

For positive weights, purity after conditioning on success forces identical factors. Equivalently the source retains no information about direction in this branch. At one positive load with the T49 formula this fixes all $y_a$ to the same value. Comparing $z$ across two such stars fixes a common attenuation. Nothing in energy conservation requires the purity test to pass.

For the three-dimensional networks write $A=\sum_a g_a^2 f_a^2 r_a r_a^T$. For unit $v$, $v^T(A-zI)v$ is the covariance of $f_a^2$ with $G(v\cdot r_a)^2$. The first variable has variance at most $4V_f$ by the pair identity. The second has mean one and second moment at most $G$, since $\sum g_a^2(v\cdot r_a)^4$ equals $\sum v_i^4$ for axes and $(3+\sum v_i^4)/4$ for mixed contacts. Thus

$$
\|A-zI\|_{\rm op}\le 2\sqrt{(G-1)V_f}.
$$

Add the two bounds and $|z_1-z_2|$ to bound frozen tensor disagreement. This inference assumes the same rule throughout a frozen patch. It describes no ballistic cone for the moving charge. [T52](record-force.md) uses the uniform case $m=(1-f)^2/4$ to predict a static interaction and clock shifts.

## 4 · Checks

Run **python check.py recoil_readout**. The [script](../simulations/recoil_readout.py) uses five- and ten-cell quotients in two and three dimensions. At $q=2$, $u=1$, T49's crossing has both tensors $I/2$. The uniform star gives $(\ell,m,V_f)=(0.75,0.021447,0)$, the mixed star $(0.722222,0.032578,0.012709)$. At $t=0.2$ the mixed source leaves the launch cell with probability 0.014843 and its free energy rises by 0.023825 with compensating change elsewhere. Disabling the density term independently isolates transfer-induced recoil.

Checks include the exact detector permutation, numerical one-step identities to $10^{-14}$, energy conservation to $10^{-10}$ and clock-normalized extrapolation at $10^{-3},5\cdot10^{-4}$ to $3\cdot10^{-9}$. No sampling. [Lean](../formal-proofs/ObserverGravity/RecoilReadout.lean) verifies cleared rational reconstruction, variance rigidity and a transfer-only counterexample. Quantum dynamics, irrational factors and matrix estimates remain analytic. No priority claim.
