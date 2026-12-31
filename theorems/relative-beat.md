# T52b · Relative clocks and the next binding test

**Question under [A55](../assumptions/).** For the held dimers of [T52](record-force.md), does the coupling $d=b^2/a$ make the distant response proportional to the entire kinetic and interaction energy through cubic order in a single source? For every $a>0$, $b\ne0$, $J>0$ it fails. A separate calculation shows how exchanging the signs of two clocks removes an infrared divergence in their interference cost.

Keep T52's Hamiltonian, constant rest offsets and units. Take all weak derivatives first on finite periodic lattices at positive gap $\Omega$, then the bulk limit, then $\Omega\downarrow0$ in three dimensions. Take large separation last. All energy remainders refer to the initial finite system. Write $G=(\Omega I+J\Delta)^{-1}$, $G_i=G_{i0}$ and $g=G_{00}$.

## 1 · Compare a pair of clocks

Prepare two coherent branches of signed kinetic charges $\pm h v$ with their respective source ground states. Let $e_x$ denote a unit vector at site $x$. Use $v=e_x$ for a single clock and $v=e_x-e_y$ for a relative clock. The latter exchanges the bonding signs of two dimers while keeping their summed bare kinetic energy fixed. The visibility after discarding the source is the absolute overlap of its two ground vectors. Their first-order corrections are $\pm bh\sum_i(Gv)_i |i\rangle$, with $|i\rangle$ the single defect at $i$. Normalization and evenness under branch exchange give

$$
1-\mathcal V=2b^2 h^2\|Gv\|^2+O(h^4).
$$

Adding a weak charge $s$ at $z$ on both relative branches produces a signed energy difference, hence a beat frequency,

$$
E(se_z+hv)-E(se_z-hv)=-4b^2sh(G_{xz}-G_{yz})+O((|s|+|h|)^3).
$$

The linear energy cancels because $\sum_i v_i=0$ for the exchange arms. The quadratic energy difference retains only the cross term with $s$. Observing the beat requires a relative phase reference, coherent preparation of two dressed configurations and joint readout or equivalent exchange of records. No autonomous preparation or guaranteed contrast at fixed nonzero amplitude is assumed.

In the bulk write $\lambda(p)=4J\sum_i\sin^2(p_i/2)$ and integrate over the Brillouin zone with measure $d^3p/(2\pi)^3$. The single-clock coefficient uses

$$
H_2^{\rm loc}=(G^2)_{00}=\int(\Omega+\lambda)^{-2}
\sim \frac{1}{8\pi J^{3/2}\sqrt{\Omega}} .
$$

Rescale $p=\sqrt{\Omega/J}\,q$ near zero and use the quadratic lower bound on $\lambda$ to dominate the rescaled integrand. The relative coefficient inserts $2-2\cos(p\cdot(x-y))$ into this integral. The extra two powers of momentum make it finite at fixed separation. For adjacent sites symmetry gives $\|Gv\|^2=(g-\Omega H_2^{\rm loc})/(3J)$ exactly. This resolves a divergence of the visibility susceptibility. It leaves open the cost of preparing the states as the gap closes.

## 2 · An exact torque identity

Put one signed charge $k$ at the origin. Let $z_i=\langle Z_i\rangle$, $p_i=\langle P_i\rangle$ in its dressed ground state. With $\mathrm{SWAP}_{ij}=(I+X_i X_j+Y_i Y_j+Z_i Z_j)/2$, stationarity of $Y_i$ gives

$$
[(\Omega I+J\Delta)z]_i=2b Q\,\delta_{i0}+\sum_{j\sim i}F_{ij},
\quad F_{ij}=2J\langle Z_i P_j-P_i Z_j\rangle,
\quad Q=k(1-2p_0)-\frac{dk}{2b}z_0 .
$$

Antisymmetry gives $\Omega\sum_i z_i=2bQ$. Through second order the one-defect amplitudes are $bkG_i-dbk^2g G_i$. The middle diagonal interaction acts only at the origin. Thus $z_i=2bkG_i-2dbk^2 gG_i+O(k^3)$ and $p_i=b^2k^2G_i^2-2db^2k^3gG_i^2+O(k^4)$. It follows that

$$
Q=k-dgk^2+(d^2-2b^2)g^2k^3+O(k^4).
$$

An identical infinitesimal test dimer at $i$ measures the derivative of the energy in its strength. Subtract the bare derivative $a$ to get $R_i=-bz_i+dp_i$. The integrated reading $-\Omega\sum_i R_i/(2b^2)$ equals $Q-\Omega d\sum_i p_i/(2b^2)$. The correction vanishes through cubic order in the specified limits since $\Omega H_2^{\rm loc}\to0$. A distant single test needs additional control over the exchange flux.

## 3 · Why the flux contributes no distant monopole

Write $L_2$ for the restriction of the unperturbed source Hamiltonian to unordered pairs of distinct defects. It is $2\Omega$ plus $J$ times the graph Laplacian for moving either defect one step without collision. The two-defect amplitude at second order is $b^2k^2 W_{ij}$, where

$$
(L_2 W)_{ij}=\delta_{i0}G_j+\delta_{j0}G_i .
$$

Only the interference of one and two defects contributes to the cubic flux. Therefore

$$
F_{ij}=4J b^3 k^3(G_j-G_i)W_{ij}+O(k^4).
$$

Acting on $G_iG_j$ with $L_2$ gives the same right side plus $J\mathbf1_{i\sim j}(G_i-G_j)^2$, from removing the two moves onto an occupied site. Positivity of the inverse by heat evolution implies $0\le W_{ij}\le G_iG_j$.

At fixed gap the bulk limit follows from the exponentially weighted heat integrals, since finite-time walks converge locally. Then $W$ increases to a finite limit as the gap decreases by positivity and the product bound. Uniformly in the bulk for small gaps, $G_i=O((1+|i|)^{-1})$ and a nearest difference is $O((1+|i|)^{-2})$. To see this, partition the Fourier integral smoothly into dyadic shells of radius $h$ near zero. With $l=0,1$ differences, rescaling and integrating by parts $N$ times bounds each shell by $C_N h^{1+l}(1+h|i|)^{-N}$, since the rescaled denominator divided by $h^2$ is bounded below there and its reciprocal has bounded derivatives. The smooth outer part decays rapidly. Sum the shells.

Hence the cubic flux is $O((1+|i|)^{-4})$. Applying $G$ to its divergence pairs each edge flux with $G_{xi}-G_{xj}$. For $r=|x|$, edges within $r/2$ of the origin contribute $O(r^{-2})$ by summability. Within $r/2$ of the detector the flux is $O(r^{-4})$ and the summed Green differences are $O(r)$. Elsewhere the differences are $O(r^{-2})$. These bounds also justify taking the gap limit. The local detector term $dp_x$ decays at least as $r^{-2}$ through cubic order.

Since $G_x\sim 1/(4\pi Jr)$ as in T52, the exchange flux cannot modify its leading coefficient. Coefficient by coefficient through $k^3$, $R_x=-2b^2Q G_x+O(r^{-2})$. T52's pair calibration requires $Q=E(k)/a$. At the tuned coupling the quadratic coefficients agree but

$$
\boxed{[k^3]\left(Q-E/a\right)=-2b^2g^2\ne0.}
$$

The factor $1-2p_0$ records saturation of a two-state source. The failure concerns a static scalar response, even after restricting attention to kinetic charges.

## 4 · Checks and next test

Run **python check.py relative_beat**. [Six-site diagonalization](../simulations/relative_beat.py) at $\Omega=1,J=1/2,a=3/4,b=1/4$ gives single and relative visibility loss coefficients 0.04833333 and 0.04777778, and relative splitting 0.02777778 at $s=h$ after division by $h^2$, using $d=0$. At $d=1/12$ the finite integrated reading minus $E/a$ has quadratic and cubic coefficients $-0.01611111,-0.04017695$. Two-step extrapolations use 0.01 and 0.02 for clocks, 0.02 and 0.04 for charge and spatial cubic response, absolute tolerances at most $3\cdot10^{-9}$. For the infinite cubic lattice at $J=1,\Omega=10^{-8}$, heat quadrature gives $H_2^{\rm loc}=397.89952$ and adjacent $\|Gv\|^2=0.08423969$, with estimated integral errors below $10^{-7}$. The limits and torque proof are analytic.

Does lifting the local saturation restore the energy criterion beyond perturbation theory? See [T53](harmonic-binding.md).
