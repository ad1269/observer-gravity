# T95 · What one returning clock can reconstruct

**R1o × R3o under [A98](../assumptions/).** A two-level clock can give exactly the same complete return record for a neighbor and the opposite contact of the [T91](relational-faces.md) ring. Even the launch energy, launch couplings, trace and uniform stationary state agree. Change one resource. A single carried clock with eight suitably spaced levels suffices in the eight-orbital model to recover the entire return probability curve from time-integrated output statistics. This is an identification theorem with ideal data. The clock, detector law, route architecture and a bound on hidden levels are inputs.

## 1 · Two rails and one local turn

Number **bonds** by T91 table order. Sharing a register gives the cycle $0,1,2,3,0$. Add a resonant two-rail orbital on each bond with common gap $D$, e.g. 20 in example energy units, and work at exactly one excitation. Slots 0–3 are outgoing and 4–7 incoming. The only rail conversion joins $k$ to $k+4$ at the challenged bond. Start at $s=0$ and ask for $f=4$, a local record at home. Hops are reversible. With $\hbar=1$, drop the common $D I$ and use

$$
H=\sum_{a\sim b}J_{ab}(|a\rangle-|b\rangle)(\langle a|-\langle b|),\quad J_{ab}>0.
$$

This is an exchange plus two diagonal terms per edge. The local couplings supply routes, with no sequence of switch times. Every connected choice has the same uniform zero state. The ready state costs $D+H_{ss}$ in mean energy and has variance $\sum_{a\sim s}J_{as}^2$. These comparisons first decouple the spins and strain from the mobile orbitals. A field that splits clock frequencies or entangles with the carrier requires a separate analysis.

A carried two-level reference starts in 0 and exchanges its two labels with Hamiltonian $\omega X/2$, commuting with the route. It adds zero mean energy and $\omega^2/4$ variance. A common offset makes the levels positive if needed. Read the terminal label at one random freeze. Assume **a supplied detector bath** with the same hazard $\lambda>0$ at every occupied slot. For instance use local capture maps $\sqrt\lambda\,|a,\mathrm{stored}\rangle\langle a,\mathrm{mobile}|$ preserving the internal label. Their squared sum is $\lambda I$ on the mobile subspace. A single jump halts transport and freezes the label in an ideal memory. One may count just home detections per known launch over repeated independent trials. Formally the observation window is infinite. Cutting at $T$ loses at most $e^{-\lambda T}$ probability. Completion heralds, preparation, bath energetics, memory stability and reset remain external. At a miss we retain only a failure symbol. This is neither first passage nor a derivation of an irreversible arrow.

Write $p(t)=|\langle f|e^{-itH}|s\rangle|^2$ and

$$
F(z)=\int_0^\infty e^{-zt}p(t)\,dt,\qquad
P=\lambda F(\lambda),\qquad C=\lambda F(\lambda-i\omega).
$$

No experimenter needs to select an elapsed time. The probability of return and bit 1 is $(P-\mathrm{Re}\,C)/2$. The orthogonal quadrature gives the remaining component. Thus $P,C$ determine the entire unnormalized returned qubit and all misses, even for general input qubits. The conditional mean age $-F'(\lambda)/F(\lambda)$ is a calculated comparison, generally inaccessible from this one clock. Energy-sensitive preparation and phase readout at home are granted. No remote pair tomography enters this protocol.

**Is any information actually received?** Give the target an independent secret bit. Apply its controlled XOR to a spare degenerate travelling tag on either direction of the turn, with no change to diagonal terms. Conjugation by that XOR on the whole incoming rail proves exact transfer on every return, unchanged yield and no need to monitor a path. A disconnected blank never returns. Independent preprogrammed home rotors with no access to the random bit have only half success given a return, assuming the return declaration itself is local to home. Pre-shared settings or a hidden communication channel would invalidate this exclusion.

## 2 · One instrument has an exact distance ambiguity

At $\lambda=1$, $\omega=.35$, the [simulation](../simulations/return_clock.py) gives the following values. Units are inverse unit exchange for ages. All probabilities include failures unless conditioned.

| Turn or change | $P$ | Mean age given return | Return and bit 1 | Bit 1 given return |
|---|---:|---:|---:|---:|
| Home | .130127 | 1.522 | .013418 | .10311 |
| Neighbor | .012303 | 2.370 | .002250 | .18286 |
| Opposite | .055133 | 2.745 | .012222 | .22169 |
| Neighbor, turn exchange .25 | .001076 | 2.857 | .000275 | .25609 |
| Neighbor, extra potential 2 at outgoing target | .006547 | 2.101 | .000977 | .14917 |
| Neighbor with a side pocket | .008764 | 2.263 | .001472 | .16800 |
| Two hops on a branched tree | .004503 | 3.081 | .001237 | .27465 |

Unit weights unless changed. A weak local turn can make the nearer return older. Permuting two hidden, identically propagated and degenerate storage channels leaves all readings unchanged. For the two **known** unit-weight alternatives, 4,022 launches suffice by Hoeffding for error below .05 from $P$ alone using their midpoint threshold. Unknown couplings are a different inference problem.

**Certified collision of records.** List weights in cyclic order starting at home on each rail, then the turn. The two rows use

$$
(1,a,1/2,1;\;1,a,1/2,1;\;4-2a), \qquad
(1,d,e,1;\;1,e,d,1;\;5-2d-2e)
$$

for $k=1,2$ respectively. Both launch and terminal columns agree, with ready energy above the gap 2 and trace 18. There is an exact solution equating the three real observations within $10^{-10}$ in max norm of

$$
x_0=(1.687072462351315, .433513266906800, 1.872883424414568).
$$

At the center $P\simeq .004613972$ and the conditional bit-1 probability is .243620 in both trials. Their calculated conditional ages are 2.8112 and 2.8449. At $\lambda=2$ even $P$ separates them (.00104469 vs .00090248).

**Proof with integer residuals.** Let $G(x)$ be the difference of $(P,\mathrm{Re}\, C,\mathrm{Im}\, C)$ between the rows. Each complex reading equals entry $(44,00)$ of
$M^{-1}$, where $M=I+i(K-\nu I)$, $K=H\otimes I-I\otimes H$ and $\nu=0,.35$. Hence $\|M^{-1}\|_2\le1$. For each row and each active variable, $\|\partial H\|_2\le8$ by summing edge norms, so $\|\partial K\|_2\le16$. Each variable affects only one row. Every second partial of each component of $G$ is at most $2\cdot16^2=512$ in magnitude by differentiating the resolvent twice.

The companion's **certificate()** uses the integer matrix

$$
B=\begin{pmatrix}
-1170&314&1375\\
2063&-1094&-2045\\
-2355&1090&2474
\end{pmatrix}.
$$

It checks integer residuals of the two columns $u=M^{-1}|00\rangle$, $v=M^{-1}|44\rangle$ after rounding candidate solutions. Each error norm is below $10^{-22}$ since the residual one-norm is below that bound. The symmetric matrix $M$ gives derivatives $-i v^T(\partial K)u$, with error below $4\times10^{-21}$ per entry. In max vector and induced row-sum norms the integer checks give $\|B\|<6000$, $\|B\widehat G\|<10^{-11}$ and $\|I-B\widehat{DG}\|<1/4$. Including column errors gives bounds $1.1\times10^{-11}$ and .251. On the entire cube of radius $r=10^{-10}$, variation of the latter matrix is at most $6000\cdot9\cdot512r<.01$. Thus $x\mapsto x-BG(x)$ contracts the cube into itself. The derivative bound implies $B$ invertible. Its fixed point equates the records exactly. This proof combines an analytical norm argument with deterministic integer checks, separate from the floating estimates of probabilities. All weights remain positive.

## 3 · A finite remedy under a size bound

**Theorem.** For any real symmetric $H$ of dimension at most $n$ with orthogonal distinct real start and end basis states, one decoupled clock with $n$ levels and all positive pair gaps distinct determines the full function $p(t)$ from exact terminal state tomography at a single known freeze rate. No reconstruction of the eigenvectors is required.

Prepare equal amplitudes in the clock energy basis with energies $E_i$. The returned clock matrix element $(i,j)$ is $\lambda F(\lambda-i(E_j-E_i))/n$. Since the route matrix is real, $p(t)$ is a sum of a constant and at most $m=n(n-1)/2$ cosines of nonzero gaps. Consequently

$$
z F(z) = R(z^2),\qquad R(x)=c_0+\sum_{l=1}^m c_l\frac{x}{x+\Delta_l^2}.
$$

The numerator degree is at most $m-1$ since $p(0)=0$. The denominator degree is at most $m$. Two candidates agreeing at the $2m$ distinct complex points from the ordered off-diagonal pairs have a cross difference polynomial of degree at most $2m-1$ with $2m$ roots. Thus $R$ is unique, as is $p$ by Laplace inversion. Hidden modes can still leave all probabilities identical. A constant rescaling of clock, bath and route energies together cannot be detected.

For eight orbitals use $.35(0,1,4,9,15,22,32,34)$, of span 11.9. Numerically the largest returned density entry difference on the matched pair is .00020565. The exact nearby collision cannot erase this signal. Moving the parameters by $r$ changes a difference of resolvent entries by at most $3\cdot16r$, before dividing by eight. The clock spends mean energy $\sum_i E_i/8$ above its lowest level and has variance $\sum_i E_i^2/8-(\sum_i E_i/8)^2$. A bounded quadrature estimate to fixed accuracy takes inverse-square accuracy in independent launches by Hoeffding. Interpolation with noisy data may be severely ill-conditioned. There is no uniform finite sample promise for unrestricted weights. The claim concerns one fixed clock design across repeated runs.

**Distance.** Let $r_*$ be the first power with $A=(H^{r_*})_{fs}\ne0$. Then for real $H$,

$$
p(t)=|A|^2t^{2r_*}/(r_*!)^2+O(t^{2r_*+2}),\qquad
P=\binom{2r_*}{r_*}|A|^2\lambda^{-2r_*}+O(\lambda^{-2r_*-2}).
$$

The latter expansion follows by integrating the Taylor series at large $\lambda$ or using the finite cosine expansion. With one turn and positive edges all shortest products have the same sign. Thus $r_*=2d+1$ for distance $d$ on the contact graph, independent of diagonal loads. The unit-weight near and far cases have $(r_*,A)=(3,-1),(5,-4)$, yielding leading coefficients 20 and 4032. This works for branching rails too. Flipping one hopping sign in the outgoing cycle can hide the opposite target completely. The companion checks vanishing powers through 7, sufficient by Cayley–Hamilton. Internal transitions misidentified as spatial hops also defeat the rule, as in [T71](nested-clock.md). The theorem presupposes which changes carry a particle between contacts.

**Relative rates.** In the [T92](order-meter.md) three-stage family hold ready energy $u$ fixed and vary $v$. Its trace $3(u+v)/2$ cannot also stay fixed. The leading return coefficient is $6u^2v^2/4$, so three distinct clock gaps suffice to recover positive $v$ at known $u$. At $u=1$, $v=.5,1,1.5$, the same stationary history has $P=.060606,.150000,.163971$. Even a fixed trace leaves ambiguity in the four-slot path with weights $(1,1,1)$ or $(1,.5,1.5)$, where $P=.099346$ or $.043742$ respectively. Here the launch column, trace and stationary vector agree. The first differing update weight is a property of the allowed Hamiltonian transitions.

## 4 · A closed stationary alternative for the three-stage ambiguity

Can one avoid even the Poisson appointment? In a **different device**, double the orbitals and add one local source. Form the bipartite exchange

$$
Q=\begin{pmatrix}0&A^\dagger\\A&0\end{pmatrix},\qquad
A=[\eta |s\rangle, H-i\mu I],\quad \eta,\mu>0.
$$

Each matrix element connects at most neighboring orbitals, with an on-site complex coupling. Use a common gap larger than $\|H\|+\eta+\mu$ if positivity is required. Since $AA^\dagger\ge\mu^2 I$, there is a unique normalized zero mode up to phase, with nonzero spectral magnitudes at least $\mu$. Its occupied sublattice is proportional to $(1,-\eta(H-i\mu I)^{-1}|s\rangle)$. Preparing this mode is a resource. One could externally ramp $\eta$ from zero along the gapped branch in the adiabatic limit. No finite autonomous preparation is proved. Compare local terminal and source occupancies $q,p_s$, counting all other outcomes as misses. Direct inversion in T92 gives

$$
\frac{q}{\eta^2p_s} =
\frac{u^2v^2}{4\mu^2[\mu^4+(9(u^2+v^2)/4+uv/2)\mu^2+4u^2v^2]}.
$$

At fixed positive $u,\mu$ division by $v^2$ in the bracket proves strict increase with $v$. For $u=\eta=\mu=1$ the same three choices yield $q=.007937,.016129,.020179$. This determines a generator parameter without real-time sampling, via a supplied second physical realization of its matrix elements. It supplies no passage or irreversible clock.

**Checks and context.** Run **python3 check.py return_clock**. Full returned states are compared with the scalar resolvents at absolute tolerance $10^{-12}$. Leading coefficients are also tested at 90 decimal digits. Compare [Szigeti et al. on short-time graph powers](https://arxiv.org/abs/1905.03914), [Burgarth et al. on local chain identification](https://arxiv.org/abs/0810.2866) and [Poisson averaging in quantum resetting](https://arxiv.org/abs/1806.00019). The proposed combination for review is the certified full-qubit collision and finite clock recovery at a single hazard. No priority claim. Test next whether the clock can sense the same field as the carrier while preserving enough of the inversion, and how much survives without a bath or phase resource.
