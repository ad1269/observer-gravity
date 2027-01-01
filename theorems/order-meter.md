# T92 · A stopped two-order test with paid changes of the same marks

**R1n × R3n × P09d.16 under [A95](../assumptions/).** The [T91](relational-faces.md) graph and circle can be tested by physical changes in either order. With commuting microscopic changes and no intermediate record the order is completely invisible. Add one reversible comparison to the starting energy sector. The successful paths can now display a phase. We give a sharp limit on this effect, including imperfect microscopic commutation.

## 1 · Reference, work and clock sectors

Use the four-register ring of T91. Select two named registers and two distinct marks on each. Call their change bits $A,B$. All other marks are spectators. Use the same calibrated energy code in both routes. Each paired register costs $(K-1)\epsilon$ in bare energy. A transition changes the pointer energy and compensates it exactly with the partner. At the end both branches have the new marks and the same reserves. A lone pointer, without that partner, would leave a recoil record if its work depended on the order.

For each of the six spins let $q=0,1$ denote its local energy index at the **current** marks, with energy $d(q-1/2)$. Give it a battery with three energy levels $d r$, $r=0,1,2$, initially 1. In the sector with starting index $q_0$, $r=1+q_0-q$ always exists. Both $q_0=0,1$ sectors are complete two-dimensional spaces, distinguished by $q+r$. Extend operations trivially on incomplete sectors. Total spin plus battery energy is 4.34, 4.60 or 4.86 in the three source preparations. These include interaction energy. The two routes in each trial belong to the same energy sector.

Let $V_h$ be the tensor product of the matrices with columns $u,\tilde u$ at the marks $h$. The change $h\to h'$ acts in battery-paired indices by
$$
B_{h'h}=V_{h'}^\dagger V_h .
$$
Thus each matrix element from $q$ to $q'$ shifts each battery by $q-q'$ in its own units. These are energy-preserving unitaries between the full two-level sectors. With no extra meters they telescope on the entire spin space. Both routes across a square agree identically. The battery tags can be entangled with the changed spins. Discarding them partway would change the protocol.

**One change of assumption.** Supply a degenerate flag that XORs whether any battery differs from 1 after the first change. A separate final flag does the same after the second change. Neither is measured in transit. Keep all failures. Clear flags at the end amount to the projection onto the initial *indices* in each of the two new frames. In particular the successful amplitudes are products of overlaps, even for a prepared upper level. The no-intermediate-check control omits only the first XOR.

**Progress is a function of the two registers.** The three sectors are 00, exactly one change, and 11. An order bit in $|+\rangle$ routes the first change to A or B, then the remaining one. In the middle sector each route carries its corresponding marks. The order bit has a common destination where it is rotated into a plus/minus record. A static offset or a quarter-turn in one arm lets the same device test the other quadrature. The apparatus supplies the orientation of this comparison, a ready boundary, coherent control and an energy syndrome check. It can address both registers. This is no demonstration of strictly local communication between distant unknown sites. No additional continuously running clock is used.

Let $F,G$ be the resulting forward blocks, including flags and the terminal Hadamard. In the legal sector use the fixed constraint
$$
Q=J\left[I-\frac1{\sqrt2}
\begin{pmatrix}0&F^\dagger&0\\F&0&G^\dagger\\0&G&0\end{pmatrix}\right].
$$
It commutes with the bare energy including batteries. The total Hamiltonian is that energy plus $Q$ on this sector. The complete register spaces outside the legal sector can be decoupled. Rephase the sector frames by $I,F,GF$. The remaining three-site matrix has eigenvalues $0,J,2J$. For ready vector $\xi$ the stationary state is
$$
\frac12\left(\xi,\sqrt2 F\xi,GF\xi\right).
$$
It has stop probability $1/4$ and a conditional result $GF\xi$. The two physical clocks indicate which changes have been made. The superposition does not impose an observed order. Except when estimating costs below, no external time appears. The state can be constructed separately in each ready-mark sector. The T91 unqueried state and this instrumented state are different preparations of the same registers.

**Independent release check.** Prepare just $(\xi,0,0)$, with mean constraint energy $J$ above the stationary value. With $\hbar=1$, inspection at time $t$ finds the stop with probability $\sin^4(Jt/2)$ and the same conditional result. A window $|Jt-\pi|\le.1$ costs at most .004990 additional miss probability. Arrival later unwrites the record. This release check assumes an inspection time. The stationary and release yields cannot be interchanged. Neither derivation explains an irreversible arrow. Reset, preparation and the engineering of the controlled blocks remain separate resources.

**Stronger failure of time identification.** Can *all* stationary comparisons in this device fix the succession law at least up to a common redefinition of time? No. In the sector frames take $x=(1,-1/\sqrt2,0)$ and $y=(0,-1/\sqrt2,1)$. Replace the constraint by $u xx^T+v yy^T$ with $u,v>0$ and $u+v=2$. Restore the same gates. Every stationary vector in the kernel is unchanged, as are the records, charge bookkeeping and trace per internal component. The original is $u=v=1$. Release the same ready vector. Squaring the first two nonzero terms of the matrix exponential gives
$$
 P_{\rm middle}=u^2 t^2/2+O(t^4),\qquad
 P_{\rm stop}=u^2v^2 t^4/16+O(t^6),\qquad
 \lim_{t\to0}\frac{P_{\rm stop}}{P_{\rm middle}^2}=\frac{v^2}{4u^2}.
$$
The last number eliminates the time coordinate altogether. It is $1/4$ for equal costs, $1/36$ for $(1.5,.5)$ and $9/4$ for the reverse. No common change of time parameter can align these probability curves near the ready state. The released state's energy above the stationary sector is $u$, so a separate energy measurement could discriminate these laws. This ambiguity concerns the state and its internal records, given no independent dynamical data.

## 2 · What the signs detect

Let $a,b$ be the two success amplitudes. At a stop the plus and minus probabilities are $|a\pm b|^2/4$, and the remaining probability is $1-(|a|^2+|b|^2)/2$. Here $|a|=|b|$. Each bond touched by just one change contributes identically on both paths. For an edge from A to B, a head sign flip and a tail change by $\delta$ give
$$
a/b=\frac{\cos(\delta/2)+i s b_e\sin(\delta/2)}
           {\cos(\delta/2)-i s b_e\sin(\delta/2)} .
$$
The same relation holds for the triplet in T91. This is precisely the passive ratio in T91. The reversed orientation conjugates it. If the head does not change sign, or if the registers have no common bond, the ratio is one. A blank with intermediate check disabled removes the projection phase. To divide out a common device phase use both quadratures and the same blank orientation. Uncontrolled phase drift, losses or a zero blank prevent that inference. Access to the quadrature reference matters for the sign of the phase.

In a six-mark control choose regular marks, alternating signs and start at all zero. Move each selected register one mark. Probabilities below include all post-stop rejects.

| Changes | Plus | Minus | Reject | Phase in radians |
|---|---:|---:|---:|---:|
| 2 then 0 versus reverse | .094110 | .011293 | .894597 | .666946 |
| Opposite orientation | .094110 | .011293 | .894597 | −.666946 |
| Registers 2 and 3 | .313273 | 0 | .686727 | 0 |
| First row without intermediate check | .075024 | 0 | .924976 | 0 |
| First row with extra .37 phase | .079519 | .025885 | .894597 | 1.036946 |
| Half-turn on 2, single mark on 0 | 0 | .008297 | .991703 | $\pi$ |

Thus the first row has minus probability .002823 per stationary sample, with another .75 not stopped. All three ways of storing the excitation give identical statistics. The sampled physical quantity is a relative phase acquired by retaining an energy sector. No timestamp had to be written into the accepted branch. Recording the order in an unreturned auxiliary system would instead spoil the interference.

## 3 · A sharp cost of producing phase by projection

Take arbitrary four selected unit vectors $u_j$, one at each corner in cyclic order. Microscopic links $L_j$ are unitaries to the next corner. Let
$$
 z_j=\langle u_{j+1},L_j u_j\rangle,\quad
 s_j=|z_j|>0,\quad \Phi=\arg\prod_j z_j,\qquad
 \|L_3L_2L_1L_0-I\|\le 2\sin(\alpha/2),\quad 0\le\alpha\le\pi.
$$
The last bound concerns the **unfiltered** operations on all inputs. It is zero for the paired changes above. Completeness of a blank on one preparation cannot establish an operator norm bound.

**Claim.** With $\bar s=\sum s_j/4$,
$$
\bar s\le S_*=\min\left(1,\frac{\cos((\pi-\alpha)/4)}
                              {\cos((\pi-|\Phi|)/4)}\right).
$$
Rephase the four vectors to distribute $\Phi$ equally. Let $U$ shift the direct sum of corners using $L_j$, and $v$ be the equal superposition of the rephased vectors. Then $\langle v,Uv\rangle=\bar s e^{i\Phi/4}$. The four blocks of $U^4$ are unitarily equivalent to the microscopic product, so the spectrum of $U$ lies on arcs of halfwidth $\alpha/4$ about the fourth roots of unity. Its support function in direction $\operatorname{sgn}(\Phi)\pi/4$ (either at zero) gives the result. For $|\Phi|\ge\alpha$ take $u_j=(\sqrt{1-p},(-i)^j\sqrt p)$ and $L_j=\operatorname{diag}(e^{i\alpha/4},e^{-i\alpha/4})$. The common overlap $(1-p)e^{i\alpha/4}+ip e^{-i\alpha/4}$ saturates the bound for $0\le p\le1/2$ or its complex conjugate. Below the allowance take purely scalar links.

Consequently $|ab|\le S_*^4$ by the arithmetic-geometric mean inequality. With commuting changes a projected phase of $\pi$ costs at least 50% leakage on some edge. If the corners are simple **ground** states with gap at least $\Delta$ and hopping $J_h$ in the [T90](storage-probe.md) energy test, retaining the smaller eigenvalue in that proof gives
$$
\overline{E_{\min}+J_h}\ \ge\
\frac{\Delta+2J_h-\sqrt{\Delta^2+4J_h^2+4\Delta J_h S_*}}2 .
$$
The function of $s$ is convex decreasing. Equality is possible with the qubit construction and penalties $\Delta(I-|u_j\rangle\langle u_j|)$. This energetic corollary does not apply to the one-excitation preparation without separate penalties. Scalar phases alone can pass every single-edge test. A link acting only on discarded excited levels is likewise invisible on perfectly transported ground rays.

**Checks.** Run **python3 check.py order_meter**. [Code](../simulations/order_meter.py) propagates all 1,536 amplitudes (three progress sectors, two orders, four flag states, 64 spin and battery indices) in each tested energy shell. It checks stationary residuals, the entire stop distribution at five times, opposite orders, failed flags, all five nontrivial tail offsets and two head changes. It also checks the passive two-register prediction against two independently computed terminal quadratures at ten settings, then verifies the bound on 51 saturating examples. [Lean](../formal-proofs/ObserverGravity/Relations.lean) covers discrete recoil and sign algebra only.

**Prior work.** Stationary clocks and branching unitary programs have precedent in [spacetime circuits](https://arxiv.org/abs/1311.6101), [Page–Wootters switches](https://arxiv.org/abs/2105.02304) and [unitary-labeled graphs](https://arxiv.org/abs/1609.08571). Projection phases are familiar from [measurement-induced geometric phases](https://pmc.ncbi.nlm.nih.gov/articles/PMC7084105/). The flat fourth-order product bound is closely related to the known [Bargmann invariant region](https://arxiv.org/abs/2506.17132). The nonzero microscopic allowance, gap price and cross-check with T91 are the specific results proposed here. A phase on a graph of choices is not spacetime curvature.
