# T35 · Interactions first

**P09d.3 · Microscopic question.** Let an event be a contact between named ports. The data are the participants, the ordered lists of contacts along their histories, and the readable outcomes. A change of observer must preserve which entries refer to one contact. Does that force a single law of propagation? **No.** Even reversible quantum interactions, perfect agreement about meetings and a common local decoder are insufficient in [A38](../assumptions/).

Start with a finite counterexample. [T36](echo-geometry.md) then asks which *additional* coincidences select a common cone. [T37](incidence-front.md) computes the front from a quantum Hamiltonian. The three models share tests, not an assumed continuum limit.

## 1 · Two observers can agree about unequal speeds

An abstract incidence list does not give lengths. It need not even orient the edges. Supply ordered wires and reversible gates. Their directed paths give a possible influence order. It can overestimate actual signaling when an input port is ignored or paths interfere. Any consistent relabeling of the same network preserves its recorded meetings. In particular, if two returns occur at **different** events, preserving coincidences requires respecting that difference too.

### Reversible experiment

Use a tick circuit on 73 half-cells with periodic boundary. At each cell four directed rails shift by $(2,-2,2s,-2s)$ half-cells per tick, $s=1$ or $2$. Call the rails $R_1,L_1,R_2,L_2$. Each packet has an activity bit, a payload qubit, and nine initially empty log bits. The schedule, one spatial label and launch charges are inputs.

* Two markers meet at tick 0. A stays at zero. B advances one half-cell per tick through tick 12, then returns to compare records locally at tick 24.
* At tick 4, A launches on $R_1$, B on $L_1$. Every tick 4 through 12, at A swap $L_1$ with $R_2$ and receive $L_2$ into a fresh slot. At B swap $R_1$ with $L_2$ and receive $R_2$. The ports never need an arrival prediction.
* Before the port swaps, each pair of rails at the same cell toggles both current log bits conditional on both activity bits. Apply a phase $i$ when both payload bits are one. Empty rails have zero payload. On the tested inputs no packet meets more than one other per tick. The log rule would count parity on more crowded inputs.
* Each observer decodes its returned bit by XOR over the local receive slots. Histories can be compared by XOR at reunion. Changing frame sends $(t,x)$ to $(\alpha t,x-x_{\rm marker}(t)\bmod73)$, here $\alpha=3,5$. Both maps are injective on the schedule, including when B turns. The gates and payload correlations are unchanged.

The following are exact event records in whole cell units. The meetings listed are packet–packet contacts, with turn and receive contacts reported separately.

| Second speed | Meetings $(t,x)$ | Turns at A, B | Returns to A, B | Ratio of return factors |
|---|---|---|---|---:|
| 1 | $(5,1),(9,3)$ | 6, 8 | 12, 12 | 1 |
| 2 | $(5,1),(8,4)$ | 6, 8 | 10, 8 | $5/4$ |

At $s=2$ both physical logs agree on both meetings. The time ratios measured locally from the common origin are $30/12$ and $40/20$. One observer cannot change their ratio by changing units. The paths on the ring never need a winding correction. The two encounters compose to a controlled Z on the payloads, taking $|++\rangle$ to a state with either marginal $I/2$. For independent classical basis inputs both messages are recovered exactly. The unitarity check reverses the routing including its logs, prior to retaining any external copy.

There is a single fastest **available** rail speed. Restricting the tag changes the ballistic record speed. We do not infer multiple incompatible orders of events or equate the speed of every massive excitation with the outer causal boundary. No violation of Lorentz symmetry follows from sound traveling slower than light. The test in T36 concerns the limiting fronts of specified channels.

### Cost and limitations

[interaction_events.py](../simulations/interaction_events.py) acts on the four occupied-payload basis inputs with exact permutations and powers of $i$. The forward budget is 28,970 qubit SWAPs, 3,942 controlled phases, 7,884 Toffolis and 198 CNOTs including logging and comparison. A shift exchanges opposite signs locally then across that rail offset. This counts a wire of up to four half-cells as a direct contact. There are $73\cdot4\cdot11$ rail qubits plus two 119-bit marker packages, blank reader targets and transport storage. Set one energy unit per active packet. Both launch units are supplied, internal labels degenerate, activity conserved. Control gates, the marker paths and time are scheduled. The script counts moving memory in B's frame. It does not derive the schedule, pay the work of accelerating B or model recoil. For a distinct test including recoil see [T33](mobile-clock.md).

## 2 · A shared decoder is still insufficient

The previous [P09d.3 brief](../open-problems/P09.md) also asked whether recoverable copies enforce [T34](material-reference.md)'s local agreement under *physical advances*. Here is an independent test with a static internal marker on four periodic cells, each followed by an edge. Two distinguishable excitations have positions and degenerate binary payloads. Write the classical bit at the marker by two CNOTs into preloaded blanks. The position states of the carriers are prepared independently as

$$
(|0\rangle+s_j|1\rangle)/\sqrt{1+s_j^2},
\qquad (s_A,s_B)\in\{(1,0),(0,1),(1,1),(1,-1)\}.
$$

Labels 0 and 1 denote adjacent cells. Denote their intervening edge by $e$. Each nonzero pattern uses a cell-to-edge pulse of duration $\pi/(4g_j)$ and a signed edge-to-cell transfer of duration $\pi/(2g_j)$ at hopping amplitude $g_j$. The other particle has no edge occupation during each preparation. Define $X_{ab}=|a\rangle\langle b|+|b\rangle\langle a|$ on positions and $N^j_a$ as occupancy.

$$
L=-\sum_j g_j X^j_{0e},\quad R=\sum_j g_j X^j_{e1},\quad C=N^A_e N^B_e,\qquad
F=(1-h)L,\quad G=hL+R+\lambda C.
$$

Use $0\le h\le 1$, $g_A=1,g_B=2,\lambda=3$. The uniform Hamiltonian includes $F+G$, the other translated hoppings, and rest energy 5 per particle. The contact is localized at the marker. Varying $h$ leaves that sum fixed. During the test turn on only the selected term for time $\epsilon$ in each order. Compare the occupations $P_j=N^j_1$ in fresh runs. Expanding $U_G U_F$ minus $U_F U_G$ gives

$$
\frac{\Delta\langle P_j\rangle}{\epsilon^2}
=\langle[P_j,[F,G]]\rangle+O(\epsilon^2)
=(1-h)g_j^2 s_j+O(\epsilon^2).
$$

The double commutator compares the real coherence of the two cells. The contact term vanishes here because $P_j$ commutes with both $C$ and $L$. Real generators, projectors and input give an even response. With $D=2(\|F\|+\|G\|)$ the scaled remainder is bounded by $2e^{D|\epsilon|}D^4\epsilon^2/24$ from the two adjoint series.

**Independent calibration.** Both signs have the same spatial density. Calibrate a local rotation with signed pulses, using $V=\exp(-i\pi X_{0e}/2)$. Then

$$
V\exp(-i\theta X_{e1})V^\dagger
=\exp[\theta(|1\rangle\langle0|-|0\rangle\langle1|)] .
$$

The derivative of cell 1 occupation at zero is $2s_j/(1+s_j^2)=s_j$ on these patterns. Using this calibration the projection $(-s_B,s_A)\cdot\Delta P/(\epsilon^2|s|^2)$ tends in the listed order to $0,0,3(1-h)/2,-3(1-h)/2$. A common rotation drops out of this comparison. The angle is a local mixing parameter. Identifying it with a continuum translation would require extra physics.

**Fixed local reader.** Every tested generator preserves each particle's three-position patch $0,e,1$. Copy the occupied payload into a pointer by three occupancy-controlled gates per rail. Exactly one fires in each basis component. On the patch their product acts as identity on position times the same payload-to-pointer CNOT. A sequential reader can traverse the patch and return in four incidence steps. No order flag, inverse, postselection or adaptive correction is used. Simultaneous cyclic translations may be removed by [T33's invariant lift](mobile-clock.md), which intertwines the marker-relative commands. Carrier number is conserved and signed controls are supplied. No autonomous gate compiler is assumed.

For the copied pattern, $(\Delta P_A-\Delta P_B)/\epsilon^2$ tends to $-3,-3/2,0$ for $h=0,1/2,1$ respectively. At $\epsilon=1/128$ the values are $-2.999695,-1.499857,0$. The last setting simply disables one advance. The middle setting already changes the result with both commands active. A loaded control with both particles initially uniform on $0,e,1$ gives one-particle purity $0.958604$ at $\epsilon=1/4,h=0$ versus $1$ without the contact. [order_copies.py](../simulations/order_copies.py) checks all four patterns, the reader, joint actions and these controls.

## 3 · Put the message in the spatial pattern itself

Remove the passive label. Write a **classical** sign into each rail's state $|\sigma\rangle=(|0\rangle+\sigma |1\rangle)/\sqrt2$, $\sigma=\pm1$, using the same sign-controlled pulses. On either output rail measure the projector onto $|+\rangle$ versus its complement, implemented by the inverse plus preparation and a cell test. This reader needs no order flag and the same basis suffices for both rails. It needs a coherent comparison across one edge. A single-cell occupation would not read the sign.

For fixed $h,g_j,\lambda$, let $\eta_j$ be the minimum, over binary readers of rail $j$ alone, of the worst error over both signs and both orders. Define $d_j=(1-h)g_j^2$. Then

$$
\eta_j=\tfrac14 d_j^2\epsilon^4+O(|\epsilon|^5),\qquad
\Delta\langle P_j\rangle_{\sigma}=\sigma d_j\epsilon^2+O(\epsilon^4).
$$

**Upper bound.** Through second order the joint state is a product of the two independent rail evolutions. Every second-order term involving $C$ kills the input because a single hop cannot put both particles on the edge. On rail $j$ the two products equal the evolution by the sum plus or minus $\epsilon^2[F_j,G_j]/2+O(\epsilon^3)$, with $F_j,G_j$ the hopping terms. The sum annihilates $|+\rangle$ and hence preserves its orthogonal complement. The commutator takes either sign to the other with coefficient of magnitude $d_j$. The fixed projector reader therefore has wrong amplitude of norm $d_j\epsilon^2/2+O(|\epsilon|^3)$.

**Lower bound.** Compare plus in the first order of gates with minus in the reversed order. In the product approximation their rail-$j$ overlap has magnitude $d_j\epsilon^2+O(|\epsilon|^3)$ by the same expansion. Apply a separate unitary on the *unobserved* rail of each true state to align its approximate partner to a common vector. This mathematical choice of purifications leaves the local reader statistics unchanged. Their joint overlap still has that magnitude, since each product error is $O(|\epsilon|^3)$. For any binary test the overlap is at most $2\sqrt{\eta_j}$ by inserting the two positive effects and applying Cauchy to each. This proves the matching leading cost, including for optimally adjusted one-rail decoders.

At $h=0,\epsilon=1/128$, the largest error is $1.49\times10^{-8}$ while the scaled imbalances are $-2.999695$ and $+2.998779$. The numerical check also computes the equal-prior Helstrom lower bound for this opposite-label pair from the two actual reduced matrices. After division by $\epsilon^4$ the two lower bounds are 0.25002 and 3.99938, versus 0.25006 and 3.99990 achieved. These are finite calculations with cancellation in the lower bounds. The proof is the expansion above. Three independent uses and a majority vote reduce error to at most $3\eta^2$ for per-use error bounded by $\eta$, at triple preparation cost, without changing the mean per-use occupation response.

**What is refuted.** Even asymptotically excellent decoding of a local classical spatial pattern can coexist with a nonzero second-order separation. This result concerns short patterns. At spacing $a$, scale energies by $1/a$ and duration to $a\epsilon$. The dimensionless imbalance persists on a shrinking patch at increasing peak energy. Resolving an order-$\epsilon^2$ difference by independent occupation shots at fixed signal-to-noise can require $O(\epsilon^{-4})$ trials. This does not settle a fixed-energy smooth-field variant. Agreement about the actual contacts, equality of two *different* protocols and redundancy of a common spatial shift are three different requirements.

**Context.** [Westman and Sonego](https://arxiv.org/abs/0708.1825) formulate events using field coincidences. [Madarász, Székely and Stannett](https://arxiv.org/abs/1702.08519) distinguish formal versions of relativity. [D'Ariano and Tosini](https://arxiv.org/abs/1109.0118) construct digital frames on homogeneous causal networks. [Carballo-Rubio et al.](https://arxiv.org/abs/2005.08533) distinguish piecewise causal paths in multimetric theories. Multiple carriers, relational events and the distinction between covariance and a relativity principle have ample precedent. The contribution here is a pair of reproducible controls tied to the next echo tests.
