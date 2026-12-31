# T45 · Two local memories measure the same distance

**Question and answer.** Under [A48](../assumptions/), for every finite connected undirected simple contact graph, distinct observers A and B and pair of private bits, can one fixed interaction accumulate verifiable receipts without a gate sequencer? Yes, with a prepared boundary and finite local clocks. At every completed reading both recover the two bits and the shortest contact distance, irrespective of the order of local updates. This is a construction with supplied contacts, a shared logical step and no background spatial chart. It does not derive succession from an equilibrium state.

**Falsifiers.** Different records at the same clock configuration, a premature first receipt, dependence on a display origin, or a completed branch with a wrong private bit. A stronger demand of inevitable, permanent completion under closed evolution fails by finite unitary recurrence. The model changes the resources from [T44b](delayed-records.md) by supplying ready memory and actual propagation.

## 1 · A reversible messenger

Write $n$ for the number of sites, $d$ for the shortest path length between A and B, and $L\ge 3d+3$ for the counter limit. The choice $L=3n$ suffices without knowing $d$. Define a sequence first to specify what each local record should contain. No global simultaneous gate will be needed. There are ten lanes, two $X^u$, four $Y^{uv}$ and four $Z^{uv}$, with $u,v$ binary. At index 0 only the lane for A's private bit has a pulse at A. All past values at $-1$ vanish. The private bits are retained. For each lane $w$ use

$$
w_i(s+1)=w_i(s-1)\ \mathrm{XOR}\
\left(b_i(s)\ \mathrm{OR}\ \bigvee_{j\sim i}w_j(s)\right).
$$

The only drives are $b_B^{Y^{uv}}=X_B^u [v=v_B]$ and $b_A^{Z^{uv}}=Y_A^{uv}$. This sends, replies and acknowledges. The map on two slices is invertible because the new value XOR the same control recovers the overwritten bit. The basis permutation extends linearly to a quantum gate. A superposition of inputs can entangle the tapes. The receipts distinguish the declared basis labels and do not clone unknown quantum states.

**First arrivals.** At a site at distance $r$ from a launch, no predecessor can arrive before $r-1$, and some predecessor arrives then. On this front the old value vanishes. Induction on layers proves arrival at $r$ and rules out every earlier hit. Each relay adds one local step. Absent labels stay zero. Thus

| Event | A sends X | B receives X | A receives Y | B receives Z |
|---|---:|---:|---:|---:|
| First local index | 0 | $d$ | $2d+1$ | $3d+2$ |

A records its X and Y lanes, B its X and Z lanes. The receivers read the joint $(u,v)$ label on the last two fronts. With arbitrary constant display offsets, the two purely local estimates are

$$
d_A=(s_Y-s_{\rm send}-1)/2,\qquad d_B=(s_Z-s_X-2)/2.
$$

Both equal $d$. At $d=2$ the readings are 0, 2, 5, 8. B has evidence A received its reply. This finite acknowledgment chain does not establish infinite common knowledge. Route tables and synchronized display origins are unnecessary. Reciprocity, a common logical transmission rule and calibrated relay delays are essential. Unknown waiting times can imitate extra hops. The metric laws follow from reversal and concatenation of paths. Repeating the experiment with fresh tapes for all named pairs recovers the graph via $d=1$.

**Failed simpler rule.** Replace the control by the sum of incoming values plus drive, subtract the previous value and reduce modulo $M$. The leading values are $p,p^2,p^3$ modulo $M$, with $p$ the number of shortest routes. The layer induction now sums over predecessors, and path reversal preserves $p$. On the four-cycle opposite sites never communicate by this rule at $M=2$, since the intermediate signals are identical. A sufficient repair is $M>p^3$, for example $2^{3n}$ since each shortest path is ordered by distance and determined by its vertex set. The Boolean rule instead changes the combining gate, retaining one bit per lane.

## 2 · Remove the sequencer

A cut $h$ is the vector of local counter values in $[0,L]$, with $|h_i-h_j|\le1$ for each contact. The ready cut is zero. **This bound supplies synchronization.** At $h_i=s<L$ permit a raise when every neighbor is at $s$ or $s+1$. Read the current slice of the former and the previous slice of the latter. XOR the local observation at $s$ into tape slot $s$, advance the two local slices as above and increment the counter. The inverse uses the same neighbor data and uncomputes the slot. These are reversible maps between the two cut sectors, including on nonblank work bits.

For an explicit on-board decoder let $D$ of the written prefix be zero until both first hits exist, then encode a valid bit, the two-bit label and the estimated distance. Extend it arbitrarily on malformed inputs. XOR $D(\text{old})\oplus D(\text{new})$ into the local answer on each raise. This telescopes, including on an inverse. A reversible local tape scan suffices. This operation need not be cheap.

**Order independence.** A legal cut is reachable by raising to its requested heights layer by layer. For any initial data the recurrence fixes the two slices at each height and the XOR contributions to every written slot. The neighbor read rule gives exactly these values by induction. Consequently transport from zero defines a single unitary $W_h$ on the data, and each allowed update satisfies $S_{i,h}=W_{h+e_i}W_h^\dagger$. This identity also telescopes on arbitrary backtracking. Every maximal forward path ends after $nL$ raises because a site of minimum height is enabled unless all are finished. In a legal cut $h_B\ge3d+3$ already implies $h_A\ge h_B-d\ge2d+3$. The final B receipt certifies both tapes. Backtracking can erase it.

**Costs.** The Boolean scheme uses $20n$ slice bits, $12L$ tape bits, two input bits and $n\lceil\log_2(L+1)\rceil$ counter bits, plus two optional answers of $3+\lceil\log_2(L+1)\rceil$ bits each. Count a second set of counters if batteries are used. There are multi-controlled gates on each contact star and local tape, with no bounded two-body compilation assumed. A sequential reversible decoder can compute first hits by recomputing predicates on prefixes, trading extra scans for scratch. No erasure or reset is included. The script checks prefixes by classical decoding. The gate extension is analytic.

## 3 · Three meanings of a history

On legal cuts set $\hbar=1$, choose fixed positive energies $J_i$ and write

$$
T_i=\sum_{h:\,i\text{ enabled}}|h+e_i\rangle\langle h|\otimes S_{i,h},
\quad Q_i=T_i^\dagger T_i+T_iT_i^\dagger-T_i-T_i^\dagger,
\qquad H=\sum_i J_i Q_i.
$$

The apparently global sum in $T_i$ implements a star-local conditional increment. Each $Q_i$ is a sum of positive edge differences of norm at most 4 in aggregate, since each cut has at most two incident edges of color $i$. Conjugating by $\sum_h |h\rangle\langle h|\otimes W_h$ (adjoint on the left) gives the weighted cut Laplacian $K$ times the data identity. The legal sector is invariant. No claim about uniqueness among all unprepared states is needed.

1. **Stationary constraint.** For $C$ legal cuts, $C^{-1/2}\sum_h |h\rangle W_h|\chi\rangle$ is in every kernel. Connectivity gives all the kernel vectors this way. Readings at joint cuts exhibit the history without any external time. In a uniform cut the completion probability is at least $1-(3d+3)/(L-\mathrm{diam}(G)+1)$ for $L\ge\mathrm{diam}(G)$. Indeed partition by the shape obtained by subtracting the minimum. Each shape spans at most the diameter and admits at least that denominator many shifts. At most $3d+3$ shifts fail. Padding improves this **static** fraction.
2. **Closed dynamics.** Prepare the zero cut and ready data. The single fixed Hamiltonian generates amplitudes $(e^{-itK})_{h0}$ multiplying the correct records. There is no prescribed order of gates or measurement schedule. Every completed component is correct. Completion has positive probability at sufficiently small positive $t$ by the shortest-path argument below applied to the first completed cut. It need not persist or have high probability. This version still has a continuous evolution parameter. On the legal sector the engineered Gibbs reference $\rho_\beta=e^{-\beta H}/Z$ satisfies $\rho_\beta^{is}=Z^{-is}e^{-i\beta s H}$. This implements the calibrated modular action on a prepared probe. The reference itself is stationary as in [T38](modular-clock.md). Constructing the state from $H$ leaves its physical selection open.
3. **Open comparison.** Take Lindblad jumps $\sqrt{J_i}T_i$ and $\sqrt{J_i}T_i^\dagger$ alone. From the ready cut the probabilities are exactly $e^{-tK}\delta_0$ since each partial shift maps a basis cut to at most one other cut and its loss operator is diagonal. The connected symmetric chain converges to uniform. This costs an environment and still permits reversal. We have no derived arrow of time.

The closed interaction energy is zero in the stationary kernel and $\sum_iJ_i$ in the ready state in expectation, conserved thereafter. Optionally pair each counter with a local battery $b_i=L-h_i$, with equal level spacing $\epsilon_i$ for clock and battery. Raise by exchanging one excitation. Each bare $\epsilon_i(h_i+b_i)$ commutes with the interaction. The ready battery cost is $\sum_i\epsilon_i L$. Degenerate tapes and the constant bare energy on this subspace explain why this bookkeeping supplies no forward bias.

## 4 · The earliest response counts an entire cone

A second geometric statistic appears before conditioning on the clock. Ask for a local height at B of at least $k\le L$. For the first X stamp take $k=d+1$. For both finished records take $k=3d+3$. Define

$$
c_j=(k-d(j,B))_+,\qquad
D(k)=\sum_j c_j=\sum_{r=0}^{k-1}|\mathrm{Ball}_B(r)|.
$$

The neighbor bound forces $h\ge c$ componentwise and $c$ itself is legal. Every term in $K^a$ reaching that event needs $a\ge D$. At equality the only final cut is $c$ and all steps are raises. If $M_c$ counts the legal orders, their signs and weights agree. Since $K$ is real, the probability is even in $t$. Thus

$$
\Pr_t(h_B\ge k)=
\left(\frac{M_c}{D!}\right)^2\prod_j J_j^{2c_j}\, t^{2D}
+O(t^{2D+2}).
$$

On the three-site line A–middle–B with $k=3$, $c=(1,2,3)$, $D=6$ and $M_c=14$. At unit rates the coefficient is $(14/720)^2$. Continuous dynamics has a tiny early tail. Logical first arrival is sharp. The difference $D(k+1)-D(k)$ counts a metric ball. This is an external small-time diagnostic requiring repeated preparation and a time standard, unavailable from one tape. It measures the clock constraint as well as propagation.

## 5 · Does energy determine the response?

A conserved label at the middle can add a bare energy $E>0$ without changing any gate. In this case every record probability is unchanged. Now allow the label to control the two endpoint rates, which is still star-local. The Hamiltonian is block diagonal in the label, with the same positive bare $E$ on all loaded blocks. Include the interaction in the energy comparison. The following results concern initial energy distributions and subsequent probabilities in the closed model.

* Compare $(J_A,J_{\rm middle},J_B)=(1/2,1,2)$ and $(2,1,1/2)$. Reflection in the **cut representation** preserves the ready vector and interchanges the two Laplacians. The total energy distributions therefore coincide, including the interaction. The first-stamp coefficients relative to unit rates are $16$ and $1/16$. The source and receiver remain fixed. The gated profiles carry directional information.
* Also match every individual term's initial energy distribution. Use a uniformly random, conserved three-valued register at the middle and two flavors. For one flavor select the endpoint pairs $(a,b),(b,c),(c,a)$ with $(a,b,c)=(3,6,12)/8$. For the other reverse each pair. The center rate stays one. Reflection gives the total-energy equality for each register value. Each endpoint separately sees the same rate multiset in the two mixtures. Thus each local term has the same spectral distribution on the ready state, with the common bare cost assigned to the center. Yet the relative coefficients are

$$
\frac{a^2b^6+b^2c^6+c^2a^6}{3}=\frac{2250423}{1048576}>1,
\qquad
\frac{b^2a^6+c^2b^6+a^2c^6}{3}=\frac{2801547}{4194304}<1.
$$

The joint oriented correlations differ. This control costs a static label, a prepared mixture and conditional kinetic couplings. It excludes determination by these energy statistics alone. It does not match a complete stress tensor or implement general relativity. **All these examples leave the inferred hop distance unchanged.** A change of transition probability at fixed external parameter need not be a change of internal geometry.

## 6 · Reproduction, limits and antecedents

Run **python check.py relational_echo**. [Script](../simulations/relational_echo.py). Both rules pass 7,521 unordered pairs on all 771 connected labeled graphs with 2–5 sites, at one payload. The square cancellation and disabled relay are negative controls. For three- and four-site lines all four payloads agree on every incoming edge at every cut. Matrix calculations use the exact isometry above and double precision with absolute tolerance $3\cdot10^{-10}$ for identities. The trit ratios are rational. No sampling.

| Sites | L | Cuts | Edges | Uniform fraction complete | Closed at 30 | Open at 30 |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 18 | 161 | 284 | 85/161 | 0.331807 | 0.013300 |
| 4 | 24 | 635 | 1408 | 331/635 | 0.199729 | 0.000100 |

Rates one, time in inverse rate units, rounded to six decimal places. The modular check uses $\beta=0.7$ at $t=3$. [Lean](../formal-proofs/ObserverGravity/RelationalEcho.lean) proves slice inversion, both scalar wavefront recurrences, three relays including launch, and decoding given distance or predecessor-count certificates. Constructing certificates by shortest paths, word-channel bookkeeping, the cut Hamiltonian, probabilities and energy arguments are outside Lean.

Related work includes [Gács on update-independent histories](https://arxiv.org/abs/cs/0101026), [Breuckmann and Terhal on local clock Hamiltonians](https://arxiv.org/abs/1311.6101), [Baumann et al. on multiple clocks](https://arxiv.org/abs/2105.02304) and [Bausch, Cubitt and Ozols on unitary edge labels](https://arxiv.org/abs/1605.01718). The ingredients and the echo principle have precedents. The test here combines a particular finite receipt protocol, the cone coefficient and the matched-energy controls. No priority claim. See [T46](record-brackets.md) for the displacement test and [T47](record-dimension.md) for what local history can identify.
