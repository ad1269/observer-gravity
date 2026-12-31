# T46 · A lag reveals a false spatial shift

**R3b test.** Can the clocks of [T45](relational-echo.md) themselves generate a spatial displacement? Under [A49](../assumptions/) use the same blank memory, messages and legal clocks. First ask for a measurable response linearly independent of a uniform clock pulse. Then require that the proposed shift commute with a uniform lapse on the tested records, the necessary reverse test of [T29](mixed-shift.md). The first test succeeds. The second eliminates the entire constant edge-weight ansatz. No spacetime algebra is assumed to hold.

## 1 · Exact obstruction on arbitrary contacts

Work in a consistent history block. Write $|h\rangle$ for the **whole** cut ket, including its transported data. Here $Q_i$ is the color-$i$ Laplacian from T45, $H=\sum_iQ_i$ and

$$
C_W=\tfrac12\sum_{i,j} W_{ij}[Q_i,Q_j],\qquad W_{ij}=-W_{ji}
$$

with real coefficients supported on edges. The Hermitian pulse generator is $iC_W$. Use $F=(k,\ldots,k)$, $1\le k<L$. For any neighboring pair take $U_j=F-e_j$, $V_{ij}=F+e_i+e_j$. Then

$$
\boxed{\langle V_{ij}|[C_W,H]|U_j\rangle=W_{ij}.}
$$

**Proof.** The target gains three increments in three factors. Diagonal terms, lowerings and changes elsewhere are impossible. Only $W_{ij}[[Q_i,Q_j],Q_j]$ contributes. Its three chronological lists are $jji,jij,ijj$ with weights $1,-2,1$. The first two are legal. The third tries to raise $i$ when $j$ is lagging. Each allowed product has three minus signs. Every other neighbor stays at $k$, so the same argument works on every graph. This proves the formula for real weights.

Set $i=B$ at a first arrival of index $k$. Both the initial and final data are physically possible. The target contains the B stamp, the input does not. The squared norm after projecting onto receipt is at least $|W_{ij}|^2$, because distinct final cuts are orthogonal. Summing over $j$ for a given receiver bounds leakage below by its row sum of squares. Vanishing on all such tests forces that row to vanish. Allowing an appropriate sender and $k$ at each port eliminates every edge. The observable can simply be the stamp probability after a small commutator loop. The coefficient above is a signed amplitude, and its square contributes at fourth order in the two-pulse loop scale. Implementing $iC_W$ as an additional small loop has a separate action cost.

This exact test uses a fixed finite lattice, resolves individual lags and demands strong vanishing on prepared histories. It does not exclude weak closure on a physical subspace, coarse averaging, clock-dependent coefficients, extra matter generators or a scaling limit. All $Q_i$ annihilate the stationary history itself.

## 2 · Why inspecting just synchronized states would mislead

Orient a cycle of $n\ge5$ sites, choose $B=0$, $A=k$, $2\le k<n/2$, $L=10$ in the tests. Supply this orientation externally. Let $C_j=[Q_j,Q_{j+1}]$, $C=\sum_j C_j$, $U=U_1$. At the first B arrival, $\Pi$ tests its written X stamp ($h_0>k$). A direct signed calculation gives the following squared norms on the enumerated cycles.

| State | $\Pi H$ | $\Pi C$ | $\Pi[C,H]$ |
|---|---:|---:|---:|
| F | 1 | 0 | 0 |
| U | 0 | 1 | 1 |

Thus two probes separate the uniform time pulse and the candidate shift, already in the leading probabilities for short pulses. Flat states hide the uniform reverse defect. For the two mixed tests on $F$, put $b=F+e_0$. The output kets are

$$
\Pi[C,Q_1]|F\rangle=-|b\rangle-|b+e_1\rangle,\qquad
\Pi[C_0,H]|F\rangle=-4|b\rangle-|b+e_2\rangle .
$$

The local reverse test gives 17 in squared norm where scalar-lapse transport would require zero. The forward test gives 2, which alone does not establish its desired derivative law. Projections are applied only **after** all products. These are externally controlled tests on conditioned states, separate from the unscheduled closed evolution in T45.

## 3 · What can move at fixed readings?

The same controlled change of basis flattens every $Q_i$ at once. Thus for any polynomial $P$ in these operators the cut block has the form

$$
\langle h'|P|h\rangle=p_{h'h} W_{h'}W_h^\dagger
$$

on the data, where $p_{h'h}$ is a scalar. This extends to finite sequences of their exponentials. At identical full clock vectors, no independent rearrangement of the payload is possible. At different cuts there can be real communication. This explains how the lag signal and the absence of independent fixed-cut transport coexist. Holding only a subset of clocks fixed gives a different problem.

**Change one assumption.** Allow a path-dependent action on an extra pair of qubits. On the two-clock diamond $00\to10,01\to11$ use identity on three edges and SWAP on $10\to11$. The order now moves a basis marker at the same endpoint. But a zero-energy history of the sum of positive edge differences requires equality along every edge. The initial state must be fixed by SWAP. The kernel drops from dimension four to three, losing the antisymmetric state. Generally the ready subspace admitting exact histories is the joint fixed subspace of the products around all loops based there, by propagation along a spanning tree. A loop that preserves every state in that subspace pointwise cannot implement a nontrivial action on it. This motivates giving the carrier a separate physical degree of freedom and specifying which records must agree.

**Evidence.** [Exact integer and symbolic script](../simulations/record_brackets.py), **python check.py record_brackets**. All 12 choices for $5\le n\le10$ with the stated $k$, plus exact rank on the 16-dimensional diamond. [Lean](../formal-proofs/ObserverGravity/RecordLag.lean) checks the two-site window, signed products, full reverse entry and integer scaling. The three-step support reduction, all-graph extension and data argument are analytic. Unitary-labeled graph Laplacians are established machinery, see [Bausch, Cubitt and Ozols](https://arxiv.org/abs/1605.01718). The one-lag matrix element is the specific diagnostic here. No priority claim.
