# T91 · Recover the contact graph and the clock faces from the same state

**R1n × R3n × P09d.16 under [A94](../assumptions/).** Can observers with unordered, individually scrambled readouts recover both who interacts and which markings are consecutive? In one finite quantum family the answer is yes, up to specified ambiguities. Ordinary simultaneous pointer readings carry **zero** information about either answer. A coherence conditioned on another pointer suffices. No externally indexed sequence of states is used.

This is one model in four tests. [T92](order-meter.md) implements a two-order measurement using these counters, [T93](hidden-stress.md) gives the bonds a quantum response and [T94](split-rigidity.md) tests the kinetic law. The distinction between passive and active observation is essential. None derives a flow of time from a vector without an observable algebra.

## 1 · Primitive relations and a forced circle

Give each named register $i$ a finite set of distinguishable marks, initially unordered. A mark $x$ stands for a joint pointer and its complementary reserve. For example assign a scrambled integer energy $\epsilon l_i(x)$ to the pointer, $l_i$ a permutation of $0,\ldots,K-1$, and $\epsilon(K-1-l_i(x))$ to its partner. Coherence within this code requires access to both. Choose a hidden simple graph. Each mediator spin has one additive coupling to each of two registers. For fixed marks $x,y$ take a traceless two-level Hamiltonian proportional to
$$
-(h+A_x+B_y)\cdot\sigma .
$$
Assume its nonzero gap is constant for all pairs, and both ends vary. The mixed difference of four squared lengths gives
$$
(A_x-A_{x'})\cdot(B_y-B_{y'})=0.
$$
If one end has at least three distinct responses, it cannot lie on a line since a line meets a fixed sphere in at most two points. Its variation space must therefore be two-dimensional and the other one-dimensional. Absorb the constant offsets into the two orthogonal subspaces. Each component has constant length separately. Consequently the first response set is on a circle and the other takes two opposite values. This is a conclusion about qubit couplings. Higher internal dimension or a genuine joint term changes it.

Orient this edge from the circular end $i$ to the binary end $j$. In suitable axes its Hamiltonian is
$$
H_e(x,y)=-\frac12\sum_\nu d_{e\nu}
 \left[a_e(\cos\theta_e(x)X_\nu+\sin\theta_e(x)Y_\nu)
             + b_e s_e(y) Z_\nu\right],
\qquad a_e^2+b_e^2=1,\quad 0<b_e<1.
$$
Here $s_e=\pm1$, $d_{e\nu}>0$ is the gap. Take one spin per contact except for a tested source where we also allow three with the same axis and different gaps. The interaction Hamiltonian is the sum over bonds. The contact pattern is a relationship in the microscopic model. A spatial metric, a common clock period and a temporal order of updates are absent. The observer receives neither the graph nor the spin axes. The theorem identifies the graph in this specified class. An unknown factorization or unrestricted hidden interactions would defeat the inference.

## 2 · One stationary quantum state

Write $u(x,y)=(\sqrt{(1+b s)/2},e^{i\theta(x)}\sqrt{(1-b s)/2})^T$ for the lower eigenvector and $\tilde u=(-\overline{u_2},\overline{u_1})^T$ for the upper. Let $v_e$ be $u$ on an ordinary edge. On a three-spin source choose two lower states and one upper state, in a fixed order. Use
$$
|\Psi\rangle=K^{-n/2}\sum_h |h\rangle_{\rm paired}
          \bigotimes_{e=(i,j)} v_e(h_i,h_j).
$$
All terms have the same energy, including the paired registers. This is an eigenstate, generally in a large degenerate space. Its amplitudes, coherence and phase convention are a preparation assumption. The uniform distribution on all strings shows that no rule of simultaneous ticking, common pulse or neighboring clock tolerance was imposed. Dephasing the paired registers destroys the following passive inference.

**Gauge budget.** Allow arbitrary independent rephasing of the marks on each register. Allow arbitrary changes of basis on an unobserved spin applied consistently. An arbitrary phase function of the *joint* configuration is additional physical data. For example a controlled sign between two otherwise unrelated registers can generate conditional coherences with no mediator between them. Stationarity alone allows it. T92 provides a separate active test of the implemented updates.

## 3 · Decode the unordered relationships

Assume each tail has at least five distinct angular markings per outgoing edge (we take all $K$ distinct), and that both head signs occur. Use only two-register reductions. Measure
$$
C_{i|j}(x,x';y)=K^2\langle x,y|\rho_{ij}|x',y\rangle
$$
by reading $j$ and two quadratures of the $x,x'$ transition at $i$. Each quadrature is a Hermitian two-mark interference measurement with the other outcomes retained. Its implementation can require work against the coupled spins. This passive measurement model grants tomography. T92 accounts for energy and recoil for a second measurement.

On changing one mark, the overlap of an incident spin at its binary end is either 1 or $a_e$, independent of the other mark. At its circular end, with $\delta=\theta(x')-\theta(x)$, it is
$$
z_s=e^{-i\delta/2}[\cos(\delta/2)+i s b\sin(\delta/2)].
$$
The triplet replaces $z$ by $z|z|^2$. Unchanged bonds contribute one. Summing out all other marks therefore multiplies the selected overlap by a common factor independent of $y$, since distinct incident bonds have distinct other endpoints. Measured dependence on $y$ occurs **exactly for an outgoing contact**. For a nonantipodal, distinct pair, each averaged outgoing factor is nonzero because its rotated real part is nonzero. Thus averaging cannot hide all such tests. The two classes of $y$ give the head partition.

Choose either class as positive. Dividing the conditional coherences cancels both the common factor and any local phase conventions. With a choice of reflection of the face,
$$
 R_{xx'}=\frac{C_+}{C_-}=
 \frac{\cos(\delta/2)+ib\sin(\delta/2)}{\cos(\delta/2)-ib\sin(\delta/2)} .
$$
Antipodal pairs give $R=-1$. If another outgoing factor suppresses both coherences exactly, the pair must be antipodal under these promises. One may instead reconstruct its displacement through an intermediate mark.

**Three-mark calibration.** Select any triangle of distinct marks with no antipodal pair, possible for $K\ge5$. Define signed $w_{ij}=\tan(\arg R_{ij}/2)$. Suppressing edge labels, the oriented triangle satisfies
$$
 b^2=\frac{w_{12}w_{23}w_{31}}{w_{12}+w_{23}+w_{31}},\qquad
 e^{i\delta_{ij}}=\frac{b+iw_{ij}}{b-iw_{ij}} .
$$
Indeed $\prod (b+iw)$ is real by phase closure. Its imaginary part gives the formula, and the numerator is nonzero. These data determine every marking relative to a chosen origin. Sorting the phases recovers a cyclic order up to reflection. No equal-spacing assumption enters. Disagreement between triangles, a gain outside $(0,1)$ or failure to predict unused ratios falsifies this description. Different outgoing edges at a branching register need not assign it the same order. Agreement of those faces is another test.

**What can still vary?** An independent continuous shift of each circular origin rotates an inaccessible spin frame and leaves the relational data unchanged. A head supplies a partition rather than a synchronized hand. The recovered circle can just as well be an internal rotor. There is no deduction of duration, succession, signal speed or an arrow from this circle. In particular a Hamiltonian diagonal in the marks keeps each mark fixed. T92 adds a physical relational change.

## 4 · Example, precision and counterexamples

Use the unlabeled periodic one-dimensional example with the following hidden parameters. Indices are printed only to make reconstruction checkable.

| Edge in order | 2 to 0 | 0 to 3 | 3 to 1 | 1 to 2 |
|---|---:|---:|---:|---:|
| $b$ | .60 | .48 | .52 | .40 |
| Spin gaps | .44, .70, .96 | 1.70 | 1.90 | 2.10 |

Its recovered unoriented hop metric is the shortest path on a four-cycle. An arbitrarily large periodic chain has balls of size $2r+1$ before wraparound. A four-cycle alone cannot establish dimension. The same construction and decoder also recover a branching tree and a complete bipartite graph. Nothing selects one dimension. Contact distance needs a separate transport postulate to be a physical ruler.

**Different energies, identical reduced state.** Move the upper state from the .44 spin to the .70 or .96 spin. This changes actual eigenenergy by .26 or .52, with every spin still interacting. Permuting just the unobserved factors maps the entire vector between these assignments. Thus **every** paired-register measurement agrees, including joint tests on repeated copies. Permuting spins of unequal gaps is not a symmetry of the Hamiltonian. An energy-resolving measurement can distinguish them.

**Precision.** Each real or imaginary quadrature before multiplying by $K^2$ is an average of a variable bounded by one (use the appropriate sign of Pauli Y). For $M$ settings, $2K^4\log(2M/\eta)/\epsilon^2$ independent trials per setting suffice for simultaneous component errors at most $\epsilon$ by Hoeffding. This bound does not remove small denominators. If the two complex errors are at most $e$ and the true denominator magnitude is $c>e$, the unit-modulus ratio error is at most $2e/(c-e)$. Nearly coincident marks, small gains, high degree and almost antipodal calibration triangles can make inversion unreliable. The code tests ideal probabilities.

Run **python3 check.py relational_faces**. [Code](../simulations/relational_faces.py) builds the full state in the paired code, traces out spins and other counters, and supplies only conditional matrices to the decoder. Seed 93091 scrambles the two response types independently, with irregular angle displacements within .23 of a uniform spacing in either direction. With six marks on the ring, the maximum absolute errors in $b$ and the reconstructed unit phases were below $10^{-14}$. Uniform antipodal, branching and five-mark bipartite controls are included. A longitudinal tilt of .05 in one gap test gave a spread of .0474. [Lean](../formal-proofs/ObserverGravity/Relations.lean) checks the mixed difference, cleared triangle identity and uniqueness step.

**Context.** Compare [relational quantum clocks and rods](https://arxiv.org/abs/2508.12698), [geometry from entanglement](https://arxiv.org/abs/1606.08444), [relational state invariants](https://arxiv.org/abs/2109.10006) and the earlier [T45](relational-echo.md) synchronized histories. The proposed contribution is the restricted inverse problem, particularly the constant-gap classification and simultaneous graph and irregular-face decoder. Priority is unassessed beyond this comparison.
