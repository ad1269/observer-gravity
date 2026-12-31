# T73 · How many kinds of exchange force a common energy scale?

**P09d.11 under [A76](../assumptions/).** Suppose conversion experiments conserve an additive scalar charge as well as energy. Calibrate its change to one on a single transition of unit energy. Can the other charge increments still disagree with the energy gaps? [T72](boundary-counter.md) uses integer resonances. Here we allow irrational ratios, including $\sqrt2$.

* No finite list of exactly resonant exchanges pins the charge of an irrational gap exactly in the scalar model below, even with arbitrarily many uses.
* At bounded reaction size, the optimal number of transition types needed to force error at most $\varepsilon$ is $\Theta(\log(1/\varepsilon))$ for a fixed irrational gap between one and two. This counts **types**. One explicit conversion uses order $1/\varepsilon$ input copies, an increasingly precise reference network and one bounded residual excitation.
* Local balance errors give an additive error floor. Removing the uniform bound on residual charge defeats even the infinite construction.

These claims concern possible *conserved increments*. They neither supply a static field carrying that charge nor show that all matter admits the exchanges. The distinction is testable with the inaccessible offset in T72.

## 1 · A finite obstruction

Take $r$ types of two-level excitation, with energy gaps $E_i$ in $[1,2]$ and charge increments $q_i$ in $[0,3]$. Type 0 is the reference with $E_0=q_0=1$. The target has fixed irrational energy $x=E_1$. Identical types have identical increments regardless of location, enforceable by swaps. Gaps add between modules at the comparison endpoints. Blank offsets cancel. The clock program is the same for both sides of each comparison and has no additional branch-dependent charge. A controller storing extra charge needs its own columns. A permitted transition gives a signed integer change $a$ of occupations, including every changed reference, reservoir or interaction degree of freedom. Use only rows with $a\cdot E=0$. A putative diagonal additive conserved charge must satisfy $a\cdot q=0$ for all allowed rows. These equations are also sufficient since each nonzero matrix element then preserves charge. Write $A$ for the row matrix. The count $r$ includes auxiliary types. The only constraints on $q$ here are these balances, calibration and the stated interval.

**Exact ambiguity.** If the energies span a vector space over the rationals of dimension $s$, the real kernel of $A$ has dimension at least $s$. Expand each $E_i$ in a rational basis of the gaps. Every coefficient column belongs to the kernel by rational independence. They have rank $s$. For the target, take $1,x$ as the first two basis elements. The coefficient of $x$ supplies a kernel vector with reference component zero and target component one. Perturb $E$ in either direction by a sufficiently small multiple of that vector. Both solutions stay within the bounds. Equivalently, all exact reactions also conserve the separate rational coordinates. Adding a finite resonant battery merely adds columns if its increments are not independently fixed.

**Quantitative lower bound.** Suppose $\|a\|_2\le b$ with $b>1$ independent of $r$. This holds if at most a fixed number of two-level systems change in one elementary event. Include the homogeneous row $v_0=0$ for a perturbation $v$. Form a matrix $B$ of independent rows spanning these and the reaction rows. Its rank $k$ is at most $r-1$. Because some null vector has $v_1\ne0$, deleting target column 1 leaves full row rank. Choose $k$ independent remaining columns and append column 1. Signed maximal minors give an integer null vector on those $k+1$ columns with target component a nonzero integer. Extend by zeros. Hadamard's determinant bound gives $\|v\|_\infty\le b^k$. Consequently
$$
 q^\pm=E\pm v/\|v\|_\infty,\qquad
 |q^\pm_1-x|\ge b^{-(r-1)} .
$$
Both solutions are calibrated and admissible. The worst surviving error for any such design is at least $b^{-(r-1)}$. A single many-body exchange involving an unlimited number of constituents would invalidate this resource bound.

## 2 · An explicit converse by binary conversion

Start from $x_0=x\in[1,2)$. A stage takes two excitations of the same type $X_j$ and outputs one excitation $X_{j+1}$ plus $d_j$ reference units $U$. Require the residual gap to remain in the **same band** $[1,2)$. Exact resonance implies
$$
2X_j\ \longleftrightarrow\ d_j U+X_{j+1},
\qquad d_j=\lfloor2x_j\rfloor-1\in\{1,2\},\qquad
x_{j+1}=2x_j-d_j .
$$
These are transitions between occupations, with $x_j$ the gap of $X_j$. The unit counter sees only identical $U$ excitations. The existence of the appropriate residual type at each stage is the key assumption. In the constructed example its spectrum is engineered using $x$. It is not a procedure that builds an accurate reference for unknown matter from a single known gap.

One gate is the transposition of $|11,0,0^{d_j}\rangle$ and $|00,1,1^{d_j}\rangle$, identity elsewhere. It acts on at most five registers, with row norm at most 3. An interchange of two copies of the same type can transport each product. All gates commute with the additive free energy. They can be applied in reverse, or with arbitrary phases or nonzero partial mixing in the resonant pair for the rigidity test. Deterministic conversion below uses full swaps.

Let $N=2^L$ copies and perform $L$ layers of pairwise gates. Only $r=L+2$ types are needed including the reference. The counts obey
$$
 m=\sum_{j=0}^{L-1}2^{L-1-j}d_j,\qquad
 Nx=m+x_L,\qquad Nq(X_0)=m+q(X_L).
$$
The initial charge uncertainty is exactly the interval
$$
 \boxed{\frac{m}{N}\ \le q(X_0)\le\ \frac{m+3}{N}} .
$$
All terminal values in $[0,3]$ are feasible because $q(X_j)=(d_j+q(X_{j+1}))/2$ stays in this interval. Thus $|q(X_0)-x|\le2/N$ for every allowed charge. The lower bound of §1 and this construction prove the logarithmic type count for fixed $b\ge3$. No optimal constant is claimed. An independent sign allowance $|q(X_j)|\le C$ instead gives error at most $(C+2)/N$ by the same subtraction.

Operationally, the observed count $m$ alone places the energy per prepared copy in $[(m+1)/N,(m+2)/N)$ under the residual promise. Its midpoint has worst error $1/(2N)$. If only the units cross, the total imported energy is **exactly $m$**, and the residual stays outside. Reverse the circuit to build the $N$ excitations inside from the counted units and a previously prepared internal residual. Dropping that residual would fake an energy deficit. This realizes the small-remainder comparison in [T69 §5](neutral-energy.md) on a specified family. It does not convert neutral excitations into electric charge. All excitation types can be electrically neutral.

## 3 · Why bounded charges matter, and what errors cost

Write $D_j=q(X_j)-x_j$. If each reaction obeys $|2D_j-D_{j+1}|\le\eta$, iteration yields
$$
 |D_0|\le 2^{-L}|D_L|+(1-2^{-L})\eta .
$$
This is sharp for aligned errors with compatible signs. The integer version with cleared denominators is [Transfer.merger](../formal-proofs/ObserverGravity/Transfer.lean). As in T72, if a nonzero transition amplitude is at least $a$ and the individual energy and charge commutator entries have tolerances $\eta_E,\eta_Q$, one may take $\eta=(\eta_E+\eta_Q)/a$ in calibrated units. This is an inference from observed or specified matrix elements. It does not prove that a detuned quantum machine transfers perfectly.

A sufficient physical input for bounded residual increments is a common bound on the norm of the observable on one fixed-size local carrier, or a bounded number of local terms of uniformly bounded norm altered by its preparation. A bound on dimension alone is insufficient. It is possible that creating a residual also changes a large field far away. In that case its charge must be priced separately, for instance by the isolated-port test in T69 if its hypotheses apply. A sublinear bound on $|D_L|$ as a function of $N$ is enough for convergence in the exact case.

**Counterexample.** Give $X_0$ any charge different from $x$ and let $q(X_{j+1})=2q(X_j)-d_j$. All exact balances hold and $D_j=2^jD_0$. For $x=\sqrt2$ and $q(X_0)=1.5$, the residual at depth 16 has energy about 1.900024 and charge 5624. The residual can store a macroscopic discrepancy in one level if there is no uniform charge bound. The counterexample even keeps all increments positive. A different obstruction arises for charges quantized in fixed unit steps. For sufficiently large $L$ an interval shrinking to an irrational number excludes every integer. Such a charge cannot satisfy all of the conversion, unit calibration and bounded-response premises.

**Costs.** The physical tree uses $N-1$ fusion gates, $m$ unit outputs, $O(N)$ prepared cells and one remaining excitation. A depth-first serial clock on the tree with identity travel steps uses $O(N)$ hops and returns every target with a locked battery as in T72. Visits to a node implement its gate only after its children. With $M$ total clock hops and norm $J$ this takes $\pi M/(2J)$, $M+1$ clock levels and spacing $W/M$ at fixed battery capacity. This requires a supplied tree layout. Bringing every output to the same distant mouth can cost extra. For example, an output register can travel up its unique path along a separate unit-gap channel using local swaps with empty slots. Serial collection and clock return on the balanced tree then take $O(NL)$ hops. Use an intake capable of storing all $m$ units and count each elementary crossing as in T72. Initial excitation energy is $Nx$, with a finite but growing amount of receiver memory. No parallel runtime or free reset is assumed.

All local gaps stay above or equal to one. The sequence of types for an irrational $x$ cannot repeat since $x_j-2^j x\in\mathbb Z$. This removes a small-gap requirement at the expense of ever more species. Preparing exact resonances is a separate cost. An error propagated forward by $x_{j+1}=2x_j-d_j$ at fixed digits doubles each stage. A bounded Hamiltonian error of norm $\delta$ over time $T$ can give vector error up to $\delta T$. Without an independent selection principle the conversion tree is an existence proof in a designed model.

## 4 · Verification and scope

Run **python3 check.py bounded_exchange**. [bounded_exchange.py](../simulations/bounded_exchange.py) uses integer pairs for $a+b\sqrt2$, integer square roots for digits and fractions for terminal charges. For selected depths through 128 it tests every local basis state, both endpoints of the ambiguity interval and total balances. Small systems also check signed minors, error saturation and propagation on the reduced serial clock with one hop per gate. The clock test excludes travel and collection. The depth-128 calculation sums multiplicities. It does not simulate $2^{128}$ registers.

| Depth | Inputs | Units delivered | Remaining energy | Width of admissible initial charge |
|---:|---:|---:|---:|---:|
| 4 | 16 | 21 | 1.627417 | .187500 |
| 8 | 256 | 361 | 1.038672 | .011719 |
| 12 | 4,096 | 5,791 | 1.618751 | .00073242 |
| 16 | 65,536 | 92,680 | 1.900024 | .000045776 |

Rational independence and occupation types are familiar in [quantum thermodynamics](https://doi.org/10.1103/PRXQuantum.3.040323). Extra collision invariants have a substantial [discrete kinetic theory literature](https://doi.org/10.3934/krm.2010.3.35). Compare [resonant work storage](https://arxiv.org/abs/1307.1558), [coherence reservoirs](https://arxiv.org/abs/1304.1060) and [T25](constraint-gain.md). The proposed result for review is the quantitative type-count bound and its bounded-gap realization for charge calibration. The ingredient mathematics is elementary. No claim of priority.

**Band test.** [T74](band-junction.md) takes a step toward the following target. Remove the custom sequence of resonances. Use one fixed, finite local interaction with a band of collective energies, prove that its nonvanishing scattering channels enforce a common increment or find another bounded collision invariant. Include momentum, work and any residual excitations. Even exact success would select a transported scalar only. It would not derive the field that measures it.
