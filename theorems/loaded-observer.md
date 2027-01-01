# T103 · Can a local field tell whether the observer learned the right thing?

**[A106](../assumptions/).** Compare two [T100](self-model.md) histories. The same observer either has the correct calibration or suffers an error in the register used to install its new sensor. Only the first controller reads a new bit and uses it to choose a different question. A quantum field senses energy on the very turn at which the two receive different answers. Can any observation of this field tell the two computations apart?

## An exact obstruction

Take any two legal [T99](frontier-walk.md) paths of the same length, finite or semi-infinite. Give the field identical initial data. Suppose the Hamiltonian on each legal path has the form

$$
 H_f=\sum_k |c_k^f\rangle\langle c_k^f|\otimes D_k
 +\sum_k \left(|c_{k+1}^f\rangle\langle c_k^f|\otimes B_k+
 \mathrm{h.c.}\right)
$$

with common bounded coefficients, Hermitian $D_k$ and no leakage. This permits field interactions depending on head position, direction, occupied sites and local transition energy. The coefficients must ignore the **values** of the data conditional on that schedule. Equal input energy alone does not imply this.

The map $W|c_k^f\rangle=|c_k^g\rangle$ is unitary between the two path spaces. Direct substitution gives $(W\otimes I)H_f=H_g(W\otimes I)$. The power series gives the corresponding identity for propagators. Partial trace therefore leaves identical field states at every time from matched launches. Field-only interventions commute with this relabeling, so even a sequence of adaptive field experiments has the same probabilities. This is a restriction on inference from a specified physical channel. An observer with access to the archive can distinguish the histories.

The point of the example is to verify the equal coefficients at a contact that is sensitive to energy. The conclusion would be built in if equality of measured field states were assumed.

## Finite interacting control

Use 17 positive sites and 17 archive sites, with closed outer guards. The path through the wall has $629+34+1=664$ vertices. Use $J=\hbar=1$ and two neighboring field spins on sites 16 and 17 starting in $|+\rangle_X^{\otimes 2}$. Write

$$
 H_F=-0.19X_1-0.13X_2+0.17Z_1Z_2.
$$

Let $L=(|k\rangle-|k+1\rangle)(\langle k|-\langle k+1|)$ for the positive turn at site 16. This term acts on physical configurations at that head location, with the usual neighbor guard. The unit coefficient of $L$ is already in the bare path energy $K=2I-A$. Use

$$
 H=K\otimes I+I\otimes H_F + L\otimes[(w-1)I+0.35w Z_1].
$$

This is a 2,656-dimensional invariant sector with a local coupling of the same type as [T97](moving-exchange.md). The variable $w=1+\eta b$ weights the entire turn term. The bit $b$ is the second output computed by the local table and is identical for the two directions of the same edge. No history observation or externally timed change is used.

With $\eta=0$ the physical edge has the same coefficients in both devices. A fresh 01 produces 01 in one head and 00 in the other. The next query returns 11 and 00 respectively. Their compressed field Hamiltonians are identical. Make the weight output-dependent with $\eta=0.5$. The turn changes only when $b=1$. The field can now see the added interaction. The extra weight is an imposed physical cost, not a consequence of the semantic value of the bit.

| Numerical observable | Result |
|---|---:|
| Maximum grid change in $\langle Z_2\rangle$ from introducing the coupling at $w=1$ | 0.08438979 |
| Maximum grid change in $\langle Z_2\rangle$ from raising $w$ to 1.5 at fixed coupling | 0.01690213 |
| Probability of 17 written records at time 440, $w=1$ with coupling | 0.07163900 |

Both maxima are at 360 on the grid $0,40,\ldots,440$. The finite apparatus has substantial failure probability. The infinite free-walk estimate does not apply. [Python](../simulations/loaded_observer.py) constructs paths from the reversible controller, checks equality of the compressed matrices, and uses a sparse exponential action. Norm and mean energy drift must stay below $2\times10^{-10}$ on this grid. These are diagnostics, not a certified error bound. Run **python3 check.py loaded_observer**. [Lean](../formal-proofs/ObserverGravity/CausalPair.lean) checks only the abstract induction from intertwining to finite iterates here.

## What is shared with gravity?

A local energy probe and a test of causal integration both ask which changes propagate across an interface. They retain different information. This example separates successful inference from local energy response. [T101](causal-pair.md) separately changes a candidate pair's integrated information at fixed scalar histories. Neither calculation equates the two-spin field to a spacetime metric. No statement about equal gravitational stress tensors, the presence of experience, or Einstein dynamics follows.

A sharper test would keep the same physical Hamiltonian, fix the admissible local interventions and meter, and vary which registers are recruited into a recurrent observer. Compare field distinguishability, reachable records and causal integration at a justified grain. Charge for memory preparation and retrieval. A nonzero signal must survive controls for ordinary changes of energy, spatial support and stress.
