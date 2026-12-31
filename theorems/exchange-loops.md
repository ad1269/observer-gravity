# T86 · How many exchanges reveal a preferred frame?

**P09d.14 and R1l/R3l under [A89](../assumptions/).** A conjecture to break is that interchangeable devices and agreement on every one- and two-copy collision probability suffice for identical scattering up to channel conventions. We give an exact six-channel counterexample. Three coherent uses distinguish it, with optimal total variation $1/4$ in the comparison class below. The needed number can grow without bound.

## 1 · Which exchanges are possible?

Compare two finite, lossless scattering matrices $U,V$ at externally matched settings, for instance at two total rapidities with the same internal energy in [T82](collision-kinematics.md). The basis consists of ordered, flux-normalized channels at the same total energy and momentum **within each setting**. All channel labels, including any recoil labels, have been matched independently. This is a model on an energy shell. It supplies neither the laboratory matching nor a local Hamiltonian implementing the matrices.

Allow $r$ distinguishable parallel copies with independent dynamics $U^{\otimes r}$. This dynamics commutes with every permutation of the copies for every $U$. A physical exchange of the copies therefore tests much less than comparing two preparations at different rapidities.

**Balanced experiments.** There is no external phase standard for each channel. Allow preparations and effects block diagonal in the input and output occupation numbers respectively. An occupation lists how often each basis channel occurs across the $r$ copies. Within a fixed occupation allow arbitrary coherent superpositions of orders and arbitrary measurements, including control phases $0,\pi/2$ between orders. A phase common to all uses of each channel cancels. A neutral ancilla is allowed. This is a substantive restriction on controls, stronger than energy conservation. Copies must be mutually coherent for the duration of the trial. All outcomes count, including inconclusive ones. No adaptive serial uses or phase-carrying ancilla are included.

## 2 · Exact criterion

Assume equal one-copy counts, $|U_{ai}|=|V_{ai}|$. Draw a bipartite graph of input labels $i$ and output labels $a$ with an edge for each nonzero entry. Write $z_{ai}=V_{ai}/U_{ai}$ on these edges.

**Theorem.** All balanced experiments through $r$ copies agree exactly iff the alternating product of $z$ around each simple cycle of length at most $2r$ is one. For a cycle with the two matchings $(a_j,i_j)$ and $(a_j,i_{j+1})$ the product is
$$
 \prod_{j=1}^s z_{a_j i_j}\overline{z_{a_j i_{j+1}}},\qquad i_{s+1}=i_1.
$$

*Necessity.* Prepare the two orders of the inputs in those matchings with amplitudes $1/\sqrt2$ and $e^{i\theta}/\sqrt2$. Count the fixed ordered output $(a_1,\ldots,a_s)$. The probability is $|A+e^{i\theta}B|^2/2$, with $A,B$ products of scattering amplitudes on the two matchings. Their magnitudes are known. Settings $0,\pi/2$ recover the complex cross term. Real settings alone can miss complex conjugation.

*Sufficiency.* Consider any two nonzero entries of the tensor power in the same output and input occupation block. List the edges of one entry forward, those of the other backward. Each vertex has balanced in- and out-degree. Following edges until a vertex repeats and removing that cycle decomposes the list into simple cycles of length at most $2r$ and trivial backtracks. Thus the two entries have the same ratio between settings. The entire block changes by one phase, which drops out of every allowed experiment.

If all cycles pass, then $V=D_{\rm out} U D_{\rm in}$ for diagonal unitaries. Assign phases along a spanning forest starting at an arbitrary root in each component. Each extra edge is consistent by its fundamental cycle. Conversely such rephasings pass every test. Full support needs only two copies, since the first row and first column give a tree with only four-edge fundamental cycles. There is no assumption of full support in the theorem.

## 3 · Sharp obstruction and optimal detection

For $k\ge2$ use $k$ groups of two channels each. In the channel basis let $|\pm\rangle=(|0\rangle\pm|1\rangle)/\sqrt2$. The only nonzero blocks, with groups modulo $k$, are
$$
 U_{j,j}=e^{i\phi_j}|+\rangle\langle+|,\qquad
 U_{j+1,j}=|-\rangle\langle-|.
$$
This is unitary since the plus mode stays and the minus mode shifts. Every nonzero entry has magnitude $1/2$. The sum $\Phi=\sum_j\phi_j$ may vary with the setting. For instance choose $\phi_0=\pi y/y_*$ for total rapidity $y$, $y_*\ne0$, other phases zero. Free channel energies and every one-copy count are unchanged.

Project the support graph onto input and output **groups**. It becomes a single $2k$-cycle. Shorter closed walks reduce to backtracks, and ratios depend only on group edges. Thus every balanced experiment using fewer than $k$ copies is blind to $\Phi$. At $k$ copies pick the channel 0 in each group and the two cyclically adjacent input orders leading to ordered output groups $0,\ldots,k-1$, all bits 0. Section 2 gives probability $(1+\cos\Phi)/4^k$ at zero control phase.

**Optimal contrast at $k$ uses.** Compare $\Phi=0$ and $\pi$. A difference requires a walk that goes all the way around the projected cycle. At exactly $k$ uses this needs one input and one output per group. For such an input occupation each group has one fixed bit. The only ways to deliver one output per group are to stay everywhere or to shift everywhere. Each has weight $2^{-k}$, since each fixed bit has equal plus and minus weights. Distinct input orders remain orthogonal within either route and the two routes have orthogonal output signs in the plus/minus basis. Thus the event has probability $2^{1-k}$ even with coherent control of input order. All other occupation blocks have identical statistics. This bounds total variation by $2^{1-k}$ even with a neutral ancilla.

The bound is attained. Prepare the uniform superposition of the $k$ cyclic orders of the groups, all bits 0. Read the ordered channel basis. For each accessible output with one per group and bits $b_j$, the amplitude is
$$
 \frac{e^{i\Phi}+(-1)^{\sum b_j}}{2^k\sqrt{k}} .
$$
The two hypotheses give opposite bit parities on this event. Everything else is inconclusive. Equal-prior success with guessing on those trials is $1/2+2^{-k}$. The [exact enumeration](../simulations/exchange_loops.py) gives

| Channels | First informative copy count | Total variation | Success |
|---|---|---|---|
| 4 | 2 | 1/2 | 3/4 |
| 6 | 3 | 1/4 | 5/8 |
| 8 | 4 | 1/8 | 9/16 |

## 4 · Scope and next test

This loop phase is a holonomy on a graph of **channel comparisons**. No spacetime curvature is implied. Even agreement at all orders leaves independent incoming and outgoing phase conventions, which a coherent bypass or a clock comparing different energies may detect. A common transport rule for these conventions across experiments requires physical evidence. Conversely, lack of coherent control within occupations can hide more than the theorem allows.

The examples adapt known optical interference mechanisms. See [Laing et al.](https://arxiv.org/abs/1205.4740) on four channels, [Laing and O'Brien](https://arxiv.org/abs/1208.2868) on tomography and [the cyclic interferometer](https://arxiv.org/abs/2201.13333) for the closely related $2k$-mode device. The specific results to review here are the comparison criterion for bounded parallel uses and the optimal discrimination bound for distinguishable copies with the stated restriction. No priority claim.

**Next falsifier.** Implement the three cyclic orders on six channels with local switches and a finite phase reference. Compare all probabilities, including loss of visibility to the unobserved reference. Verify matching of the channels independently before attributing a difference to motion.
