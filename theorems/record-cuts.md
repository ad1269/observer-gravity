# T80 · Can two memories tell motion from an internal transition?

**R3k under [A83](../assumptions/).** Ask which transitions change the side of a binary partition. No coordinates or lengths are given. The first falsifier is exact for every adaptive experiment on two endpoints. We then add one switch, and separately vary how many records are addressable in the actual [T78](releasing.md) device.

## 1 · Two ports and a hidden assignment

Give two observers independent memories, access to one endpoint each, and arbitrary coherent swaps, controls, measurements and comparisons on those systems. Include a vacuum for excitation exchange. Their single-excitation bus has four orthonormal states numbered here for calculation. Write
$$
 H=\begin{pmatrix}
 0&\sqrt3&0&0\\
 \sqrt3&0&2&0\\
 0&2&0&\sqrt3\\
 0&0&\sqrt3&0
 \end{pmatrix},\qquad S=\mathrm{diag}(1,1,-1,-1).
$$
Use $\hbar=1$. The endpoint isometry $B$ has columns 0 and 3 of the identity. The two positive-side states belong to the first laboratory and the two negative-side states to the second. Only the endpoint in each is directly addressable. A common energy shift on the excitation sector can put it above the vacuum.

Compare $H$ and $WHW^\dagger$ for the permutation swapping 1 and 2. Each input at the ports and every allowed intervention intertwines with $W$ extended by identity on the vacuum and both memories. Hence every conditional branch of every experiment has identical probability, including repeated coherent comparisons with arbitrary waits. Yet the unique shortest chain changes side once in the first model and three times in the second. The first hop is internal in one and external in the other. If one imposes that there can be only one connection between the laboratories, that extra condition has already answered part of the question.

**Change one operation.** Let the first observer's blank memory flip if the excitation is outside its laboratory. With a known excitation the complementary test of occupancy inside is equivalent. This couples to the hidden state in the same laboratory, without addressing any edge. Use a degenerate bit with a calibrated controlled operation. This grants a binary membership question. Its physical realization is a new assumption. On launch from 0 the populations along the chain are binomial with three trials and parameter $\sin^2 t$, since $H$ is the restriction of three independent Pauli X rotations to the symmetric subspace. At $t=\pi/6$ they are $(27,27,9,1)/64$. The probabilities of a 1 are $5/32$ and $7/16$, a difference of $9/32$. One binary query suffices to separate the hypotheses statistically. It changes the coherence between sides. This is minimal in the number of new binary operations, without an optimality claim about coupling strength, time or sample count.

## 2 · Which cuts can one query recover?

The same argument generalizes to a known finite dimension with Hermitian $H$ and a binary comparator $S=S^\dagger=S^{-1}$. Coherently compare a port amplitude with a reference arm and record both quadratures. Assume a calibrated time unit and phase, arbitrary port superpositions, and one insertion at a selectable time per experiment. The two families of data are
$$
 B^\dagger e^{-iHt} B,\qquad B^\dagger e^{-iHt} S e^{-iHs} B .
$$
A controlled sign can be realized by the same flip with the bit in its minus eigenstate. Relative phases require the coherent control or a reference arm. Two classical count histograms alone do not provide these amplitudes.

The columns $K=[B,HB,\ldots,H^{n-1}B]$ for dimension $n$ have Gram, generator and comparator matrices
$$
 K^\dagger K,\quad K^\dagger H K,\quad K^\dagger S K.
$$
All are known by taking the derivatives at zero through order $2n-1$ in the first family and bidegree $(n-1,n-1)$ in the second. If ports are cyclic, choose any independent spanning columns $L$ and orthonormalize with $(L^\dagger L)^{-1/2}$. This yields $H,S$ simultaneously up to a common unitary and so recovers both the rank and singular values of
$$
 P_- H P_+,\qquad P_\pm=(I\pm S)/2 .
$$
Conversely, unitary equivalence preserving ports, generator and comparator leaves these data invariant. With hidden dark states the same procedure recovers only the compression of $S$ to the cyclic subspace. A single insertion cannot reveal how $S$ is completed thereon to a full involution. If that subspace is invariant under $S$, the compressed result suffices on all reachable states. Derivative inversion can be very ill-conditioned. No finite precision guarantee follows.

For the four states just $K=[B,HB]$ suffices, with Gram $\mathrm{diag}(1,1,3,3)$. The two crossing ranks are 1 and 2 and the squared Frobenius norms are 4 and 10. These are invariants of a cut. Counting microscopic hops additionally needs an identifiable path model. [Burgarth and Yuasa](https://arxiv.org/abs/1104.0583) and [Burgarth and Maruyama](https://arxiv.org/abs/0903.0612) give the broader system identification and gateway context. The span argument is standard.

## 3 · Can the releasing device reveal its own cells?

Increase access in a different way. Supply $3L$ individually addressable binary carrier records, labeled by a random permutation. Allow preparation of a single excitation on any record, a complete sweep of head preparations in both levels, and readout of the resulting carrier string. There are no edge controls, species labels, coordinates, or speed measurements in the decoder. A transition from a prepared basis state $x$ to a distinct string $y$ has leading probability $t^2\sum_{\mathrm{hidden}}|H_{yx}|^2$ with the hidden final indices summed. Take the short-time limit in the finite model, distinguishing a nonzero leading term from a later path. Head hops alone change no carrier bits.

* Each conversion has a three-bit support. The distinct triples are disjoint and exhaust the addresses. If an elementary conversion defines coincidence, these are the minimal equivalence classes of co-conversion. In a model of cells of capacity three with all such reactions internal they are the unique partition, up to names.
* A transfer with two changed addresses relates two of the recovered classes. Draw one adjacency whenever any such pair is observed. The result is a cycle in the releasing model. For $L=8$, the decoder takes 24 unnamed lines, 24 distinct pairs and eight triples, and returns eight adjacencies. The cyclic generator is identifiable up to choice of origin and orientation. Relative phase around this cycle supplies a mode label for [T79](ramsey-motion.md) **if** the apparatus can also prepare superpositions with calibrated phases.

[record_cuts.py](../simulations/record_cuts.py) checks the integer and algebraic port data and uses the same hopping and conversion functions as T78 on rings of length 3, 4, 5 and 8. The permutation seed is $817+L$. It enumerates exact one-step support, not noisy frequency estimates. The stronger access costs $6L^2$ input settings before repetitions. Omitting the site value of the head from the recorded output is harmless. Sampling only one conserved component or failing to resolve leading powers can lose edges.

This provides an **interaction-defined** distinction conditional on resolving the elementary records and treating triple conversions as coincidence. Extended three-body forces could give the same rule a different spatial interpretation. Coarser cells with multiple reactions inside also fit absent minimality. Nothing forces this operational graph to be physical space or to have three large dimensions. [Lean](../formal-proofs/ObserverGravity/FilterMotion.lean) checks word intertwining and the numerical tag contrast. The Hamiltonian, phase reference and extra controls remain supplied.
