# T85 · When does a symmetry move every record?

**R3l under [A88](../assumptions/).** Can the reciprocal readings of [T81](reciprocal-records.md) certify that an operation moves a record? No. Grant the sharp questions from [T80](record-cuts.md) and demand an exact symmetry of [T78](releasing.md). In that model, contact forces three initially independent address maps to agree. Three additional coherent control identities fix the action on the *quantum state*, including the mobile head. Their stability bound is independent of ring length. The stability claim retains the exact symmetry and sharp address assumptions.

## 1 · A binary discriminator

Use a qubit tag and $L$ independently addressable slots, exactly one occupied. Compare an internal rotation $I\otimes V$ with $S\otimes V$, where $S$ cycles the slots. Every reduced tag matrix is identical in the two experiments, even for an input entangled with the address. Thus all tag filters, including their failure flags, agree. The equality persists through arbitrary tag-only interventions. If two observers change all their qubit standards together by $V$, the traces in T81 are also invariant.

Now prepare slot zero and ask just once whether it is occupied after the operation. This yes/no result separates the two perfectly. Zero additional address-sensitive questions cannot work in this model. It costs an independent address standard, preparation, a blank bit and a read epoch. If the question and the record are both translated the contrast disappears. Anyone can change the names of both. *Relative* transport is a further claim.

For example take $A=\left(\begin{smallmatrix}3&1\\1&2\end{smallmatrix}\right)$, $V=\left(\begin{smallmatrix}3&-4\\4&3\end{smallmatrix}\right)/5$, $B=\mathrm{diag}(2,1)$. With target $VAV^*/5$ and success effect $B^{-1}$ the two experiments both give $43/50$ success and $7/50$ failure. The T81 count ratio against intensity $B$ is $43/100$.

## 2 · Exact transport and a uniform error bound

Use the full finite T78 releasing Hamiltonian $H$ on a ring of length $L\ge3$. Write $N_{i,x}$ for a carrier occupation projector and $X_{i,x}$ for its coherent bit flip. The carrier records have distinct addresses, with no recorded division into species or sites required by the decoder. The head need not be addressable. Suppose a unitary $U$ commutes with $H$ and takes the $3L$ questions $N_{i,x}$ bijectively onto themselves. This means equality of projectors on the full space. The ability to answer the question on one prepared state is much weaker.

**Claim.** There is a *single* ring rotation or reflection $p$ such that
$$
 U N_{i,x} U^*=N_{i,p(x)}
$$
for every species $i$. Let $P$ act by this same permutation on all carriers and the head position, preserving its level. At just one recovered site $x_0$, require for all three species
$$
 \|U X_{i,x_0} U^*-X_{i,p(x_0)}\|_{\rm op}\le\epsilon .
$$
Then for some unit scalar $z$,
$$
 \boxed{\|U-zP\|_{\rm op}\le 6\epsilon.}
$$
In particular no direct head probe is needed. All three species are necessary within this family of tests, even for exact data.

**Step 1 · Recover a common map.** For a carrier bit string $s$, the corresponding joint eigenspace is the $2L$-dimensional head space. Thus $U$ maps it to the space for the permuted string $p_*s$ by some unitary $V_s$. Hamiltonian blocks obey $H_{p_*t,p_*s}=V_t H_{t,s}V_s^*$. The nonzero blocks between strings differing in two bits are precisely carrier hops. Their norms are $15/20,20/20,25/20$ according to species. Consequently the permutation preserves three separate cycles, with no exchange of species. Nonzero three-bit changes are exactly the elementary reaction triples. Their supports force the three cycles' maps to coincide. This derives equality of displacements from the interaction. It uses the coincidence convention of T80 in interpreting a triple as a cell.

**Step 2 · Recover the hidden head.** Remove $P$, itself an exact symmetry. The remainder $W=P^*U$ preserves each string. Carrier hop blocks are nonzero multiples of the identity on the head. Hence $W$ acts by one head matrix $W_n$ for each count triple $n=(a,b,c)$ since independent hops connect all arrangements at fixed counts. It commutes with the free head Hamiltonian by the diagonal carrier block.

For an allowed split with count change $n\to m$, place the required single carrier at *any* site $x$ and arrange the spectators elsewhere. The contact block $C$ obeys $W_m C=C W_n$. For B or C splitting, $C$ is proportional to $|x,1\rangle\langle x,0|$. Both endpoint vectors therefore acquire the same phase. For A it is proportional to the position projector times the head flip because both level changes occur. Hence $W_n,W_m$ preserve the two-dimensional head space at position $x$, by commuting with $C^*C,CC^*$ respectively. The free head matrix compressed to $x$ has distinct energies separated by $1/4$. It fixes the two level lines separately, and the contact equates the phases on each connected pair. Nonzero head hopping equates these phases across adjacent positions. This applies to every count/level vertex with a reaction. A count/level vertex with no reaction may retain further freedom.

In fact this classifies the residual symmetry before checking the flips. By T78 there are ten active components (eight large, two doublets), hence ten phases. Of $4L+4$ singleton count/level vertices, four occur in the empty or full triple, where the entire free head is available. Every other singleton has an active partner level at the same counts, so it has only a single free head band. On each dark block the only remaining condition is commutation with that free matrix, since no reaction connects it to another block. If $d(K)$ is the sum of squares of spectral multiplicities of $K$, the real dimension of this unitary freedom is therefore
$$
 10 + 4L d(K_{\rm hop})+2 d(K_{\rm head}).
$$
Here $K_{\rm hop}$ is one ring band and $K_{\rm head}$ includes both levels and their gap. This formula retains any accidental level degeneracies. At $L=3$ the single ring band has multiplicities 1 and 2, the gap creates no overlap, and the dimension is 90. Occupation transport alone leaves far more freedom than the 26 diagonal sector phases at this size.

**Step 3 · Bound the remaining ambiguity.** The coherent flip tests say $\|W_{n+e_i}-W_n\|\le\epsilon$ whenever the counts fit. One can always arrange that bit empty at $x_0$ before the flip. In the interior $1\le a,b,c\le L-1$ each count/level vertex has at least two neighbors, so by T78 its phase depends only on
$$
 (a+b,\ a+c,\ a+b+c+h)\pmod 2.
$$
Take $z$ to be the phase for $(1,1,1,0)$. For any fixed level $h$ in the interior choose a target triple in $\{1,2\}^3$ of the same parity label as $(1,1,1,0)$ at that $h$. This is possible because the three count columns are invertible modulo two. Change each count by at most one within the interior to match the target parities. This costs at most $3\epsilon$ and ends on phase $z$. Both levels obey this bound, hence so does the operator norm there. Clip any boundary triple into the interior with at most three further unit changes. This costs at most another $3\epsilon$, including on dark head states. Taking the maximum over strings proves the bound.

**Exact intermediate cases.** The first calibrated A flip alone makes $W_n$ independent of $a$. For every $b,c$ choose $1\le a<L$ avoiding $a=1$ at $b=c=0$ and $a=L-1$ at $b=c=L$. By the T78 list neither head level is then a singleton or doublet. Thus both are phases on bulk components, labeled equivalently by the three bits $(a+h,b+h,c+h)$ modulo two. Vary $a$ between 1 and 2 with $b,c$ interior. The A flip equates both choices of the first bit at each value of the other two. This leaves exactly four independent phases. Adding the B flip leaves two and adding C leaves one. Every remaining phase choice commutes with all the retained controls.

**Necessity and price.** Omit species $j$. Multiply $P$ by a phase $\exp(2\pi i q d/L)$ with $d=(N_j+h)\bmod 2$, $N_j$ now the total count, and $q=\lfloor L/2\rfloor$. Every split changes the missing count and head level together. This modification commutes with $H$, passes every occupation test and every retained flip, and still has $L$th power identity for a cyclic shift. It changes the momentum label between sectors by $q$ units. A plus superposition on the omitted bit, read in the translated minus basis at fixed other occupations and head level, clicks with probability $\sin^2(\pi q/L)$ instead of zero. This needs a phase reference across sectors. If those sectors are strictly superselected the distinction has no such operational meaning.

Three local operator identities can require many measurements. The norm test is over arbitrary input states, which could require exponential effort to certify. A flip is a supplied coherent control. Its absolute change of mean device energy is bounded by $1+2t_i+4t_i+2g\le11.8$ in T78 units by the onsite term, two incident hops and one active head contact of norm $g$. Pulse generation, attribution of addresses and calibration across sectors have not been derived.

## 3 · Challenges to the spatial interpretation

* Simultaneously conjugating $H$ and the control and readout algebras preserves the result. A hidden local change of phase preserving only occupations can alter the flip tests. A decoupled extra register evades them entirely. The theorem assumes precisely the stated head and carrier Hilbert space.
* Even with all these tests a graph automorphism need not define an ordinary translation. On $C_4\times C_4$ label each coordinate in Gray order $00,01,11,10$. The result is the four-bit hypercube. Swap the middle two bits, apply a unit first-coordinate shift, and undo the swap. This is an order-four automorphism which moves every vertex one edge, yet its coordinate displacement takes **all four** unit directions. Apply it to all carriers and the head with isotropic edge weights. Every contact and transport identity holds. Selecting a translation subgroup needs further structure.
* On the ring a one-step generator is fixed only up to orientation after requiring the observed map to be an adjacent full cycle. Nothing proves that a bounded local control can implement $P$ rapidly or that it is an inertial boost. A finite permutation representation is compatible with the distinct speeds in T78.

## 4 · How much does pooling qubit records discard?

Take one arrival on each of two qubits, arbitrary joint state $\rho$ and equal intensities. Demand the T81 readings for the pooled stream on *every* qubit filter. Since the positive definite inverse standards span the Hermitian matrices, they fix the output state uniquely to
$$
 \Phi(\rho)=(\rho_1+\rho_2)/2.
$$
A count of two arrivals must be retained separately for total intensity. This computes an average on one output, with no claim to make two copies. All four Bell inputs give $I/2$, so a decoder from that qubit alone has success $1/4$ for a uniform Bell label. Even the sign of a perfect two-party correlation can be lost.

There is a deterministic implementation. Prepare a coin in $|+\rangle$, swap the input registers controlled by the coin, and keep the first register. Discard the coin and second register. No runs are excluded. For a subsequent T81 filter with success effect $F^*F$, keep a flag for the complement $I-F^*F$ as well. The four Kraus matrices $I\otimes\langle j|$ and $\langle j|\otimes I$ for $j=0,1$, each divided by $\sqrt2$, are linearly independent by applying them to $|01\rangle,|10\rangle$. Thus the Choi matrix, their vectorized outer-product sum, has rank four. Any pure isometric dilation needs at least four discarded dimensions, since each environment basis vector gives just one Kraus matrix.

For input $I_4/6+|\Psi^-\rangle\langle\Psi^-|/3$ the discarded state is $I_4/4$. The singlet and triplet weights are equal. Each sector has maximally mixed second qubit and the two coin states are orthogonal. This is two bits of reset entropy, implying heat at least $2k_B T\ln 2$ for ideal local erasure into a fresh thermal reservoir at $T$, without access to correlated side information. Keeping the whole dilation permits reversal before readout. The pooled qubit alone cannot serve as the complete record algebra.

**Checks and scope.** Run **python3 check.py record_transport**. [The script](../simulations/record_transport.py) uses the T78 transition routines with T80 address seeds $817+L$, integer graph tests and exact matrices. At $L=8$ there are $16^3=4096$ independent cycle actions before testing triples and 16 after. Lengths 3, 4, 5, 8 and 16 reproduce the phase-component count and test connectivity under the flips. At length three the code constructs the full $3072$-dimensional Hamiltonian (24,576 nonzero entries) and checks commutation with the cyclic shift and the three phase twists entry by entry, including the action on flips. A separate rational elimination starts with 2,304 unknown entries in the count-indexed head matrices, imposes both directions of contact and free commutation and tests all six orders of adding flips. The nullities are 90, 4, 2 and 1 with A first. Starting with B or C gives 90, 14, 2 and 1. These checks supplement the proofs. No sampled noise or accuracy of estimated operator norms is claimed.

[Quantum system identification](https://arxiv.org/abs/1104.0583), [commutants of many-body dynamics](https://arxiv.org/abs/2108.10324) and [thermal erasure](https://arxiv.org/abs/1306.4352) supply context. The model-specific result to review is the uniform transport estimate with an unobserved moving head. The classification concerns a single Hamiltonian and specified controls, unlike a commutant defined from every separate local term. No general novelty claim.

**Next falsifier.** Replace the exact occupation permutation and Hamiltonian symmetry by tests on a bounded number of low-energy preparations. Hide a phase in a rarely visited sector. Determine which transport matrix elements the experiment can still certify, including the reference used for the test.
