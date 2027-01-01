# T89 · What can one source certify about motion?

**R3m with R1m under [A92](../assumptions/).** An observer can pass every comparison available to a single source and fail on another sector. A two-port return experiment bounds the ambiguity on the actual one-load subspace. A three-copy circuit then tests a channel phase with finite local recoil. Keeping the initial counters independent of the order always costs contrast for finite resources. One change in the source restores the ideal contrast exactly.

## 1 · Transport bound from two ports

Use the finite periodic [T78](releasing.md) dynamics before adding a meter, on two distinguishable copies. Test the zero-delay seed of [T88](common-source.md), folded to two ports on a ring of size $L\ge3$ at offset $d$. This is a symmetry test of its preparation, separate from its infinite-line detection probability. Let $\Omega_x$ mean a bare ground-level head at $x$ and $A_x$ a ground-level head and A at $x$. The input is
$$
 |\psi\rangle=(|A_0,\Omega_d\rangle+|\Omega_0,A_d\rangle)/\sqrt 2.
$$
Assume one unitary $U$ per copy, the same on each, with the exact Hamiltonian symmetry and sharp carrier permutation of [T85](record-transport.md). Drop **all** coherent flip tests. Still assume this model class, since the source cannot establish those exact symmetries. T85 fixes a common geometric map $P$ of the ring. For the two guesses of one-step translation use an independently anchored projection onto the translated seed (reverse preparation). The wrong orientation has return probability zero when the actual map is the opposite step, since the loaded head and A are displaced to orthogonal addresses.

**Which states are covered?** The one-load space $\mathcal S$ consists of the whole A doublet of T78 (including breakup into B,C with excited head) on either copy and a vacuum ground-level head on the other. For $W=P^\dagger U$, the two active count/level vertices in the doublet have a single common scalar phase by T85. On the vacuum $W$ acts by a matrix $V$ commuting with the full free head Hamiltonian. This allows accidental degeneracies with the excited level. Thus the correct return probability is
$$
 p=\left|\big(\langle\Omega_0|V|\Omega_0\rangle+
                   \langle\Omega_d|V|\Omega_d\rangle\big)/2\right|^2 .
$$

Let $F$ be the equal mixture of the two bare states, dephased between distinct free head energies. For a twofold momentum pair $\pm k$ the block on ground heads has diagonals $1/L$ and off-diagonal magnitude $|\cos(kd)|/L$. At $0$ and, when present, $\pi$ the eigenvalue is $1/L$. On the ground-level vacuum put
$$
 \mu=\frac1L\min\big(\{1\}\cup
       \{1-|\cos(2\pi j d/L)|: 0<j<L/2\}\big).
$$
For $\mu>0$,
$$
 \inf_{|z|=1}\|(U^{\otimes2}-zP^{\otimes2})|_{\mathcal S}\|_{\rm op}
 \ \le\ \min\{2,\sqrt{2(1-\sqrt p)/\mu}\}.
$$
Indeed $\operatorname{Tr}FV$ is the return amplitude apart from the doublet phase. Choose its phase $v$ arbitrarily if zero and equal to the normalized trace value otherwise. Then $\operatorname{Tr} F(V-vI)^\dagger(V-vI)=2(1-\sqrt p)$. Since $F$ dominates $\mu$ times the ground-vacuum projector, the right side bounds $\mu$ times the squared Hilbert–Schmidt error on those inputs, including leakage. Restore the doublet phase to finish. The estimate extends to ancillary inputs by tensoring with identity. It may deteriorate rapidly with ring size. For product trials, telescoping bounds the amplitude error by the sum of the single-trial bounds as long as each ideal input is supported there.

**Exact obstructions.** When $\mu=0$, some standing sine wave vanishes at both ports. Flip its phase only in the empty-carrier vacuum. This symmetry passes the test exactly and leaves a relative minus sign on the one-load space. At $L=6$ the vector $(0,1,1,0,-1,-1)$ works for $d=3$. With $d=1$ instead $\mu=1/12$. Adding one adjacent port can therefore matter even when both clocks report perfect return.

Even for $\mu>0$, the symmetry
$$
 P_s\exp[i s\chi ((N_B+h)\bmod 2)],\qquad s=\pm1,\quad L\chi\in2\pi\mathbb Z
$$
passes every test on this source. $P_s$ shifts one step and $h$ is the head level. The parity vanishes throughout $\mathcal S$ on both copies, since an excited head in this space always accompanies one B. **No number of parallel uses confined to this source reveals the twist.** It persists for any controls that keep the trial in that space. A common phase per input label also cancels on each fixed-occupation block in [T86](exchange-loops.md). To expose a twist one must reach the sector and couple it differently to the interfering paths.

## 2 · A local order test with explicit recoil

Add three distinguishable switches in a common source patch. Each carries a six-state channel $(j,b)$, $j=0,1,2$, $b=0,1$, and an integer counter $r=0,\ldots,C$. The levels are degenerate, with $j+r$ a conserved additive label, for example a finite spin projection up to an offset. This is a model of recoil in a conserved charge. It does not implement mechanical center-of-mass recoil or assume the address $j$ is a spatial coordinate.

At each switch apply a Hadamard to $b$. For $b=0$ stay. For $b=1$ apply phase $e^{i\theta}$ and route
$$
 j'=(j+s)\bmod3,\qquad r'=r+j-j' .
$$
Then apply the second Hadamard. For complete unitarity cycle only the available $j$ at each fixed $j+r$. All populated inputs obey $2\le j+r\le C$, where the full three-cycle is available. There is no wrap of the physical charge $r$. Prepare equal amplitudes for $(0,1,2),(1,2,0),(2,0,1)$ with all bits zero. A three-dimensional Fourier transform on those orders, identity elsewhere, suffices. All orders have one copy of each input, so common unknown channel phases do not matter. This requires control of relative order coherence.

The phase test measures $\Phi=3\theta$ modulo $2\pi$. As an explicit extension, supply one odd-parity marker per switch and apply the residual T85 phase on the routed arm only, so $\theta=s\chi$. An even marker gives a blank. For $L=6,\chi=\pi$ the two loop phases are $0,\pi$ despite identical seed tests. For $L=12,\chi=\pi/6$ the orientations give $\pm\pi/2$. This requires a **controlled** implementation of the residual action after removing the geometric step. A concrete order-two version is a controlled sign for each occupied B and each excited head, local on a patch known to contain the entire marked state. A single immobile marker with the same parity action suffices for the circuit. This probe costs access to an additional sector, a calibrated gate and an independent return path. Neither the controlled operation nor the odd marker can be generated by the unmodified one-load source. Treating the calculated channel phase as a boost of the original T78 lattice would be unjustified.

### Independent counters and a sharp finite-resource bound

First use the **same** normalized initial counter state $R$ for all three orders. The counters can be entangled with one another. Require $r_i=2+n_i$, $n_i\ge0$, $\sum n_i=N$, $C=N+4$. These two guard levels at either edge ensure both orientations work. Read the ordered output channels and ignore the counters. An informative event has one output per group. Its two paths are all-stay and all-shift, with recoil differences the three permutations $d_j$ of $(2,-1,-1)$ for $s=+1$, and their negatives for $s=-1$. Each path has weight $1/8$ before summing orders. The all-shift path changes the sign on odd bit parity.

Define $T_d$ to shift a counter configuration by $d$, compressed to the initial support. For the conditional signed mean assign $(-1)^{\sum b}$ on the informative event and zero otherwise. Direct addition of the two amplitudes for each order gives
$$
 \Pr(\text{informative})=1/4,\quad
 B_s=\tfrac14\operatorname{Re}(e^{i\Phi}\gamma_s),\qquad
 \gamma_s=\tfrac13\sum_j\langle R|T_{s d_j}|R\rangle .
$$
All other outputs have no interfering paths with different phase. In the full ordered data the total variation (TV) for phases $0,\pi$ is $\sum_j|\operatorname{Re}\langle R|T_{s d_j}|R\rangle|/12$.

**Optimality for this source and readout.** The best TV over all order-independent counters with these guard and budget conditions is
$$
 \boxed{\tfrac14\lambda_{\max}(A_N)},\qquad
 A_N=\tfrac16\sum_j (T_{d_j}+T_{d_j}^\dagger).
$$
Indeed taking componentwise absolute amplitudes upper bounds each absolute overlap. The maximum of the resulting quadratic form occurs on a nonnegative top eigenvector, which attains the bound even using the signed mean alone. Convexity covers mixed states. For each fixed direction the shift compresses to disjoint paths of at most $\lfloor N/2\rfloor+1$ vertices, since one coordinate increases by two each step. The top eigenvalue of the symmetrized shift on a path of $m$ vertices is $\cos(\pi/(m+1))$ by its sine eigenvectors. Consequently $\lambda_{\max}(A_N)\le\cos(\pi/(\lfloor N/2\rfloor+2))<1$ at every finite budget.

| Initial excess $N$ | 0 | 2 | 3 | 6 | 9 | 18 |
|---|---:|---:|---:|---:|---:|---:|
| Optimal TV | 0 | .041667 | .083333 | .156034 | .192302 | .229382 |

**Asymptotic cost.** The optimal loss of visibility is of order $N^{-2}$. The path bound already supplies the lower bound on the loss. For the other direction take $m=\lfloor N/3\rfloor$, $k=\lfloor m/3\rfloor$. Use the square of configurations
$$
(m,m,N-2m)+a d_1+b d_2,\qquad -k\le a,b\le k,
$$
where $d_1,d_2$ have their 2 in the first and second coordinates respectively. Every entry is nonnegative since the largest possible decrement is $3k$. Assign normalized product amplitudes proportional to $\sin[\pi(a+k+1)/(2k+2)]\sin[\pi(b+k+1)/(2k+2)]$. Nearest shifts have overlaps $c,c$ for $c=\cos[\pi/(2k+2)]$. The third shift is the negative sum of the first two and has overlap $c^2$. Thus visibility at least $(2c+c^2)/3$ is attainable even without order correlations.

### Change only the source correlation

Prepare $r_i=2-j_i$ **coherently** in each term of the cyclic input. Each switch is now in the fixed-charge subspace $j+r=2$. Three levels per counter suffice. After either route
$$
 r_i'=2-j_i'.
$$
Both paths to each measured output leave exactly the same counter state. Tracing the counters at the end therefore retains the ideal TV **$1/4$**. Tracing or measuring them before the switches would destroy this resource. The control uses the ordered Fourier transform on the combined fixed-charge states. There is no coherence between different total charges and no need for a classical reference for each channel. The local joint preparation, degenerate counters and choice of measured algebra are substantial resources. This is a change of the admissible correlations, outside the previous optimum.

**Calibration.** With the same operating point, apply global loop offsets $0,-\pi/2$ in two separate shots (one third per switch). The two signed means give $4(B_0+iB_{-\pi/2})=e^{i\Phi}\gamma_s$, with any static apparatus phase included. Divide by the corresponding complex blank at the **same** orientation. If each reconstructed complex number has error at most $\delta$ and the true blank magnitude is $b>\delta$, the ratio differs from the ideal unit phase by at most $2\delta/(b-\delta)$, provided the apparatus and visibility agree. A zero blank prevents phase identification. A drift of the order reference is indistinguishable from a loop phase without independent calibration. The code checks both orientations with a .21-radian offset.

## 3 · Two autonomous realizations

**Resolved operations.** Use an extra nearest-neighbor path with five clock states. On its four consecutive edges put the order Fourier gate and then the three independent switches $G_\ell$, with forward blocks $\sqrt{(\ell+1)(4-\ell)}G_\ell/4$ for $\ell=0,\ldots,3$ and their adjoints. Place the registers in one bounded patch, so the first edge touches all three local cells and each subsequent edge touches one. Conjugating by the successive gate products at each clock position gives the free path, equivalent to four spins in their symmetric sector rotating with generator $\sum_i X_i/4$. The norm is one in these units. Starting at zero the completion probability is $\sin^8(t/4)$. All earlier clock outcomes count as failures. At $t=\pi$ the encoded TV per launch is $1/64$ and at $2\pi$ it is $1/4$. The signal later unwrites. The clock is autonomous but the inspection time matters. The code propagates the full $5\cdot6^3=1080$ states in the fixed-charge sector.

**Combined contact with T88.** Carry the charge-encoded registers as degenerate labels of one head. Prepare the order state at the common source, for instance by the same Fourier operation on the source transition and its inverse on the return, or by ready-state preparation. Replace the tagged-output contact by the old conversion tensored with the three independent switches $G=U^{\otimes3}$ and put $G^\dagger$ on reverse conversion. The output tags travel freely and register labels are spectators away from conversion. This is a single enlarged contact acting on all registers in the same patch. It is different hardware from the five-state path.

Write $Q$ for the complete tagged-output sector and let $D=(I-Q)\otimes I+Q\otimes G$. The new static Hamiltonian is $D(H_{\rm T88}\otimes I)D^\dagger$, since all exchange with $Q$ is through the modified contact. This realizes local gates with unchanged contact norm, even if paths enter, leave and re-enter that sector. In particular, any T88 detection projector within $Q$ acting only on the old degrees of freedom has exactly its original probability. The output registers then have the full switched state. A comparator acting at the contact on degenerate internal labels is an assumption. This does not implement an independently moving collision in each of three separated laboratories.

Let $Y$ be the original accepted probability including both signs. Retain the signs, the output orders and one flag for an unaccepted launch. For two loop hypotheses with the same mechanical dynamics the joint TV per launch is exactly $Y$ times the preceding TV. From the [T88](common-source.md) zero-delay run at separation 96 in its units,

| Acceptance | $Y$ | TV per launch with correlated counters |
|---|---:|---:|
| Wide spectral window | $6.213380\times10^{-5}$ | $1.553345\times10^{-5}$ |
| Narrow spectral window | $6.420527\times10^{-6}$ | $1.605132\times10^{-6}$ |
| Specified coherent packet | $4.354191\times10^{-6}$ | $1.088548\times10^{-6}$ |

**A separation between clocks and transport.** At the wider acceptance the original plus and minus records become equally likely at large separation, but the loop test retains nonvanishing contrast. Summing over both clock signs cancels their cross term exactly. On this regular window each arm has a single propagating phase and vanishing remainder (T88), so the sum tends to a strictly positive integral independent of distance. At separations 96 and 192 the predicted wide-window TV agrees within $10^{-12}$ even as the sign imbalance changes sign. Thus a lost clock fringe cannot establish loss of the transported order coherence when the two use distinct records.

The hidden phase can therefore be statistically very expensive even with complete visibility. The spectral window and coherent packet projectors are supplied. The calculation makes no claim that a local timer alone can recognize either window or certify silence. The T88 phase-delay alternatives are different hypotheses from switching the loop phase.

**Checks.** Run **python3 check.py local_loop**. [Code](../simulations/local_loop.py) checks port frames and both orientations, enumerates all order and counter routes for the listed budgets through 9 and diagonalizes the compressed graphs through 18. It checks the correlated case, blank, full path propagation and the combined probability law using [common_source.py](../simulations/common_source.py). Numerical tolerances are internal checks, without certified quadrature errors. No random sampling.

**Context.** See [Burgarth and Maruyama](https://arxiv.org/abs/0903.0612) for access through a small gateway, [Pont et al.](https://arxiv.org/abs/2201.13333) for cyclic interference, [Åberg](https://arxiv.org/abs/1304.1060) for charge-shifting reference operations and [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131) for engineered transfer. The two-port bound, finite recoil optimization and its evasion by a fixed-charge preparation concern these specific operations. No priority claim.

**Next falsifier.** Give the three counters a nondegenerate dispersion and require a single local source to supply their energy. Test whether route-independent recoil can still be arranged while preserving the clock phase and binding. Require an actual probe of the missing sector before interpreting any phase as a change in spatial transport.
