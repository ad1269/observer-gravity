# T72 · An autonomous counter sees imports and misses stored energy

**P01d and P09d.11 under [A75](../assumptions/).** Two laboratories end with exactly the same excited target. In one, a battery inside supplied the energy. In the other, neutral carriers came in from outside. Can a detector restricted to the cut recover the difference with one calibration? **Yes** for a single resonant port. It even counts the binding correction and a magnetic contribution when those are paid through the port. In the same device a blind offset survives every permitted boundary history. We compute exactly how much of the full generator becomes identifiable when the observer can also operate the switch clock.

The distinction matters for gravity. A book of transfers needs an initial balance. Nothing here forces nature to initialize that balance or route every process through a standard port.

## 1 · What one calibration can force

Work in units with $\hbar=1$. A module has simultaneous labels $(E_x,Q_x)$ for energy and a proposed additional charge. At a small port labels are $(e_i,q_i)$, with $q_i-q_j=\gamma(e_i-e_j)$ on its transitions. This needs only one nonzero calibration for a two-level port. Include work storage and any changing interaction energy in the module or port. Assume the energies add at these comparisons. Consider any family of energy-conserving contacts with matrix elements $U_{yj,xi}$. Join $x$ and $y$ when one such element is nonzero in either direction.

**Criterion.** A diagonal additive charge with the stated calibration is conserved by all contacts if and only if
$$
D_x=Q_x-\gamma E_x
$$
is constant on each component. Indeed on each nonzero entry $E_y-E_x=e_i-e_j$, so $Q_y-Q_x+q_j-q_i=D_y-D_x$. Thus a connected graph and an anchored vacuum force the same charge per energy on every participating gap. For general Hermitian $Q$ the exact version is that $(Q-\gamma H)\otimes I$ commutes with every allowed contact, for port operator $q=\gamma h+cI$. A nontrivial commutant can keep extra charges. Connectivity in a chosen basis alone does not settle that case.

If energy and charge commutator entries are bounded respectively by $\eta_E,\eta_Q$, keep edges witnessed by $|U_{yj,xi}|\ge a>0$. Along a path of length $\ell$,
$$
 |D_y-D_x|\le\ell(\eta_Q+|\gamma|\eta_E)/a .
$$
Subtract the commutator entries before dividing. A small but nonzero transition need not provide a well-conditioned calibration. An independent species count in a disconnected component breaks the conclusion exactly. The integer reductions are in [Transfer.lean](../formal-proofs/ObserverGravity/Transfer.lean).

This is a constraint on a *candidate* conserved quantity. For a concrete readout we next build a physical meter on the contacts themselves. [T73](bounded-exchange.md) tests what happens when the gaps are incommensurate.

## 2 · One fixed device

The outside has five unit-gap donor slots $S_i$. Immediately inside are five empty unit-gap receiver slots $C_i$, a reserve $B$ with levels $0,\ldots,5$, a degenerate route flag and a target. Everything fits in two adjacent cells. The neutral carrier is a mobile excitation exchanged between two slots. A degenerate meter $Z$ on the boundary has positions $-5,\ldots,5$ and starts at zero. No link carries electric charge. The detector couples only to the slots. No operation at the detector queries the target Hamiltonian.

**Physical target.** Use a reference atom of gap one, an interacting pair of spins and a truncated gauge loop, with the three Hamiltonians added. Write $n=|1\rangle\langle1|$ and $\sigma^+=|1\rangle\langle0|$. For the pair use
$$
 H_D=3(n_1+n_2)-(\sigma_1^+\sigma_2^-+\sigma_1^-\sigma_2^+)-n_1n_2 .
$$
The single-excitation symmetric and antisymmetric states have energies 2 and 4. The double occupation costs 5, including its $-1$ interaction. For an oriented square restrict to equal circulating electric fields $\lambda=0,1$ on each edge. Both have zero divergence. With $S$ raising the loop by one and zero at the cutoff, take
$$
 H_F=\tfrac9{20}\sum_{e=1}^{4} E_e^2-\tfrac65(S+S^\dagger)+\tfrac35 I
 =\tfrac15\begin{pmatrix}3&-6\\-6&12\end{pmatrix}.
$$
The eigenvectors are $(2,1)/\sqrt5$ and $(-1,2)/\sqrt5$. Promoting the loop costs $3=1.08+1.92$ in electric and magnetic increments. This is a two-state regulator. No continuum field limit is used. Restrict the target to six states $t_k$ of energies $k=0,\ldots,5$ by exciting just one of the three systems at a time, using the atom at 1, pair at 2,4,5 and loop at 3. The converter acts trivially on unused orthogonal states.

**Contacts.** Write $w_k=1^k0^{5-k}$. For each $i$ apply the same local transpositions
$$
 |1,0,z\rangle_{S_i C_i Z}\longleftrightarrow |0,1,z+1\rangle_{S_i C_i Z},
 \qquad -5\le z<5 .
$$
Everything else is fixed. The detector changes by one per elementary swap, a single calibration. The sixth contact lies inside and exchanges the following pairs for $k=1,\ldots,5$, in the order $(C,B,T,\mathrm{flag})$,
$$
\begin{aligned}
(w_k,0,t_0,0)&\longleftrightarrow(w_0,0,t_k,0),\\
(w_0,k,t_0,0)&\longleftrightarrow(w_0,0,t_k,1).
\end{aligned}
$$
These pairs are disjoint. The flag retains the source alternative to preserve unitarity. It is inaccessible to the boundary. The converter is a deliberately engineered, resonant many-body interaction inside one cell. It depends on the target's eigenstates. The same hardware serves every input. Changing the target's spectrum without retuning the conversion generally breaks the exchange.

Let $A=\sum_i n_{C_i}+B+H_T$, $O=\sum_i n_{S_i}$ and $H_0=A+O$. Every gate $U_j$ preserves $H_0$, $A-Z$ and $O+Z$ by direct inspection, including blocked meter endpoints. The latter two conservation laws follow from the individual transpositions. No divergence constraint for $H_0$ is imposed.

## 3 · Physical clock and transfer

Use $M=6$ hops and a battery locked to a clock as in [T68](flux-reader.md). Position $j$ has clock energy $jW/M$ and battery energy $(M-j)W/M$. On that subspace the full time-independent Hamiltonian is
$$
\mathcal H=H_0+W+J+K,\qquad
K=\frac{J}{M}\sum_{j=0}^{M-1}\sqrt{(j+1)(M-j)}
\left(|j+1\rangle\langle j|\otimes U_j+\mathrm{h.c.}\right).
$$
Here $J>0$. The controller sits at the interface. Conjugating by the prefixes $L_j=U_{j-1}\cdots U_0$ strips the gates from $K$, yielding $(2J/M)S_x$ for spin $M/2$. The three charges above commute with $\mathcal H$. At $T=\pi M/(2J)$ the clock reaches $M$ exactly and has consumed the battery capacity $W$. At either sharp endpoint the mean of $K$ is zero and its variance is $J^2/M$. Indeed for any input at clock zero its mean stays zero, since $[K,\mathcal H]=0$. The hopping operator has norm $J$ and remains present. The position switch has finished acting at the readout, with no uncoupling pulse. The finite clock will reverse. A claim of permanent disconnection or identically zero switching energy would be stronger.

Starting with buffer, atom, pair, loop, flag and meter in their specified blank states gives the following changes at the return. The entry $k$ may be any of 1 through 5.

| Preparation | Final target | $\Delta B$ | $\Delta O$ | $\Delta A$ | Meter |
|---|---|---:|---:|---:|---:|
| Outside $w_k$, reserve empty | $t_k$ | 0 | $-k$ | $k$ | $k$ |
| Outside empty, reserve at $k$ | $t_k$ | $-k$ | 0 | 0 | 0 |
| Both empty | $t_0$ | 0 | 0 | 0 | 0 |

The buffer and outside slots end empty. Include the outside donor in the enclosing region and its net change is zero in every case, also when including the clock and its battery together. With an arbitrary shell the difference of the two inward totals is the change stored in the shell, given local continuity. A bypass slot exchanging the same energy without the meter leaves the counter unchanged. The instrument only measures the designated port.

For an initially sharp $A=a$ the output is supported on $A-Z=a$. Alternatives of different net transfer become orthogonal in the memory. Erasing or ignoring that record cannot in general restore interference. For initial coherences across different $a$ we have a conserved operator identity and a mean balance. There is no claim of an undisturbing classical joint distribution of initial and final energies. Compare [Levitov, Lee and Lesovik](https://arxiv.org/abs/cond-mat/9607137), [Roncaglia et al.](https://arxiv.org/abs/1409.3812) and [Perarnau-Llobet et al.](https://arxiv.org/abs/1606.08368).

## 4 · P01d, exact ambiguity including the switch

For each of the eleven entrance data states $v$ in the table, allow the whole invariant path span of $|j\rangle L_jv$. Take all density matrices on their direct sum. This is a larger preparation class than a single ready clock. In prefix coordinates the generator is $W+J+k+(2J/M)S_x$ in each such block with $0\le k\le5$. Define ambiguity as the largest difference in mean **total** energy consistent with the same measurement statistics, as in [T01](README.md).

**One passive snapshot.** Grant arbitrary joint observations of the outside slots and meter, and clock position, diagonal in the locked rail basis. No coherent access across clock positions. The ambiguity is exactly $5+2J$, the entire spectral diameter. Use the empty path and the internally funded $k=5$ path. In the former take the minimum spin state and in the latter the maximum. The position amplitudes in prefix coordinates are
$$
 c_j^\pm=(\pm 1)^j\,2^{-M/2}\sqrt{\binom Mj}.
$$
Both are stationary, have the same position probabilities, empty exterior and zero meter throughout. Even independently sampled passive snapshots at arbitrary times agree. Access to an off-diagonal clock and battery matrix element could distinguish the signs immediately. No conclusion about arbitrary sequential measurements follows from this pair.

**One extra clock operation.** In an independent run allow a phase kick $e^{-i\pi D/2}$ with $D=j-M/2$ on the locked clock. Wait $T/2$ and read position. In prefix coordinates $D=S_z$. The free rotation takes the Heisenberg observable $S_z$ to $S_y$ and the kick takes $S_y$ to $S_x$. Thus $(2J/M)\langle D_{\rm out}\rangle$ equals the *input* mean of $K$. This holds for every state in the preparation class. The extra experiment is externally timed. The kick can change the mean energy by up to $2J$ and is not a free autonomous operation in §3. Its timing error $\delta t$ changes the inferred energy by at most $2J^2|\delta t|/M$ from the spin commutator.

Now the ambiguity is exactly 5. The upper bound follows from $0\le H_0\le5$ on this code. To attain it use the **same** spin state on both empty and internally funded paths. In fact they agree under any sequence of boundary interventions acting on the outside and meter and block diagonal in clock position, including the kick, ancillary controls and classical feedback. To prove this, conjugate by the last conversion controlled on position $M$. It removes just the last conversion from the autonomous Hamiltonian, since the gate is an energy-preserving involution. It commutes with every indicated intervention. In these coordinates the reserve, target and flag evolve independently and the two preparations differ only there. The same argument gives ambiguity 5 on the smaller entrance class with clock fixed at zero, even without a kick, since the expectation of $K$ there is fixed at zero. This is an extension of [P01](../open-problems/P01.md) with explicitly different access assumptions.

## 5 · Implications for a boundary law

There is a tempting shortcut. Restrict to histories started with $A=Z=0$. In their invariant subspace the meter really is $A$ at all times. This follows from the conserved offset. It is a history-selected code, with a real paid contact that implements the relation. On the enlarged preparation class the operator $A-Z$ has several sectors. A ground-to-excited interior operation that leaves the meter alone changes the offset. A transition preserving a fixed offset while raising $A$ must act on the boundary too. Converting an internal battery can keep both $A$ and $Z$ unchanged. This illustrates the [T69 §2](neutral-energy.md) obstruction without relying on compression alone. See also [Marolf](https://arxiv.org/abs/1409.2509).

Even on the zero-offset code the counter misses $K$ and the outside energy. There is no derivation of a total Hamiltonian supported on the boundary. A spectator clock of gap $\omega>0$ arbitrarily far inside, absent from the gates, has exactly that unsuppressed gap and leaves every meter reading unchanged. A decoupled ranging channel also has zero change in return time at every load, failing the nonzero delay test in [T59](boundary-load.md). Those controls prevent interpreting the counter as a gravitational field. No spatial metric, constraint algebra, or independence of the matter and controller clocks follows.

## 6 · Checks and prior work

Run **python3 check.py boundary_counter**. [boundary_counter.py](../simulations/boundary_counter.py) checks the target states in the physical 16-dimensional space, closes the entrance data under every contact independently of clock position, and exponentiates the resulting 910-dimensional sparse Hamiltonian. For $J=1,W=1.5$, return is at $3\pi$. All eleven returned state vectors agree with their specified complex targets within $2\times10^{-10}$. The script also checks the binomial midpoint, energy, meter balance, stationary witnesses and phase intervention. These are deterministic finite tests. [Transfer.lean](../formal-proofs/ObserverGravity/Transfer.lean) checks finite component, error, continuity and two-battery identities only.

Counting transport, resonant batteries and clocked circuits have extensive prior art. Compare [Skrzypczyk, Short and Popescu](https://arxiv.org/abs/1307.1558) and [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131). The point here is an exact comparison of net transfer, switch energy and hidden initial energy in one dynamical example. No claim of priority.
