# T68 · A finite local reader for a dynamical Gauss flux

**R1h/R3h under [A71](../assumptions/).** Can a finite clock collect a charge bit from a closed cut while a noncommuting magnetic field evolves? The following time-independent, gauge-invariant construction works for **every** field state with enclosed charge $Q=0$ or $1$ and no charge transport through the cut. At its return it copies the bit and leaves the source and field in their freely evolved state in each sector. The battery has a hard finite capacity. The construction requires an engineered local modification of the magnetic energy. Without that modification even the one-plaquette experiment can fail badly.

The field is allowed to evolve throughout. Static charge sectors are inputs. No direct operation on the enclosed matter or the compensating charge occurs. For arbitrary integer charges the same bit is parity. No total-energy record follows.

## 1 · Where a sequential flux reading can fail

On a finite open cubic graph take oriented links $e$, canonical noncompact variables $[A_e,E_f]=i\delta_{ef}$ and plaquette incidence $C_{pe}$ with $B_p=\sum_e C_{pe} A_e$. Set $\hbar=1$, use unit charge and choose field and energy units so that

$$
H=H_{\rm rest}+\sum_p V(B_p),\qquad V(b)=b^2/2.
$$

Here $H_{\rm rest}$ includes $\sum_e E_e^2/2$, may include gauge-covariant hopping of matter on either side of the cut, and commutes with each crossing $E_e$. Work on physical states with outgoing divergence equal to charge, using reduced coordinates after solving the linear constraints for the noncompact field. Only gauge-invariant operators in the construction have to act on this space. Assume self-adjoint, semibounded $H$ in the fixed finite box, for example quadratic gauge dynamics with bounded matter hopping. The compensating charge lies outside.

Let $\sigma_e$ be the inside indicator at the tail minus that at the head. On the physical space

$$
\sum_e \sigma_e E_e=Q,\qquad C\sigma=0 .
$$

At a single instant multiplying the electric phases $e^{-i\pi\sigma_e E_e}$ gives $(-1)^Q$. But the first factor alone translates the magnetic field. Free evolution between factors generally changes the result. It is insufficient to multiply equal-time Gauss identities as if all links were sampled simultaneously.

## 2 · An autonomous scan

Use a neutral mobile qubit $z$, a degenerate memory at home and a length-$M$ path clock with positions $j=0,\ldots,M$. Route the clock around the surface by nearest-neighbor moves, returning home. Visiting the same site twice uses distinct clock states. Realize this as a single token on a finite rail, with its polarization carrying $z$. At each plaquette touching the cut supply a neutral five-state register $r_p$ with values $-2,\ldots,2$, initialized in zero. Call these registers flags. All starting apparatus registers are in a product state, apart from the single-token restriction. No pre-entanglement with the field is used.

Each step is a unitary $U_j$ accompanying the clock hop $j\to j+1$.

1. Start with $z=0$ and apply a Hadamard at home.
2. At each crossing link, once only, multiply by $e^{-i\pi z\sigma_e E_e}$ and increment every incident $r_p$ by $z C_{pe}\sigma_e$ modulo five. Implement both operations on the same hop. Use identity steps for travel.
3. After returning home apply a Hadamard, copy $z$ into the blank memory by a controlled bit flip, then optionally traverse idle positions at home.

All interactions have bounded spatial range at fixed dimension. Multi-register gates on a link and its incident plaquettes are allowed. $E_e$, $B_p$ and the neutral registers commute with gauge transformations. During a partial scan each flag in arm $z$ equals $z(C\sigma^{(j)})_p$ where $\sigma^{(j)}$ retains only processed links. This is in $[-2,2]$ since a square has at most four contributions of magnitude one with zero total. No wraparound occurs on the initialized path. All flags return to zero before the final Hadamard. This local cancellation removes the stored path information without a remote reset.

**Energy and timing.** Lock clock position $j$ to battery level $M-j$ with common energy spacing $W/M>0$. Both ride on the token. Extend the forward clock hop by the corresponding battery lowering and include its adjoint. The battery starts full and never leaves $[0,W]$. On the invariant path the sum of clock and battery energies is $W$. Write the full restricted Hamiltonian as

$$
\mathcal H=W+J+H_{\rm rest}+\sum_p V(B_p-\pi r_p)
+\sum_{j=0}^{M-1} b_j\left(|j+1\rangle\langle j|\otimes U_j+
 |j\rangle\langle j+1|\otimes U_j^\dagger\right),
\qquad b_j=\frac{J}{M}\sqrt{(j+1)(M-j)},\quad J>0.
$$

The register in $V$ acts diagonally. These terms remain present even while the token is elsewhere. The hopping norm is $J$ by unitary removal of the step operators along the path. The added $J$ offsets the bottom of the hopping spectrum. The entire Hamiltonian conserves its own energy. The battery funds the internal clock ladder. It is **not** a claim that each bare field-energy measurement during the scan costs at most $W$. The latter distinction is important for a noncompact oscillator.

## 3 · Why the loaded clock still transfers perfectly

Let $D_j$ be the isometry that appends the ready flags and applies all steps through arrival at $j$ to arbitrary inputs of the field, mobile qubit and memory. On either interferometer arm the accumulated link phase conjugates $B_p$ to $B_p-\pi z(C\sigma^{(j)})_p$. Consequently

$$
\left(H_{\rm rest}+\sum_p V(B_p-\pi r_p)\right)D_j=D_j H,\qquad
U_jD_j=D_{j+1}.
$$

This identity also holds after the Hadamards and copy since the full phase commutes with $H$. It follows by unitary conjugation on each arm, including the Hamiltonian domain. In the finite box each diagonal flag block of the magnetic term plus electric energy can be defined by its closed semibounded form. The hopping perturbation is bounded.

In the embedded path basis the evolution factors exactly into free field evolution and a clock matrix with off-diagonals $b_j$. That matrix is $(2J/M)S_x$ in the spin-$M/2$ representation. Equivalently rotate $M$ independent spins starting down in their symmetric subspace. Thus the clock position law at time $t$ is binomial with parameters $M,\sin^2(Jt/M)$. At

$$
T=\frac{\pi M}{2J}
$$

the token is at the last position with probability one. The phase accumulated in arm 1 is $(-1)^Q$. Up to a common phase the final state of an initial fixed-charge vector $\psi_Q$ is

$$
|M\rangle |0\rangle_{\rm battery}\,
|Q\rangle_z |Q\rangle_{\rm memory}\,|0\cdots0\rangle_{\rm flags}
\otimes e^{-iHT}\psi_Q .
$$

This is nondemolition within a charge sector, even for a nonstationary state or an input entangled with an untouched reference. For a superposition of sectors the two records become entangled with charge. Ignoring them dephases the alternatives. A second reader can recover the same charge. Measurements of the bare field in mid-scan need not give the free state.

**When to read.** If the copy is complete by step $m_0$ then every clock position $j\ge m_0$ already has this correct bit. A local returned-token test including the idle rail at home can herald completion. For $M\ge4m_0$, times $T/2\le t\le3T/2$ have failure probability at most $e^{-M/8}$ by the binomial lower-tail bound. The unconditional field trace distance from free evolution in a fixed charge sector is at most this failure probability because different clock positions are orthogonal. This timing window requires no externally scheduled pulses. An initial ready state, interaction strengths and a final observation are supplied. The finite reversible clock eventually uncomputes the record. It supplies neither a permanent latch nor an explanation of time itself.

## 4 · Resources and noise

**Transient energy.** In a fixed sector the initial total energy expectation is $W+J+\langle H\rangle$ and its variance is $\operatorname{Var}H+J^2/M$. The second term is the first clock coupling squared. At the return the entire battery energy is in the clock ladder. The stored interaction on the intervening plaquettes cancels the transient shift in bare magnetic energy. For Maxwell $V$, on a prefix arm the bare change relative to free evolution at that time is

$$
\pi\sum_p r_p\langle B_p\rangle_{\rm free}
+\tfrac{\pi^2}{2}\sum_p r_p^2.
$$

For uniformly bounded local magnetic second moments the mean change is $O(F)$ where $F$ is the number of nonzero flags. The difference of the two quadratic magnetic operators is unbounded. A strictly bounded *actuator* is possible with one change of model. Use $V(b)=\sqrt{1+b^2}-1$, retaining the quadratic small-field law and a noncompact link. The same proof is exact and the change of each plaquette Hamiltonian is bounded in norm by $\pi |r_p|$. One can also use a compact rotor with $V=1-\cos B$ and a hard electric cutoff, as in §5. Neither a bounded change of Hamiltonian nor a battery with bounded spectrum gives a deterministic bound on two-time bare work for the original Maxwell field. The construction does not commute with the uncoupled energy and does not circumvent [T65 §5](charge-crossing.md).

**Scaling.** For a cube of side $R$ in fixed $d\ge2$ there are $N=2dR^{d-1}$ outward links. Scan each face in rows and use local routing between rows and faces. Even backtracking across a row to start the next costs only $O(R)$ per row. Connecting a fixed number of faces adds $O(R)$ steps. This gives $M=O(N)$ and return time $O(N/J)$ with $O(N)$ flags. The clock and battery have $M+1$ levels each, so fixed capacity uses spacing $W/M$. At fixed spacing the capacity grows linearly. Only plaquettes at the edge of a scanned face or the current partial rows can have nonzero flag. For lexicographic row order the prefix on a face is a union of at most $d-1$ boxes of side at most $R$. Its boundary has order at most $R^{d-2}$. Thus $F=O(R^{d-2})$ for this serial scan. On the initialized path this bounds the number of simultaneous magnetic adjustments, including in each branch of a clock superposition. The number of installed interactions still scales with the entire cut.

**Errors.** If the phase uses $\sigma_e E_e+\delta_e$ instead of $\sigma_e E_e$ with a fixed offset per contact, the magnetic compensation remains exact. The error probability is $\sin^2(\pi\sum_e\delta_e/2)$. For independent Gaussian offsets of variance $s^2$ and mean zero, the average is

$$
P_{\rm wrong}=\tfrac12(1-e^{-\pi^2Ns^2/2}).
$$

This protocol needs $Ns^2\to0$ for asymptotically perfect reliability under these errors. A common offset gives a coherent sum $N\delta$ and can fail earlier. Independent offset noise is different from measuring every link and estimating a flux from those classical data. Removing a link without changing anything else can leave a residual flag revealing the interferometer arm. If the remaining processed cut has nonzero curl, the final bit is then fair. This is a failure of this instrument. It is no optimality claim for other incomplete-cut experiments. For a fixed bounded Hamiltonian calibration perturbation of norm $\eta$ the vector error at return is at most $\eta T$ by Duhamel. This last estimate does not cover an unbounded Maxwell gain error.

### Repeated weak scans at fixed link imprecision

Keep the qubit coherent for $K$ complete circuits before its final Hadamard. Use phase angle $\pi/K$ on every contact and magnetic potential $V(B_p-\pi r_p/K)$ throughout. A completed circuit has zero flags and contributes $e^{-i\pi zQ/K}$, commuting with subsequent free evolution. The same path construction now uses $M=O(KN)$ steps. Fresh independent additive offsets of variance $s^2$ at each visit, **in field units before multiplication by the angle**, give

$$
P_{\rm wrong}(K)=\tfrac12(1-e^{-\pi^2Ns^2/(2K)}).
$$

Thus $K/N\to\infty$ repairs fixed nonzero link imprecision within this model. One implementation assigns separately calibrated static errors to different clock edges, including successive visits to the same physical location. This requires extra local clock states. A fixed per-link calibration error reused every lap has exactly the single-pass error law. Noise of fixed size in the applied angle itself is also outside the improvement. This experiment assumes stable charge and qubit phase throughout a growing acquisition time. It does not refute a single-snapshot obstruction.

There is a matching lower bound for a restricted family. Allow $m$ contacts on the same $N$ cut links, each encoding one signed electric phase of arbitrary real angle $\theta_j$ on the same interferometer arm. Require perfect noiseless readout by the final Hadamard. Assume the phase after compensating free evolution is exactly the product of those phases, with no other information channel or entangled input. The accumulated angle on each cut link must be an odd multiple of $\pi$ up to orientation. Indeed, a physical classical electric configuration with one unit of flux along a path from inside to outside crossing only that link is admissible on a cut with connected sides. In the noncompact reduced Hilbert space the desired phase identity on every input holds almost everywhere on the affine electric space, hence everywhere by continuity. The binary signal on each of these configurations forces the angle condition. With fresh independent Gaussian offsets the phase variance therefore satisfies

$$
s^2\sum_j\theta_j^2\ge s^2\frac{(\sum_j|\theta_j|)^2}{m}
\ge \frac{\pi^2s^2N^2}{m}.
$$

Equal weak passes attain this bound at $m=KN$. For fixed $s>0$ the threshold for vanishing average error in this serial phase family is $m/N^2\to\infty$. For $N=1000$ and $s=.02$ the predicted error drops from .43054 on one circuit to .000986 on 1000 circuits. The price is time, clock resolution and independent hardware errors. Parallel devices, general feedback and encoding the outcome in additional channels are separate questions.

## 5 · One plaquette with matter

Use the oriented square $A\to B\to C\to D\to A$. Inside are two matter sites $A,B$, with occupations $a,Q-a$ for $a=0,\ldots,Q$ and $Q=0,1$. Site $C$ holds the compensating charge $-Q$, site $D$ is neutral. All electric configurations solving Gauss's law have the form

$$
(E_{AB},E_{BC},E_{CD},E_{DA})=(\lambda+a,\lambda+Q,\lambda,\lambda).
$$

Thus $E_{BC}-E_{DA}=Q$. The reader uses only these two links and the adjustable plaquette term. The loop variable $\lambda$ fluctuates and $B=i\partial_\lambda$ in reduced coordinates. Allow hopping between the matter sites of amplitude $-.37$, changing $a$ and $E_{AB}$ together. The magnetic term does not commute with the two sampled link fields. The first processed link sets the plaquette flag, the second cancels it. The seven active hops are a Hadamard at $C$, a contact with $BC$, transit to $D$, a contact with $DA$, transit to $C$, a Hadamard and a memory copy. Three idle hops at home give $M=10$. Only the exact readout time, not the padded-window bound, is used for this small example.

**Independent calculation.** Run **python3 check.py flux_reader** with [flux_reader.py](../simulations/flux_reader.py). It evolves the full initialized rail, qubit, memory, flag and constrained field by sparse matrix exponentiation with $J=1,W=1.5$, $T=5\pi$. The code subtracts the constant $J$ throughout, shifting the energy origin and a common phase. Use $\lambda=kh$ with hard $|E_e|\le2$ on every link, and the magnetic difference operator $(2-S_h-S_h^\dagger)/(2h^2)$ where $S_h$ raises $\lambda$ by $h$ with zero extension. The forward shift gets phase $e^{-i\pi r h}$. At $h=1$ this is the hard-truncated compact rotor. Smaller $h$ give finite differences for the noncompact loop with retained cutoff. The field Hamiltonian in these finite tests lies between $-.37$ and $8+2/h^2+.37$ in energy units. Bare field energies are then spectrally bounded as well. The initial field state is an equal superposition of the two lowest levels with first components positive and relative phase $i$. Clean success projects jointly onto the returned head with correct bit, correct memory, reset flag and exact freely evolved field.

| Charge | $h$ | Clean success | Without magnetic adjustment | Missing second contact, bit accuracy |
|---|---:|---:|---:|---:|
| 0 | 1 | 1 | .94535 | .5 |
| 1 | 1 | 1 | .27230 | .5 |
| 0 | .5 | 1 | .39426 | .5 |
| 1 | .5 | 1 | .33006 | .5 |
| 0 | .25 | 1 | .40907 | .5 |
| 1 | .25 | 1 | .33451 | .5 |

The successful runs check the target vector and middle-time position law to $10^{-9}$, mean total energy to $10^{-8}$ and the prefix conjugations to $10^{-10}$. Tests with a .05 offset on each contact give .975528 bit accuracy. Three-pass runs ($M=18$) check the exact transfer at zero error and .996057 accuracy for six offsets summing to .12. The script also counts active plaquettes for cubic cuts in dimensions 2–5. No random seed or infinite-cutoff extrapolation enters the exact construction. The failure probabilities in the unadjusted column are finite examples only.

**Limit on energy detection.** Even the field's own excited loop states in sector $Q=0$ return the same bit as its vacuum. A neutral charge-preserving interaction confined inside the cut can change the energies and free dynamics while the proof still returns precisely the original charge bit. This reader tests the specific flux, not every observable in the exterior.

**Context.** The clock uses a circuit written onto a path and the [engineered spin chain of Christandl et al.](https://arxiv.org/abs/quant-ph/0309131). Compare [Zohar's local measurement of gauge operators](https://arxiv.org/abs/1911.11156) and [dispersive probes of gauge strings](https://arxiv.org/abs/1512.06565). The calculation here combines those kinds of ingredients with finite prefix registers to cancel the magnetic response during a scan. No novelty priority or formal proof of the quantum evolution is claimed. The next test is a crossing current or a control restriction excluding direct modification of magnetic terms.
