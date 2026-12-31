# T79 · Can a recoiling reference falsify a common dispersion without a distance scale?

**R1k under [A82](../assumptions/).** Use two identical devices, each with two branches, and exchange which copy is loaded. Repeat with equal and opposite recoil. Can their data always be assigned a common squared dispersion by choosing the rest energies and deciding later what the mode labels mean? **No.** In a 128-site [T75](mobile-junction.md) ring, the bare head and an actual bound composite fail a three-mode determinant test. It eliminates *both* rest energies and permits an arbitrary common momentum calibration.

This test still needs reproducibly matched labels and a way to prepare inverse pairs. It derives neither that access nor the labels' spatial meaning. The reference is finite and participates in the recoil. The supplied analyzer couples whole modes. Its backaction is substantial.

## 1 · Two exchange experiments

Write $a(x),b(x)$ for the two branch energies at label $x$. Require an inverse operation with $a(-x)=a(x)$ and likewise for $b$. Set $G=b-a$ and $S=b+a$. Use a fixed reference label $0$. The first copy is the device and the second is the reference. Each row specifies a pair of orthogonal logical states of the **two** copies. Its detuning is the energy of state 1 minus that of state 0.

| Setting | State 0 | State 1 | Detuning |
|---|---|---|---|
| Exchange | $a(x),b(0)$ | $b(x),a(0)$ | $g_x=G(x)-G(0)$ |
| Recoil | $a(0),b(0)$ | $b(x),a(-x)$ | $s_x=S(x)-S(0)$ |

The excitation moves between copies. In the second setting the two copies receive opposite kicks. In the lattice implementation both arms have the same total translation eigenvalue in each row. Omitting the energy of the recoiling reference gives an incorrect $s_x$.

**Hypothesis.** After assigning arbitrary constant energy origins to the two branches, their squared energies differ by a constant on the matched labels. This is necessary if $E_i^2=M_i^2+F(x)$ for common $F$, including any common map $x\mapsto p(x)$ with $F=c^2p^2$. It is weaker than relativistic kinematics. No physical distance, momentum magnitude, or speed enters the following test.

Let $S_0,G_0$ denote the sum and difference at the reference after these assignments. Both observed detunings cancel constant shifts. Expanding the product $SG$ yields the exact consistency condition
$$
 R_x=S_0 g_x+G_0 s_x+g_xs_x=0 .
$$
This linear system is necessary and sufficient for constant squared difference with arbitrary real offsets. Physical positive energies require additional inequalities. In particular:

* If $g_x=0$ but $s_x\ne0$, any independently known nonzero $G_0$ refutes the hypothesis. The empty T75 head with energies $a=1+(1-\cos p)/2,\ b=a+1/4$ has precisely this failure for every nonzero ring mode.
* Even **without** either rest calibration, three labels with $\det[(g_x,s_x,g_xs_x)]\ne0$ suffice. Otherwise the matrix would annihilate $(S_0,G_0,1)^T$. A vanishing determinant alone is inconclusive when the first two columns are dependent. Changing the common energy unit multiplies the determinant by the fourth power of the scale.

The latter witness survives arbitrary relabelings that preserve the experimental matching. If the two branches can redefine labels independently or the exchange implementation contributes undiagnosed path shifts, the test loses this meaning.

## 2 · A fixed finite phase comparison

Supply a degenerate conserved setting register selecting the row, the pair of branches and the kick $k$. Different recoil settings share the same initial two-copy state. They require distinct settings, not independent simultaneous transitions out of that state. The direct sum over the finite menu needs one orthogonal label per setting. Its preparation and retention are resources. The analyzer gates and duration remain fixed. Within each setting the different packet components occupy disjoint blocks.

Start with the two-copy input in state 0 and an independent three-state rail at its first position. On the ordered basis of rail positions $0,1,2$ and logical branches $0,1$, use the static Hamiltonian
$$
 H(d)= I_3\otimes d|1\rangle\langle1|+
 \frac{\pi}{\sqrt2 T}
 \left(|1\rangle\langle0|\otimes B+|2\rangle\langle1|\otimes A+\mathrm{h.c.}\right),\qquad
 B=\frac1{\sqrt2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},
 \quad A=B\,\mathrm{diag}(1,i).
$$
Here $d$ is the actual two-copy detuning. We have removed the initial energy times identity within each mode block. For superpositions the corresponding free phases remain but cancel from the readout. The first link prepares a coherent exchange, the second compares it in a fixed quadrature. The factor $i$ is a supplied phase convention in the couplings. The two logical branches use the same number of loaded copies. No classical oscillating field drives the experiment. Record $+1$ or $-1$ respectively for logical branch 0 or 1 at rail position 2 and zero for every failure to reach that position. Use the **unconditional** average $f(d)$ at inspection time $T$.

**Identification window.** At $d=0$, a change of basis by the successive gates $I,B,AB$ reduces the rail to a scalar chain with perfect transfer at $T$. Its middle probability is $\frac12\sin^2(\pi t/T)$. The two final probabilities are equal. At first order in $d$ the input phase vanishes and the output phase is diagonal in the readout. A middle insertion in the transfer amplitude has weight equal to this middle probability, by perfect transfer and the group law. Its phase shifts the signed fringe with unit slope since the ideal signed response to inserting $\mathrm{diag}(1,e^{-i\theta})$ between $B$ and $A$ is $\sin\theta$. Thus
$$
 f(0)=0,\qquad f'(0)=T/4,\qquad |f''(d)|\le T^2 .
$$
For the bound, subtract $I/2$ from the detuning projector. The resulting perturbation has norm $1/2$, so the interaction-picture commutator on a norm-one observable has norm at most one. The second derivative uses two ordered insertions with factor two over a simplex of area $T^2/2$. Consequently $f$ is strictly increasing for $|d|T\le 0.2$, with slope at least $0.05T$. Duhamel's bound on the state difference gives failure probability at most $(dT/2)^2$ at $T$.

The same indicator is not a lasting record. On resonance the yield is $\sin^4(\pi t/(2T))$, about .98773 at $0.95T$ and $1.05T$, and **zero** at $2T$. There are frequency ambiguities outside the calibration interval too. For $T=1$ numerical signed responses at $d=-5,-3,-1$ are about $-.120,-.360,-.220$. The inversion requires an independent bound on detuning and a supplied inspection window.

**Backaction.** In units $\hbar=1$ the rail coupling has norm $\pi/T$ and the initial energy standard deviation is $\pi/(\sqrt2 T)$ for a sharp mode. For a packet add the variance of its initial free energies to the squared spread. The dynamics conserve the full Hamiltonian. The bare two-copy energy changes by $d$ times the final probability of occupying logical state 1, summed over all rail positions. The interaction holds the opposite mean amount. Dephasing in the joint rail and logical basis removes this interaction expectation, so an external readout must account for that energy. At resonance an initially sharp assignment is exchanged with probability $1/2$. The reference cannot be treated as unchanged. Preparing the two copies and matched modes, inspecting the rail, and resetting the reference are supplied resources. Implementing the logical gates on bound states uses ideal dressing and undressing. This is a test of the spectrum with explicit control, not a local derivation of the instrument.

## 3 · The bound composite rules out even a change of energy origins

Take $a$ to be the empty ground head and $b$ the low bound branch in the block with A and a ground head coupled to B, C and an excited head. This block remains closed when adding the releasing A vertex of [T78](releasing.md). That vertex requires A with an excited head or both B and C with a ground head. Neither occurs here. The vacuum head is also unaffected. The loaded branch includes the interaction and binding energy.

On a periodic ring use momenta $p=2\pi k/N$, with energies as in T75. Put
$$
 h_s(x)=E_A(x)+a(p-x),\quad
 h_p(x,y)=E_B(x)+E_C(y)+a(p-x-y)+1/4 .
$$
Below the two free minima the pole is the unique solution of
$$
 (33/20)^2 \left\langle(h_s-E)^{-1}\right\rangle
 \left\langle(h_p-E)^{-1}\right\rangle=1
$$
with uniform discrete averages. Both factors increase strictly from zero and at least one diverges at the first free level. This follows by eliminating the two contact amplitudes. The script checks both components of the reconstructed eigenvector against the full block.

[Lean](../formal-proofs/ObserverGravity/FilterMotion.lean) checks the balance and determinant implications with denominators cleared. The sign of the physical determinant is checked separately.

**Integer certificate.** At $N=128$ and indices $k=4,8,12$ in that order, [ramsey_motion.py](../simulations/ramsey_motion.py) proves
$$
 -241\cdot10^{-12}<\det[(g_k,s_k,g_ks_k)]<-240\cdot10^{-12}.
$$
All six detunings satisfy $|d|<0.2$. The certificate recursively brackets cosines by the half-angle identity, reflection and integer square roots. In energy units scaled by $4\cdot10^{13}$, floating estimates merely nominate brackets of radius 400 around each proposed integer center. Directed integer division bounds each positive reciprocal. Integer products verify the secular sign on both sides of every pole and enclose all six determinant terms. This statement is exact for the box, without an extrapolation to infinite volume or a demand for independently known masses. The small determinant is a poor target for noisy estimation. Exact arithmetic is not a precision claim about the meter.

**Finite-volume checks.** At $N=128$ the bound energy goes from 1.930394449 at rest to 1.972643240 at $k=10$. The values agree at fixed angle on doubling the ring to the displayed digits. At rest the eigenstate has about .03533 weight in the B,C sector and only .24808 squared overlap with a bare A placed at the head. A bare local insertion would miss much of the target state. At $p=2\pi/64$ the composite squared-speed proxy $[b(p)^2-b(0)^2]/p^2$ is .68399 against the bare head's limiting .5. This proxy uses the supplied momentum label and differs from the origin-independent test above.

## 4 · Packets, control models and information per trial

Run **python3 check.py ramsey_motion**. The finite calculation uses $T=1$, $N=128$, $k=10$. Give both copies correlated mode spread $r=-2,\ldots,2$ with weights $(1,4,6,4,1)/16$. In the exchange row use input labels $(k+r,r)$ and exchange the loading in place. In the recoil row use $(r,-r)$ with output $(k+r,-k-r)$. Total momentum is conserved in each case. Every $r$ evolves in an orthogonal block, so the readout averages $f$ over detunings $g_{k+r}-g_r$ or $s_{k+r}-s_r$. All fall in the identification window.

Invert the mean signed response of each row through the **same** $f$. For a distribution of detunings in this window the inverse lies between their extrema, and its difference from their mean is at most $T^2\mathrm{Var}(d)/(2\min f')$ by Taylor's theorem. An additional bias arises from evaluating averaged detunings instead of the central label. Here we use the known microscopic $S_0,G_0$ in $R$ to expose both effects.

| Pair | Sharp $g$ | Sharp $s$ | Sharp $R$ | Packet-inferred $R$ |
|---|---:|---:|---:|---:|
| Bare and excited head | 0 | .118079 | .029520 | .029492 |
| Bare and bound A | −.016791 | .101288 | .043334 | .043406 |
| Excited hopping tuned as in T77 | −.011808 | .106271 | −.001255 | −.001244 |
| Imposed common dispersion | −.011230 | .105823 | 0 | .000075 |

The common control uses $E_i^2=M_i^2+p^2/2$ with rest energies 1 and 1.25. A finite-width packet can fake a small violation. The tuned control keeps the bare head dispersion and changes only the excitation hopping. Neither control derives a symmetry.

For the bound packet the exchange and recoil yields are .999986 and .999489, yet their mean signed signals are only −.004181 and .025494. For an equal-prior binary experiment comparing the empty/excited head pair against the common control in the exchange row, guess the original for outcome $+1$ and the control for $-1$. Yield is .999997, probability of a correct record per launch .500697 and accuracy given a record .500699. A high transfer probability gives very little single-shot resolving power. For independent repetitions, Hoeffding's bound for outcomes in $[-1,1]$ gives error probability at most $2\exp(-n\epsilon^2/2)$ for estimating one contrast within $\epsilon$. About 3.8 million repetitions per hypothesis suffice by this conservative bound at 95% confidence for an error tolerance of .0014. This does not certify the much smaller determinant in a finite experiment.

[Smith and Ahmadi](https://arxiv.org/abs/1904.12390) compare quantum clocks with momentum spread in a relativistic setting. [Zych and Brukner](https://arxiv.org/abs/1502.00971) distinguish rest, inertial and gravitational contributions of internal energy. The narrower result here is a recoil comparison that removes arbitrary energy origins and a finite interacting counterexample with an explicit readout. No priority claim. Next test the determinant when copies can use only local coincidence gates and must obtain the matching and inverse labels from records.
