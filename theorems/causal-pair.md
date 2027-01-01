# T101 · Can a meter of the full local energy identify causal integration?

**[A104](../assumptions/).** Take two adjacent bits as a candidate system. Specify all four computational-basis interventions, a fixed tick $\tau>0$ and parallel readout. Can the reduced history of a scalar meter coupled to the block Hamiltonian determine the pair’s IIT 4.0 system integrated information $\varphi_s$? **No** in the class below, even given a separate meter history for each intervention. A third bit in the same local block makes the energy comparison work. The result concerns an auxiliary contact that can sit on a 1D line. It does not estimate consciousness in the travelling observer.

## Exact cut calculation

Compare HOLD, $(a,b)\mapsto(a,b)$, with SWAP, $(a,b)\mapsto(b,a)$. Their histories agree from 00, while intervention 01 distinguishes them. For the two classical Markov units, both maps are permutations. Under uniform independent interventions each present state selects one past and one future with probability one, against a baseline of $1/4$. Intrinsic cause and effect information are each 2 ibits.

Apply [Albantakis et al., IIT 4.0 (2023), Eqs. 14–23 and the tie rule following Eq. 23](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011465). Replace each cut input by an independent fair bit. For every state, the selected predecessor-to-present and present-to-successor probabilities agree with each other under each cut. With unit selectivities the loss on either side is $-\log_2 p$ using this partitioned likelihood $p$. Take the lesser loss.

| Potential influences cut | Normalizer | HOLD loss | SWAP likelihood | SWAP loss |
|---|---:|---:|---:|---:|
| A to B | 1 | 0 | 1/2 | 1 |
| B to A | 1 | 0 | 1/2 | 1 |
| Both | 2 | 0 | 1/4 | 2 |

All three normalized losses tie for each map. Among these minima the published rule selects the **largest absolute loss**. Thus $\varphi_s=0$ for HOLD and $2$ ibits for SWAP. Group two successive ticks into one and SWAP becomes HOLD, giving zero for this coarser pair. This compares prescribed grains. It leaves open the choice of physical units, exclusion across candidates and grains, the distinctions and relations constituting a $\Phi$-structure, and its structure integrated information $\Phi$. A zero for the pair also leaves open the status of its individual units.

## First attempt and its failure

Write $N=\operatorname{diag}(0,1,1,2)$ in order $00,01,10,11$, $g=2/3$, $\epsilon=3\pi\hbar/(8\tau)$. For a real symmetric involution $U$ commuting with $N$, put

$$
P=(I-U)/2,\qquad H=\epsilon N+(3\pi\hbar/\tau)P.
$$

Take $U$ to be SWAP or $D=\operatorname{diag}(1,-1,1,1)$. The latter implements HOLD on basis states. The number-only meter has Hamiltonian $H\otimes I+g\epsilon N\otimes Z$ and starts in the positive $X$ eigenstate, with no free meter Hamiltonian. For either device, a basis input of number $n$ yields the same meter at every time. At $\tau$, the projector contributes $I-2P=U$ and the meter reads $\langle X\rangle=\cos(2g\epsilon n\tau/\hbar)$, respectively $1,0,-1$. The meter is sensitive to the load.

This test omits the gate energy. Loading the full $H$ instead fails the all-input match. For input 01, the upper spectral branch has probability 1 under $D$ and $1/2$ under SWAP. With a full source, the meter can distinguish the two at intermediate times. At 00 and 11 the two sources already agree.

## Full energy with a local flag

Add one flag qubit initially in basis state 0, extend $N$ by identity, and choose

$$
U_f=f\otimes X_{\rm flag},\quad f\in\{I,\mathrm{SWAP}\},\qquad
H_{\rm tot}=H_f\otimes(I+g Z).
$$

Here $H_f$ uses the same formula with $U=U_f$. The formula includes the energy of flipping the flag. This is a finite-range joint interaction granted at the contact. For every basis input $|x,c\rangle$ of number $n$, $\langle x,c|U_f|x,c\rangle=0$ since the flag flips. The energy distribution in either device is

$$
\tfrac12\delta_{\epsilon n}+\tfrac12\delta_{\epsilon n+3\pi\hbar/\tau}.
$$

The meter evolves conditionally on each energy $E$ by $e^{-igtEZ/\hbar}$. Tracing out the block gives the same mixture at **every time** for both devices. This comparison uses the full block energy, including the projector term. It holds for each basis input separately in fresh trials.

The meter could have spoiled the intended bit operations. At the chosen gain, in the two $Z$ sectors the pulse angles on $P$ equal $\pi$ and $5\pi$ at $\tau$. Both give $U_f$. The remaining number phase acts on the meter for a definite $n$, yielding the same $1,0,-1$ readings as above. Thus even while coupled, the pair executes exactly the two specified classical kernels at each tick, independently of the flag and meter for basis inputs. The clock and choice of gain are supplied. Generic gains need not preserve these kernels. A coherent preparation can break the energy match, for instance an antisymmetric single-excitation pair and a positive $X$ flag.

**Scope.** The readout is an ideal scalar coupled to one conserved source. Matching its marginal at all times does not match arbitrary interventions, spatial stress profiles, control hardware or Einstein solutions. Conversely an additive shift of $H_f$ changes the meter phase while preserving the basis kernel. The experiment separates two questions about the same block. What does it do to its parts under intervention? What energy does this meter see? The IIT assumption supplies a prescription for the former, with no gravitational source law. A genuine bridge would need additional dynamics.

**Reproduce.** Run `python3 check.py causal_pair` for exact rational cuts, projector identities, spectral weights and phase checks. No numerical propagation or stochastic sampling enters. The measurement and basis preparation apparatus are external. The result uses neither a quantum extension of IIT nor an inference from computation to experience.

## Empirical boundary

A prediction about brains requires an additional bridge from the chosen mathematical units and interventions to neurophysiology. In the [2025 preregistered comparison](https://doi.org/10.1038/s41586-025-08888-1), the limited evidence for sustained posterior synchronization challenged one IIT prediction. The study also challenged predictions of global neuronal workspace theory. Such tests constrain proposed implementations. They do not measure a gravitational coupling. For this observer, [T102](edge-scan.md) shows where the readout changes the operational inference even at fixed pair score. Inferring the same experience from an isomorphism would require a claim about the full intrinsic cause–effect structure at the relevant units and grain. Matching one score or one observed history cannot supply it.
