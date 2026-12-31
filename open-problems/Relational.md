# Relational foundations · R1 and R3 toward R2c

**Program.** Can a quantum state and its accessible subalgebras support clocks and spatial transport without assumed spacetime? Start with finite tensor factors. Their identification, allowed comparisons and internal symmetry are substantial inputs. No coordinates, external Hamiltonian or reference time. Use [A41–44](../assumptions/). R1–R5 refer to this track, separate from the old R00–R04 baseline.

## R1a, R3a, R2a · Restricted resolutions

1. [T38](../theorems/modular-clock.md). Simultaneous modular transformation of a state and all its records is undetectable. Change the test to stationary conditional readings. Their optimal accuracy has a sharp bound, and generic spectra do poorly at exact covariance.
2. [T39](../theorems/modular-route.md). Two pair logarithms can supply a three-cycle on every input. When the total generator aligns continuously with their commutator, the conditional clocks and route are realized by one chiral family. This also collapses the prospective extra direction. Opposite global flows have identical pairs.
3. [T40](../theorems/modular-defect.md) and [T40b](../theorems/modular-words.md). Conditional mutual information limits typical pulse signals. A spectral floor permits bounds for arbitrary preparations and signed pair words. Rare input, long action and noncommuting overlap controls identify distinct failure modes.
4. [T41](../theorems/modular-gluing.md) and [T41b](../theorems/modular-degree.md). Agreement of shared states fails to imply global existence. A different test requires equal reduced predictions after writing a new record. It rejects opposite orientation, even where a joint state exists. Agreement of unreduced operator actions is too strong for interacting triples.

## R2b · Resolved in the specified class · Can the universe itself reproduce both local clocks?

**Falsifiable target.** On four qubits $A,B,C,E$, take $h=1$ and the equal-sign triples $\rho_h$ on $ABC$ and $EBC$ of T41. Does **any** faithful extension $\Omega$ and one scale $\lambda>0$ give the same $BC$ output under global and triple modular evolution on a neighborhood of zero for every trace-preserving preparation $\mathcal W$ on $BC$? With $U_\omega(t)=\omega^{it}$ define

$$
G_\omega(t,\mathcal W)=\mathrm{Tr}_{\text{outside }BC}
[U_\omega(t)\mathcal W(\omega)U_\omega(t)^\dagger].
$$

Test $G_\Omega(\lambda t,\mathcal W)=G_{\rho_h}(t,\mathcal W)$. The two triple predictions already agree. The missing comparison is to the four-body generator. Do not fit a different rate per intervention or recompute the generator after writing. The proposed test is stronger than agreement of records. Document whether it is physically motivated.

**Answer.** [T42](../theorems/global-clock.md) excludes every faithful extension, including additional finite systems. One bit reset and opposite coherent turns at the readout suffice. The transfer fixes a two-point correlation, the turn data fix the rate via that correlation, and a norm equality lifts the readout to both triples. At twice the transfer time these give distinct operators. The three-axis quantitative version controls a continuous time window. The proof assumes the intervention menu. It has not derived the menu from an autonomous quantum observer.

## R2c · Active · Are classical records alone inconsistent?

**Change one resource.** Keep both triples, $h=1$, the global four-qubit model, fixed pre-write generators and one rate from R2b. Restrict both writing and readout to the $Z$ basis. Allow an arbitrary stochastic channel from the two input bits to the two output bits, implemented by measuring $BC$, discarding the measured pair and preparing the resulting basis state. Also allow a single-port version leaving the other qubit untouched. No coherent kicks, external retained measurement outcomes or conditioned comparison. Read the joint $Z_B,Z_C$ distribution after the evolution. Can all these probabilities agree on an interval?

1. Begin with the two single-port $B$ resets. The sharp transfer still forces $Z_C(T)=Z_B$ by T42. Check the reverse transfer and the period. A diagonal operator identity alone does not fix the action on coherences.
2. Enumerate deterministic writes. By convexity it suffices to test the 256 two-port functions and four functions at either single port. Derive the remaining accessible response coefficients. Test whether they recover any kick data without assuming arbitrary coherent control. A fit at selected times needs verification between them.
3. If agreement survives, exhibit a faithful extension and the undetectable part of its action. If it fails, identify the smallest classical witness. Price measurement, replaced records and any history that must remain accessible. A weaker test changes the observer model and cannot undo T42.

**Selection and convergence.** Independently compare the responses of the pair commutator and total modular generator on identical records as in [T39](../theorems/modular-route.md). Rank gain alone would still need finite transport and both [mixed brackets](../theorems/mixed-shift.md). Alternate with [P09d.4](P09.md) for a comparison under joint loading. Keep the [T36 echo tests](../theorems/echo-geometry.md) as targets without importing their affine geometry.
