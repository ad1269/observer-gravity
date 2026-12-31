# Relational foundations · R1 and R3 toward R2b

**Program.** Can a quantum state and its accessible subalgebras support clocks and spatial transport without assumed spacetime? Start with finite tensor factors. Their identification, allowed comparisons and internal symmetry are substantial inputs. No coordinates, external Hamiltonian or reference time. Use [A41–44](../assumptions/). R1–R5 refer to this track, separate from the old R00–R04 baseline.

## R1a, R3a, R2a · Restricted resolutions

1. [T38](../theorems/modular-clock.md). Simultaneous modular transformation of a state and all its records is undetectable. Change the test to stationary conditional readings. Their optimal accuracy has a sharp bound, and generic spectra do poorly at exact covariance.
2. [T39](../theorems/modular-route.md). Two pair logarithms can supply a three-cycle on every input. When the total generator aligns continuously with their commutator, the conditional clocks and route are realized by one chiral family. This also collapses the prospective extra direction. Opposite global flows have identical pairs.
3. [T40](../theorems/modular-defect.md) and [T40b](../theorems/modular-words.md). Conditional mutual information limits typical pulse signals. A spectral floor permits bounds for arbitrary preparations and signed pair words. Rare input, long action and noncommuting overlap controls identify distinct failure modes.
4. [T41](../theorems/modular-gluing.md) and [T41b](../theorems/modular-degree.md). Agreement of shared states fails to imply global existence. A different test requires equal reduced predictions after writing a new record. It rejects opposite orientation, even where a joint state exists. Agreement of unreduced operator actions is too strong for interacting triples.

## R2b · Active · Can the universe itself reproduce both local clocks?

**Falsifiable target.** On four qubits $A,B,C,E$, take $h=1$ and the equal-sign triples $\rho_h$ on $ABC$ and $EBC$ of T41. Does **any** faithful extension $\Omega$ and one scale $\lambda>0$ give the same $BC$ output under global and triple modular evolution on a neighborhood of zero for every trace-preserving preparation $\mathcal W$ on $BC$? With $U_\omega(t)=\omega^{it}$ define

$$
G_\omega(t,\mathcal W)=\mathrm{Tr}_{\text{outside }BC}
[U_\omega(t)\mathcal W(\omega)U_\omega(t)^\dagger].
$$

Test $G_\Omega(\lambda t,\mathcal W)=G_{\rho_h}(t,\mathcal W)$. The two triple predictions already agree. The missing comparison is to the four-body generator. Do not fit a different rate per intervention or recompute the generator after writing. The proposed test is stronger than agreement of records. Document whether it is physically motivated.

* **Restricted derivation.** Begin with the two $B$ resets and the $Z_C$ slope of T41. Expand through second order, include a $C$ reset, a coherence probe and a joint preparation. In finite dimension equality on an interval extends by analyticity. At the cycle angle a perfect transfer with arbitrary replacement of $BC$ and faithful outside marginal forces an exact subsystem channel. Test the resulting intertwining. Do not infer equality of embedded generators from reduced data alone.
* **Microscopic construction.** Use T41's full-rank mixture as a first family. Vary genuine four-body terms without changing either triple. Optimize over admissible states with a declared eigenvalue floor before taking it to zero. Twirling preserves marginals but may change the logarithm and dynamical test. A failed search is not an impossibility proof. Separately price the reference measurement and writer. A physical history needs a demonstrable earlier record accessible to a later observer.
* **Selection.** Compare the action of $i[K_{AB},K_{BC}]$ and the total modular generator on the same written records. Quotient only common null actions. Compute the rank of the two response columns over several observables, with fixed calibration. If they remain proportional, relax alignment on one triple while retaining its pair marginals as in T39 §4. A rank gain alone is insufficient. Check finite transport and the reverse mixed stress of [T29](../theorems/mixed-shift.md).

**Stopping criterion.** An intertwining obstruction, explicit agreeing extension or certified nonzero discrepancy for a specified extension class counts as progress. Keep global realizability, independent displacement and autonomous operation separate. Compare with [P09d.4](P09.md) at the next top-down turn. Retain the [T36](../theorems/echo-geometry.md) echo tests as future targets without imposing the affine geometry on the relational experiment.
