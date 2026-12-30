# Roadmap

Checkboxes refer to the stated evidence only. Work on [P02b](open-problems/P02.md) and [O01c](open-problems/O01.md) in parallel.

## M0 · Baseline

- [x] R00 Index the prior calculations and identify assumptions.
- [x] R01 Reproduce twelve Python companions in a common environment.
- [x] R02 Specify Lean statements for energy recovery and disjoint reconstruction.
- [x] R03 Verify Lean build and axiom reports on a clean checkout.
- [ ] R04 Review earlier chapter gaps and independently reproduce the transport coefficient argument.

## M1 · Energy and admissibility

- [x] P01a Specify an operational extension class with an independent energy observable. Exhibit one nontrivial admissible model.
- [x] P01b Search for equal records with unequal energy. Report the exact ambiguity or a certified bound.
- [x] P01c Prove or refute a sufficient extension condition. Remove each requirement separately and retain witnesses.
  Evidence for P01a–c is limited to the [specified contact class](theorems/patch-energy.md),
  [finite witnesses](models/patch-energy.md) and [defect test](theorems/weak-port.md).
- [ ] P02 Upgrade mean reconstruction to code-preserving generators, quantify leakage and support.
  - [x] P02a Match leakage and action exponents for the [four-site phase](theorems/phase-action.md), with and without temporary memory.
  - [ ] P02b Determine synthesis cost and support on a proper code. Test the disjoint interior obstruction.
- [x] O01a Separate scalar pressure and patch access. Check the [four-spin witness](formal-proofs/ObserverGravity/Ising.lean) in Lean.
- [x] O01b Construct [ordered energy records](theorems/operator-history.md) and test [noncommuting dynamics](theorems/orbit-channel.md). Finite, model-dependent results.
- [ ] O01c Bound the conservation defect needed for a proper patch to exchange energy. Compare paths, trees and cycles.
- [ ] P03 Formalize the resulting finite generator lemma and its smallest negative control in Lean.

## M2 · Common geometry

- [ ] P04 Derive a physical path composition rule. Bound errors below cubic order in separation.
- [ ] P05 Derive a common wavefront or construct a stable interacting countermodel including backreaction.
- [ ] P06 Match modular and relative boost actions on the same probes, controlling cutoff leakage.
- [ ] P07 Derive the clock-loop assumptions without importing the target deformation algebra.
- [ ] P08 Independently review the Ward argument with material reference fields present.
- [ ] P09 Show the same energy-to-curvature gain across carriers and frames without fitting each separately.

## M3 · Restricted theorem

- [ ] P10 Assemble a noncircular implication from operational assumptions to the Einstein equations, with explicit domain and alternative theories excluded.
- [ ] P11 Compare with prior art, reproduce independently and publish a proof or a precise obstruction.

## M4 · Microscopic universe

- [ ] P12 Supply a regulator sequence with interacting matter and a physical clock. Establish a low-energy sector and a convergent error budget.
- [ ] P13 Verify two positive-energy tensor modes with relativistic dispersion, universal coupling, nonlinear closure and a continuum limit.
- [ ] P14 Vary microscopic details, test universality and identify at least one observable prediction.

## M5 · Selection

- [ ] P15 Vary dimension, gauge sector and matter content. Record viable inequivalent alternatives.
- [ ] P16 Derive one dimensionless observable without fitting it. Distinguish physical parameters from conventions.
- [ ] P17 Classify remaining freedom in couplings and initial conditions. State identifiability limits.
