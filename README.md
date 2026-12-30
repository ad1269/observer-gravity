# Observer Gravity

Can the consistency of physical records, clocks and energy exchange force a dynamical spacetime?

An open research program on quantum information and gravity. The immediate problem is to explain why a local change in energy must affect gravitational initial data. A quantum model can have reversible records, conserved energy and changing information geometry while failing this test.

**Status** · Finite examples and conditional arguments. A derivation of general relativity from quantum information remains open. No claim of priority. AI-assisted research, pending independent review.

[Roadmap](ROADMAP.md) · [Progress](PROGRESS.md) · [Current problem](open-problems/P02.md) · [Results](theorems/README.md) · [Session prompt](NEXT.md)

**Latest result.** [Finite energy recovery](theorems/patch-energy.md)
has an exact test for overlapping local readers. [Four qubits](models/patch-energy.md)
show a sharp battery threshold. [An isospectral perturbation](theorems/weak-port.md)
defeats recovery under exact local conservation. The next step is the
cost of implementing a recovered generator.

## Objectives

1. **Restricted derivation.** Identify independently motivated operational assumptions that force Einstein dynamics in a specified continuum class. Separate inherited hypotheses from derived conclusions.
2. **Microscopic construction.** Exhibit a quantum model with a controlled 3+1 dimensional limit, interacting matter, universal coupling, propagating helicity ±2 modes and a stable low-energy sector. Account for finite clocks and detectors.
3. **Selection.** Determine which features of the observed dimension, symmetries, couplings and initial conditions are necessary, which vary between models and which are changes of description.

## Research strategy

Work backward from the gravitational constraints and null-boundary charges. Independently build forward from quantum systems, composable processes, recoverable records and finite reference frames. Compare the action of operators on a common set of probes, including their products, commutators and response to changing the apparatus.

Search across models by removing one assumption at a time. A counterexample narrows the search. A finite simulation motivates a continuum argument. Only a controlled limit can establish emergence. Seek universality across microscopic implementations before attempting uniqueness.

| Track | Initial effort | Discriminating test |
|---|---:|---|
| Physical extensions and arithmetic tensor geometry | 30% | Which local records extend to all constructible intermediate observers? |
| Operator algebras and holography | 30% | Can the boundary implement relative boosts and distinguish hidden energy? |
| Microscopic quantum models | 25% | Can matter move while the physical code remains invariant? |
| Constraint classification | 15% | Which deformation brackets and trace coefficients follow independently? |

## Repository map

| Directory | Contents |
|---|---|
| [foundations](foundations/) | Seven levels and dependency graph |
| [definitions](definitions/) | Objects, conventions and diagnostics |
| [assumptions](assumptions/) | Explicit inputs and circularity checks |
| [conjectures](conjectures/) | Falsifiable hypotheses |
| [theorems](theorems/) | Conditional arguments with proof status |
| [counterexamples](counterexamples/) | Regression cases |
| [models](models/) | Model specifications and limits |
| [simulations](simulations/) | Standalone calculations |
| [formal-proofs](formal-proofs/) | Lean 4 project |
| [literature](literature/) | Sources and precise roles |
| [open-problems](open-problems/) | Next experiments |
| [chapters](chapters/) | Compact provenance index |

## Reproduce

Use Python 3.11 or 3.12 in a fresh virtual environment. Full runs include dense and sparse linear algebra. Use one BLAS thread for reproducibility.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python check.py correspondence overlap_gravity
python check.py patch_energy weak_port
python check.py
cd formal-proofs
lake build
```

The Lean project requires Elan. Python checks are independent of Lean. Read [AGENTS.md](AGENTS.md) before extending the ledger.
