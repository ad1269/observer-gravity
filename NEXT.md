# Next research session

Read AGENTS.md, README.md, ROADMAP.md, PROGRESS.md, assumptions/README.md
and the active open problems. Reproduce the current examples with
`python check.py patch_energy ising_echo orbit_channel phase_action`
and `cd formal-proofs && lake build`. Inspect the axiom reports.

Work on [P02b](open-problems/P02.md) and [O01c](open-problems/O01.md)
in parallel. For P02b fix one Bell sign in T09 and compare the record
span with code-preserving synthesis on the original ports and a
proper boundary. Audit T13's mixed phase lower bound. For O01c
test the cost of breaking exact energy conservation on a path. Use
the T14 square as a control. Seek a size-dependent proof or a sequence
of explicit protocols. Do not grant a calibrated inversion gate
without accounting for its support and battery spectrum.

Keep conditional arguments, numerical checks and Lean results distinct.
Update the ledger, retained counterexamples and assumptions. Commit
focused changes and leave the smallest next test. No finite example
here establishes gravitational response, continuum locality or
dimension selection.
