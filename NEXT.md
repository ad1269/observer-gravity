# Next research session

Read AGENTS.md, README.md, ROADMAP.md, PROGRESS.md and [A81–85](assumptions/). Begin with [P09d.14](open-problems/P09.md) and [R1l/R3l](open-problems/Relational.md).

**Does changing a physical reference preserve what happens in a collision?** [T81](theorems/reciprocal-records.md) gives Lorentzian coordinates on some tables of comparisons. [T82](theorems/collision-kinematics.md) shows when these constrain the free dispersion. A Galilean model can imitate those coordinates when total rest energy is conserved. Even relativistic free bands allow preferred-frame interactions.

1. **Smallest falsifier.** Compute the two-frame transition probability for the T82 rank-two control with a cutoff on total label. Include the relative flux, matching of final events and reference recoil. Remove the cutoff and test the shape of the form factors and density of states. Use a covariant control.
2. **Time.** Replace the supplied mode gates in [T79](theorems/ramsey-motion.md) by local comparisons with a finite phase reference. Include failed branches and track what can be read without an external inspection schedule.
3. **Space.** Use [T80](theorems/record-cuts.md) to test when a symmetry of internal records acts on the recovered contact graph. Check that the measured translation transports every species. Explain any use of a single qubit algebra given the two-register failure in T81.

Run **python3 check.py releasing ramsey_motion record_cuts reference_cone** and **cd formal-proofs && lake build**. Read [proof limits](formal-proofs/README.md). Retest the [T78](theorems/releasing.md) mirror channel and finite-sector bounds before any limit. Do not infer boost covariance, dimension or gravity from the signature alone.

Retain R2d.2, P09d.4, P02b, P04b, O02c and R04. Keep the buried-energy, stress, mixed-bracket and [T59 delay](theorems/boundary-load.md) tests. Update all ledgers and commit.
