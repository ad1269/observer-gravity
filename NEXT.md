# Next research session

Read AGENTS.md, README.md, ROADMAP.md, PROGRESS.md, [A62–65](assumptions/), [T62](theorems/removal-sum.md) and [T62b](theorems/permanent-record.md). Begin with [P09d.9](open-problems/P09.md) and [R1g/R3g](open-problems/Relational.md).

**Is the distant scalar charge the only obstruction?** Equal-energy branches with unequal charges can leave a perfect exterior record. A bounded-energy local controller needs at least quadratic time in box radius to convert the full state in that example. The converse remains unknown.

1. Translate the T62 pair by one lattice site. Check both energy and charge at finite size. Control any residual mismatch relative to inverse square root of box radius. Compute the fidelity outside a fixed source ball and the local transition norm. Then break translation symmetry while matching energy and charge.
2. Use the pull-through equation to distinguish the mean field from soft excitations. An equal leading mean alone need not erase a quantum record. Avoid assuming independent shells, a uniform spectral gap or interchange of limits.
3. Price the prepared background and hard battery limit. Try collective capture of a smooth mode. For a surviving overlap, test whether a finite local controller can prepare the full other state quickly. Retain a buried gap and [T59's radar test](theorems/boundary-load.md) as independent requirements.

Run **python3 check.py boundary_load deadline quantum_load removal_sum** and **cd formal-proofs && lake build**. Review the [proof boundaries](formal-proofs/README.md). Independently audit T62b's cutoff energy, mask transfer, necessity proof and controlled dynamics. The clock, contact graph and boundary source are supplied. The gravitational constraint, spatial curvature, dimension selection and autonomous timing remain open.

Retain R2d.2, P09d.4, P02b, P04b, O02c and R04. Maintain the ledgers and commit.
