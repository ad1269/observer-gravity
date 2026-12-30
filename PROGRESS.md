# Progress

**Active** [P01a](open-problems/P01.md) · **Parallel** R04 · **Last baseline** 2026-12-30

## 2026-12-30 · R00–R02

Imported twelve research scripts and indexed prior work. All twelve completed with exit code zero on the baseline environment. Some output is diagnostic only. Exact checks include the crossing-wave rank, rotation equations and curvature identities. Numerical examples include a 32-dimensional failure of the proposed energy constraint. No microscopic derivation of the gravitational constraint has been established.

**Decision** Test energy identifiability before geometry. A model unable to distinguish two allowed preparations with different energy cannot infer that energy from its boundary observations alone.

## Entry format for future sessions

Append a dated heading and task ID. Record the prior claim, changed assumption, calculation or proof, command and outcome, artifacts and evidence class, remaining uncertainty, and next falsifiable step. Update the active line and matching roadmap boxes. Reference the commit or pull request when available.

## 2026-12-30 · R03

Clean staged export, Lean 4.19.0, `lake build` passed. hiddenEnergy and commutingLift use no axioms. recover uses Classical.choice. midpointBound uses propext and Quot.sound. These cover abstract recovery, intertwining and integer accounting. Physical extension assumptions remain open. Next task P01a.
