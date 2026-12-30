# Progress

**Active** [P02a](open-problems/P02.md) · **Parallel** R04 · **Last baseline** 2026-12-30

## 2026-12-30 · R00–R02

Imported twelve research scripts and indexed prior work. All twelve completed with exit code zero on the baseline environment. Some output is diagnostic only. Exact checks include the crossing-wave rank, rotation equations and curvature identities. Numerical examples include a 32-dimensional failure of the proposed energy constraint. No microscopic derivation of the gravitational constraint has been established.

**Decision** Test energy identifiability before geometry. A model unable to distinguish two allowed preparations with different energy cannot infer that energy from its boundary observations alone.

## Entry format for future sessions

Append a dated heading and task ID. Record the prior claim, changed assumption, calculation or proof, command and outcome, artifacts and evidence class, remaining uncertainty, and next falsifiable step. Update the active line and matching roadmap boxes. Reference the commit or pull request when available.

## 2026-12-30 · R03

Clean staged export, Lean 4.19.0, `lake build` passed. hiddenEnergy and commutingLift use no axioms. recover uses Classical.choice. midpointBound uses propext and Quot.sound. These cover abstract recovery, intertwining and integer accounting. Physical extension assumptions remain open. Next task P01a.

## 2026-12-30 · P01a–c · Conserving local readers

**Prior.** Reproduced the 32-state partial swap and the four-spin
current controls from the baseline at
[313cc60](https://github.com/ad1269/observer-gravity/commit/313cc60abcd79d6662c107096c589c8635da2a22).
C01 fails even with a coupled spectator. Fixed A13–15 to test exact
patch-local conservation, a fixed battery preparation and the full
local control algebra. All source density matrices remain admissible.

**Results.** [T07–08](theorems/patch-energy.md) give an attainable
record algebra, sharp dual witnesses and an excluded-shift bound.
A repeated nonzero energy gap is necessary for battery improvement.
[T09](models/patch-energy.md) gives the matching worst-case width
and an explicit four-site exchange protocol. With a fixed start,
the optimal ambiguity for 1–2, 3–4 and 5 or more levels in the
unit example is 3/4, 1/4 and 0. The two-cell extension fails its
level count when different subset sums coincide. [T10](theorems/weak-port.md)
keeps the spectrum fixed and changes the exact ambiguity from 0
to 1/4. Allowing a small per-contact energy defect restores contrast.
The repair charges the defect but lacks an autonomous work source.

**Checks.** Python 3.12.16 with the pinned dependencies.
`python check.py correspondence overlap_gravity` passed both controls.
`python check.py` completed all 15 scripts. The [calculation index](simulations/)
distinguishes exact rational closure, graph enumeration and finite
floating-point checks. Lean 4.19.0 `lake build` passed on a clean
staged export. Inspected all 20 printed axiom reports. The [three new
modules](formal-proofs/) cover the two-bit port, reduced ladder arithmetic
and a conditional first-exit argument. The quantum proofs are analytic
and pending independent review. [Prior art and scope](literature/patch-energy.md).

**Decision.** Resolve P01 only within this class. A proper tensor
boundary still misses energy changes by independent interior unitaries.
A11, physical control, the code and any gravitational interpretation
remain open. Next [P02a](open-problems/P02.md) tests the least exchange
action needed to return a parity phase with small peak leakage.
