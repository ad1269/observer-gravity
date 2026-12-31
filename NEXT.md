# Next research session

Read AGENTS.md, README.md, ROADMAP.md, PROGRESS.md, [A41–47](assumptions/),
the [relational results and R2d brief](open-problems/Relational.md)
and [review](open-problems/Relational-review.md). Run **python check.py modular_**
and **cd formal-proofs && lake build**. Inspect [proof boundaries](formal-proofs/README.md).

**How well can two observers verify each other’s delayed private records?**
Start with [T43](theorems/classical-clock.md) and [T44](theorems/classical-history.md).
Check the three-write argument and the exact history simulation. Keep
all shared classical histories fixed, then optimize the joint outer
error after a C reset with a specified minimum eigenvalue. Begin with
[T44b](theorems/delayed-records.md). Check the lower bound and vary
the coherent flag away from its resonant sequence of spectral floors.
Do not assume that the actual marginal logarithms have to predict the
accessible records. The earlier review covers only results through R2a.

Separate the restricted derivation, microscopic implementation and
selection. Preserve the distinction between a conditional history
and an autonomous physical step. Keep [P09d.4](open-problems/P09.md)
as the parallel top-down comparison of two networks under the same
load, including recoil and interaction energy. P02b, P04b, O02c and
R04 remain open. Use fresh review, update ledgers and commit.
