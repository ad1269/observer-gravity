# Next research session

Read AGENTS.md, README.md, ROADMAP.md, PROGRESS.md, the
[assumptions](assumptions/) and [P09d.2](open-problems/P09.md).
Check the [internal review](open-problems/P09d-review.md).
Run **python check.py port_count slot_reference reader_history loop_signal**
and **cd formal-proofs && lake build**. Inspect the axiom reports
and [formal boundaries](formal-proofs/README.md).

**Begin with the reference.** In [T31](theorems/slot-reference.md)
every local clock commutes with each allocation X, yet a displacement
changes X. The mixed response works on prepared packets at a high
[leakage cost](theorems/reference-bound.md). Its [terminal readout](theorems/reader-history.md)
does not make the full algebra close.

Try one clock term that transports the allocation, derived independently
of the target bracket. On three adjacent links test the reference and
the matter in the same experiment. Stop early if any observable
commuting with both clocks still detects the predicted displacement.
Keep the spectator gap and wrong contact law as negative controls.

Use a fresh referee and an independent regression check. Preserve
the boundary between charged records, physical evolution and gauge
constraints. Update the ledgers and commit focused changes. P02b,
P04b, O02c and R04 remain open.
