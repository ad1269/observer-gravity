# Next research session

Read AGENTS.md, README.md, ROADMAP.md, PROGRESS.md and [A98–110](assumptions/). Start with [P09d.18](open-problems/P09.md) and [R1p/R3p](open-problems/Relational.md).

**Parallel observer experiment.** [R6i](open-problems/Relational.md#r6i) asks whether the [calibration latches](theorems/calibration-drift.md) admit [one code](theorems/gravity-access.md) before the readout choice. Start with two registers and a local energy meter. Try delayed decoding against an early choice, include a drifting reference and retain the matched-field control. Then test a [COPY cycle](theorems/integration-budget.md) at increasing [optical span](theorems/integration-geometry.md). Run **python3 check.py calibration_drift integration_budget integration_geometry gravity_access**. Keep the stated grain fixed during each comparison. A controller's access, a complex's structure and an energy meter are separate observables.

**Does actual conversion between motion and internal energy force their scalar responses to agree?** Keep the one-dimensional [T95](theorems/return-clock.md) rails, [T96](theorems/current-witness.md) quantum field, [T97](theorems/moving-exchange.md) reacting store and [T98](theorems/clock-ratio.md) two home slots. Opposite internal phases can test exchange energy. They leave the kinetic gain free even with a moving detector.

1. Connect a two-slot motional doublet to a resonant internal excitation. Control spatial support, pressure, recoil, contact and field energy. Try to hide a different kinetic gain with an independently scaled conversion vertex.
2. Replace exponential inspections with finite local capture. Count the cost of preparation, timing, false return and recurrence. Joint averaging assumes common age, including readout.
3. Compare near and far at useful yield under unknown positive weights. The high-rate ratio identifies a distance band but can need over a hundred million trials per relevant event. Require a secret-bit control against preset records.

Run **python3 check.py return_clock current_witness moving_exchange clock_ratio** and **cd formal-proofs && lake build**. Inspect [proof scope](formal-proofs/README.md). Keep R2d.2, P09d.4, P02b, P04b, O02c, R04 and the T87 rank extension open. Preserve T78, T79 sum setting, neutral energy, general stress, mixed brackets and T59 delay. Log counterexamples and commit.
