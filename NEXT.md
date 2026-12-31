# Next research session

Read AGENTS.md, README.md, ROADMAP.md, PROGRESS.md and [A73–77](assumptions/). Start with [P09d.12](open-problems/P09.md) and [R1j/R3j](open-problems/Relational.md).

**Can one physical junction enforce the same energy scale and let an independent observer read it?** [T74](theorems/band-junction.md) selects energy among additive scalar observables conserved in three scattering settings. It assumes that the observer means the same quantity across those settings. It permits different speeds. [T72](theorems/boundary-counter.md) reads imports through one calibrated interface but leaves the initial balance hidden. No static gravitational field or common metric follows.

1. **Energy.** Use the T74 two-channel Hamiltonian, initially with one orientation. Give the junction a finite two-level internal degree of freedom. Compare transitions changing its energy with those restoring it. Include all additive charges of the controller and bound states. Test the predicted shift in the onset and probability of splitting. Then attempt multiple settings in one device. A nonzero gain for a physical energy detector is an additional target.
2. **Time.** Start with T74's conversion bit and a freely incident packet. Detach the clock driving the observer from the source. Specify what counts as success for reflected, split and late arrivals. Price timing, reset, memory and loss of interference using the [T70](theorems/moving-cut.md) controls.
3. **Space.** Compare [T71's contact marks](theorems/nested-clock.md) for two kinds of particles at unequal speeds. An internal wait should leave the contact count unchanged. Determine whether a reversible splitting event can carry those marks consistently, especially on cycles.

Run **python3 check.py moving_cut nested_clock boundary_counter bounded_exchange band_junction** and **cd formal-proofs && lake build**. Audit T74's rank-one redistribution, the order of large-volume and long-time limits relative to [T73](theorems/bounded-exchange.md), and the T72 hidden offset. Read the [proof limits](formal-proofs/README.md).

Keep the larger targets separate. Derive the clock and subsystem split, explain dimension, and test coupling to all stored energy including the apparatus. Check the buried clock, mixed brackets and [T59 radar delay](theorems/boundary-load.md) before claiming gravity. Retain R2d.2, P09d.4, P02b, P04b, O02c and R04. Update registers and commit.
