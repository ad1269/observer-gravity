# Calculation index

Run `python check.py` from the root or pass one or more filename fragments. Exit success includes completion of diagnostic scripts. Inspect tolerances and assertions before using a printed number as evidence.

| Chapter | File | Calculation |
|---|---|---|
| Early | [observer_checks.py](observer_checks.py) | Ring observability, retention and intervention order |
| Early | [null_cone_checks.py](null_cone_checks.py) | Optical focusing, covariance and holonomy |
| Early | [closure_checks.py](closure_checks.py) | Clock conditioning, record writing and closure alternatives |
| 10 | [stress_checks.py](stress_checks.py) | Degenerate records and trace-free response rank |
| 11 | [causal_loop_checks.py](causal_loop_checks.py) | Scalar characteristics and feedback |
| 12 | [observer_cost_checks.py](observer_cost_checks.py) | Finite batteries, shell costs and dimensions |
| 13 | [observer_handoff_checks.py](observer_handoff_checks.py) | Reversible 15-state handoff and descendants |
| 14 | [observer_area_checks.py](observer_area_checks.py) | Boundary entropy and refinement ambiguity |
| 15 | [closed_observers.py](closed_observers.py) | 4,032-state observer and battery model |
| 16 | [mobile_observers.py](mobile_observers.py) | 40,320-state translation reduction and energy tests |
| 17 | [overlap_gravity.py](overlap_gravity.py) | Four spins, support obstruction and deformation symbols |
| 18 | [correspondence_checks.py](correspondence_checks.py) | Cut extensions, phase data, curvature and partial swap |

## P01

Run `python check.py patch_energy level_budget weak_port`. All three scripts are deterministic.

| File | Evidence and controls |
|---|---|
| [patch_energy.py](patch_energy.py) | Exact SymPy nullspaces of local commutator constraints and closure of the reachable columns. Rational primal and dual checks on 21 uniform starts, four deleted ports, a detuned ladder and 80 subladder/start cases including overlaps. Dense 80-dimensional pulse and intertwining checks at absolute tolerance 2e-12. |
| [level_budget.py](level_budget.py) | Integer graph check for two cells. Enumerates 256 candidate spectra and retains a resonant triangle that violates the distinct-subset-sum premise. |
| [weak_port.py](weak_port.py) | Independent invariant-subspace SVD on four ports and direct 80-dimensional circuit checks. Seven cases, including two isospectral rotations. Absolute tolerance 2e-10 and singular-value cutoff 1e-10 with a guard band. Ranks close to zero perturbation require the analytic argument. |

The exact diagonal character comparison in patch_energy.py uses the
nondegenerate test spectrum. A degenerate spectrum needs the block
calculation in T07. The two matrix scripts use site order A,D,B,C.

## P02a and O01

Run `python check.py ising_echo orbit_channel phase_action`. No random draws or external files.

| File | Evidence and controls |
|---|---|
| [ising_echo.py](ising_echo.py) | Exact cube ranks, torus neighborhoods and partial traces. Four-site chain transfers, order, aliasing, coherent reset and evolution at 3e-12. |
| [orbit_channel.py](orbit_channel.py) | Rational tree projections and integer square exchange. Dense spin spectrum, flag swap and inverse from level probabilities at 2e-10. Gap grouping at 1e-9 applies only to this instance. |
| [phase_action.py](phase_action.py) | Six loop counts with and without memory, 80 and 160 dimensions. Continuous pulse peak and final isometry at 2e-10, direct joint-pulse control. |

The optional external coefficient calculation is in [T11](../theorems/ising-records.md).
The primary simulations and proofs are independent of that paper.

## O02 and the O01c comparison

Run `python check.py autonomous_clock clock_tradeoff tapered_mode`.
Deterministic double precision with one BLAS thread. The last two
scripts reuse definitions in autonomous_clock.py. Default absolute
tolerance 3e-10. Scripts also check separate stated inequalities.

| File | Evidence |
|---|---|
| [autonomous_clock.py](autonomous_clock.py) | Symbolic clock cubics, dimer swap and false fifth-moment control. Full 192-state propagation on the four-site path, inverse scales 8 to 1024. Tests pointer eigeninputs, free phases, energy balance, clock, RMS interaction, stopped and detuned controls. |
| [clock_tradeoff.py](clock_tradeoff.py) | 128-state branched tree including memory. Exact Hamiltonian evolution numerically at 8 through 1024 clock cycles. Gap grouping at 1e-9. Checks pinched resonant pair and full second-moment inequality. |
| [tapered_mode.py](tapered_mode.py) | Dense unitary check for 2 through 8 spins, including mean source gain and operator norm. For 16 through 4096 spins only the coefficient recurrence and bound. |
