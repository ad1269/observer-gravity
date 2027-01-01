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

## P04 and P09

Run **python check.py observation_cost cost_curvature**. Both scripts
are deterministic. No sampling or optimization over random pulses.

* [observation_cost.py](observation_cost.py) checks all 56 directed
  nontrivial pairs for each load and launch orbital. Rational crossing
  integrals, symbolic time reversal, scalar Gram and commutant rank.
  Dense propagators use one rail with 32 states or 64 including both
  source sectors. Tolerance 4e-12. Tests arrival probabilities 0.5,
  0.98 and 1 for direct edges and the parallel-spoke control.
* [cost_curvature.py](cost_curvature.py) checks coefficients symbolically
  and computes three four-point estimates from sparse shortest paths
  at 1, 4, 8, 16, 32, 64 and 128 subdivisions. Marked radii are
  min(1/4,1/m). Layer costs agree with the switching formula to 1e-12.
  Plane agreement and flat controls use 1e-8 because of cancellation.
  Includes five nonzero wave numbers from 1/2 to 1/512 in a separate
  static response test. The asymptotic bounds are derived in the
  notes, independent of the regression tolerances.

See [T18–19](../theorems/observation-cost.md), [T20](../theorems/cost-curvature.md)
and [T21](../theorems/static-response.md).

## P09b

Run **python check.py shift_gain energy_copy charge_motion constraint_gain**.
The notes contain model assumptions and proofs. Each test below runs
independently and contains assertions.

| File | Checks |
|---|---|
| [shift_gain.py](shift_gain.py) | Symbolic limits and ranks. Two-band derivatives at 3e-9, 24-cell matrix elements, projected acoustic and bending solves on 8–128 cells at 2e-7. |
| [energy_copy.py](energy_copy.py) | Exact polynomial relations. Dense 2–4 site Ising mirrors, kernels, eight commutator budgets and 64 complex qutrit controls using seed 904. Tolerance 3e-11. |
| [charge_motion.py](charge_motion.py) | Symbolic band derivative, three energy partitions on 16–128 sites, two-orbital lattice covariance and 3D Maxwell and screened Fourier blocks through linear size 512. Tolerance 5e-11. |
| [constraint_gain.py](constraint_gain.py) | Exact vacuum symbol and three reaction tests, 13-amplitude moving-source propagation at speeds 1/2, 1 and 2 through time 2, tolerances 1e-11 for drift and 1e-9 for the frequency derivative. |

The mode calculations do not simulate full nonlinear gravity or
a dynamical scattering amplitude.

## P09c · Charge, speed and the shift test

Run **python check.py retarded wave_charge band_shift mixed_shift pair_leakage**.
All five are deterministic.

| File | Checks |
|---|---|
| [retarded.py](retarded.py) | Exact linear equations, curvature, mixed resonances and cubic remainders. Retarded pulse at two distances and three speeds, adaptive versus 384-node quadrature to absolute tolerance 1e-8. |
| [wave_charge.py](wave_charge.py) | Exact moment symbols, transfer interpolation on 27 momenta with two nonparallel modes, omitted cubic controls, five-ratio bound, Gaussian flux and rolling scalar. |
| [band_shift.py](band_shift.py) | Two slopes, three bond splits on rings of 8–128 sites, matrix checks at 2e-10 and refinement in 1–5 dimensions. |
| [mixed_shift.py](mixed_shift.py) | Exact stress cancellation, six-probe rank, reverse bracket on the massive band. |
| [pair_leakage.py](pair_leakage.py) | Direct site contractions at 2e-12 and vacuum pair sums on 8–128 sites per axis for 1–3 dimensions. Finite convergence diagnostics with a time window of duration three. |

See [T26](../theorems/retarded.md), [T27](../theorems/wave-charge.md),
[T28](../theorems/band-shift.md) and [T29](../theorems/mixed-shift.md)
for analytic claims, units, exact tests and limits.

## P09d.1 · The moving reference

Run **python check.py port_count slot_reference reader_history loop_signal**.
Deterministic examples, no random sampling. See [T31](../theorems/slot-reference.md)
and [T32](../theorems/reader-history.md) for assumptions and scales.

| File | Checks |
|---|---|
| [port_count.py](port_count.py) | Bright and dark contact action for 3, 4 and 7 slots per cell on average, symbolic finite-count coefficient, 2–5 link gap control. |
| [slot_reference.py](slot_reference.py) | Open-chain commutator actions at five refinements, four input families, three transfer pairs and three negative controls. Enumerates the 64 link assignments per row. Compares to a full seven-cell central row at 1e-12 and direct small-chain norms at 1e-11. |
| [reader_history.py](reader_history.py) | Exact matrix construction and double-precision propagation in 240 dimensions. Five settings, two probes, three pulse areas, three clock rates. No-drift and always-on-source comparison. |
| [loop_signal.py](loop_signal.py) | Imports the previous two scripts. Tests 65,536 small-chain loop repetitions and evaluates a two-spinor error bound on a narrower bulk packet. The large amplified history path is not simulated. |

## P09d.2 · Relative records

Run **python check.py mobile_clock material_reference**. Both are deterministic.

* [mobile_clock.py](mobile_clock.py) builds [T33](../theorems/mobile-clock.md)
  in double precision. Three to seven open cells, three and four on the
  ring, invariant lift and restricted actions, selected profiles and
  pulse errors, maximum entry tolerance $4\times10^{-11}$ for identities.
  Order tests use signed commands. Repeated readings refer to independent
  launches. The pulse errors are separate from roundoff checks.
* [material_reference.py](material_reference.py) checks [T34](../theorems/material-reference.md)
  by exact differentiation in SymPy, including the energy expansion
  through degree six. The scalar turning point uses SciPy with an error
  function residual below $10^{-11}$. No quantum continuum limit.

## P09d.3 · Events, echoes and fronts

Run **python check.py interaction_events order_copies echo_geometry incidence_front**.
These are deterministic. For parameters, analytic error estimates and
measurement costs see [T35](../theorems/interaction-events.md),
[T36](../theorems/echo-geometry.md) and [T37](../theorems/incidence-front.md).

* [interaction_events.py](interaction_events.py) routes all four classical inputs in both speed settings on 73 half-cells. Exact gate permutations and phase exponents, reversal, coincidences and return factors.
* [order_copies.py](order_copies.py) checks the four patterns, two orders, three allocations and pulse lengths from 1/16 to 1/128. Compares double-precision decoder errors with a reduced-state Helstrom bound. Subtraction at tiny errors limits relative accuracy.
* [echo_geometry.py](echo_geometry.py) checks 2,401 interval pairs and a square-grid relay with exact arithmetic. Floating computations include a 27-ray Gram spectrum and sampled polytope defects. The latter are lower bounds on worst error.
* [incidence_front.py](incidence_front.py) checks the interacting weighted count, dispersion controls, detuned routes and three-dimensional translated packet overlaps for 16, 32 and 64 time units. The largest periodic side is 280. These finite checks do not establish an infinite-volume bound.

## R1, R3 and R2a · Modular records

Run **python check.py modular_** from the repository root.

* [modular_clock.py](modular_clock.py) checks [T38](../theorems/modular-clock.md) with dual discrimination certificates, winding lists, mixed records and perturbed pure ensembles (seed 41581). Steps 1, 3, 10, 100 and 2 to 16 labels as listed in the script.
* [modular_route.py](modular_route.py) diagonalizes [T39](../theorems/modular-route.md) and checks the endpoint action, conditional readings, entropy controls and small pulse loops. It also checks both [T40b](../theorems/modular-words.md) families at four values of the coupling, including exact symbolic Taylor coefficients and a numerical six-pulse gate.
* [modular_defect.py](modular_defect.py) tests [T40](../theorems/modular-defect.md) with random faithful states (seed 1977), resolvent and modular quadrature, a Markov product and rare sectors. High precision for analytic expressions in the tail. Finite matrix tolerances and integration cutoffs are in T40 §5.
* [modular_gluing.py](modular_gluing.py) checks [T41](../theorems/modular-gluing.md) by exact four-qubit SymPy projectors, partial traces, overlap responses and feasibility polynomials. The six spectra are numerical controls.
* [modular_degree.py](modular_degree.py) tests [T41b](../theorems/modular-degree.md) in the symmetric outer spin representation for seven copy counts through 32. Also checks the consistent mixture for arbitrary count via its one-outer marginal. Double precision checks use tolerance $2\times10^{-10}$ for identities. The analytic proof of necessity includes lower spins.
* [modular_global.py](modular_global.py) tests [T42](../theorems/global-clock.md). Exact Pauli expansions, rational positive matrix certificates, interval bounds for the finite time filters and deterministic double-precision controls with two states at four rates. See §6 for errors and scope.
* [modular_classical.py](modular_classical.py) tests [T43](../theorems/classical-clock.md) and [T44](../theorems/classical-history.md). Exact symbolic formulas, a 16-setting witness, 264 deterministic rules, three diagonal flags, four [coherent flags](../theorems/delayed-records.md), two-step histories and a private readout. No random samples. Absolute tolerance $3\times10^{-11}$.

## R1b, R3b and R4a

Run **python check.py relational_echo record_brackets record_dimension**. No sampling.

* [relational_echo.py](relational_echo.py) checks [T45](../theorems/relational-echo.md) by exact wave and tape arithmetic for connected graphs of 2–5 sites and all legal-cut edges on two lines. Matrix exponentials and the modular identity use absolute tolerance 3e-10. Also checks the earliest coefficient, reflection and matched load controls.
* [record_brackets.py](record_brackets.py) checks [T46](../theorems/record-brackets.md) on 12 ring and source combinations. Exact signed products, receipt projections and symbolic two-bit diamond ranks.
* [record_dimension.py](record_dimension.py) checks [T47](../theorems/record-dimension.md) with fixed valence eight, periods 5, 7, 9 and zero to four unwrapped directions. Explicit integer waves, ball counts and an independent-bit comparison at period 8. Displayed logarithms are numerical.

## R1c/R3c and P09d.4–5

Run **python check.py route_reader incidence_load recoil_readout dressed_source record_force relative_beat harmonic_binding**. Deterministic checks, no sampling. Tolerances and limits are given in the linked notes.

* [route_reader.py](route_reader.py) checks [T48](../theorems/route-reader.md) by exact signed products, mixer tests and a 48-state autonomous route.
* [incidence_load.py](incidence_load.py) checks [T49](../theorems/incidence-load.md) by slot spectroscopy, variational identities, six-direction returns and reverse stress.
* [recoil_readout.py](recoil_readout.py) checks [T50](../theorems/recoil-readout.md) with a mobile source, two-bit record permutation and clock. Imports contacts from dressed_source.
* [dressed_source.py](dressed_source.py) checks [T51](../theorems/dressed-source.md) with exact comparison minors and full source sectors on two finite quotients.
* [record_force.py](record_force.py) checks [T52](../theorems/record-force.md) by diagonalization, mixed energy differences, a three-contact comparison and heat integrals.
* [relative_beat.py](relative_beat.py) checks [T52b](../theorems/relative-beat.md) by clock overlaps, spin torque, a two-defect solve and bulk quadrature. Imports the ring from record_force.
* [harmonic_binding.py](harmonic_binding.py) checks [T53](../theorems/harmonic-binding.md) and [T54](../theorems/wave-vacuum.md) by coherent displacement, occupation cutoffs, energy-matched visibility and the vacuum Hessian. The dimension test checks radial integrals with assumed exponents.
## R1d/R3d and P09d.6

Run **python check.py surface_reader wave_kinetic local_reader paired_wave paired_reader wave_shell**. No measurement sampling. The sparse propagator norm estimator uses seed 57. Each note gives parameters, controls and limits.

* [surface_reader.py](surface_reader.py) checks [T55](../theorems/surface-reader.md) by cubic heat integrals and finite Bernoulli convolution.
* [wave_kinetic.py](wave_kinetic.py) checks [T56](../theorems/wave-kinetic.md) by three independent vacuum Hessian calculations and numerical lattice tails.
* [local_reader.py](local_reader.py) tests [T57](../theorems/local-reader.md) in six controller sectors, with three phases, four loading rules and two soft-mode estimates.
* [paired_wave.py](paired_wave.py) checks [T58](../theorems/paired-wave.md) by independent fermion and boson spectra, overlaps, signed profiles and a trapped excitation.
* [paired_reader.py](paired_reader.py) evolves the two-site [T58](../theorems/paired-wave.md) reader with and without the partner sector.
* [wave_shell.py](wave_shell.py) checks the free [T58b](../theorems/wave-shell.md) variance for a face and a thick sample.

## P09d.7 and R1e/R3e

Run **python3 check.py boundary_load deadline quantum_load removal_sum**. No measurement sampling. Each note gives the approximation and independent analytic claims.

* [boundary_load.py](boundary_load.py) checks [T59](../theorems/boundary-load.md) with finite matter boxes, an infinite Green function, occupation shifts and round-trip times.
* [deadline.py](deadline.py) checks [T60](../theorems/deadline.md) with wave covariances, coherent routing, number blocks and a bound-state kernel.
* [quantum_load.py](quantum_load.py) checks [T61](../theorems/quantum-load.md) with Hermite and Laguerre bases, boundary forces and virial residuals.
* [removal_sum.py](removal_sum.py) checks [T62](../theorems/removal-sum.md) with displaced Fock cutoffs, seed 62, two-site spectra, weak-coupling scaling, a four-site equal-energy bit and constants for the volume-independent proof.

* [matched_load.py](matched_load.py) checks [T63](../theorems/matched-load.md) with a five-site cutoff, profile matching, endpoint fidelity and constant mixer.
* [soft_charge.py](soft_charge.py) checks [T64](../theorems/regular-charge.md) and [T65](../theorems/charge-crossing.md) constants, spectral symmetry, crossing, cubic dimension dependence and pointer accounting.
* [dimension_wave.py](dimension_wave.py) evaluates [T66](../theorems/dimension-wave.md) in dimensions 1–5 and correlated cubical readings in three dimensions.
* [closed_light.py](closed_light.py) checks [round quotient characters, expansion and a finite record count](../theorems/closed-light.md).

* [gauss_record.py](gauss_record.py) tests [T67](../theorems/gauss-record.md) on square and cubic cuts, mixed precision networks and dimension controls.
* [flux_reader.py](flux_reader.py) evolves the joint [T68](../theorems/flux-reader.md) scan with a finite clock, battery, matter, field and memory. Controls include a missing link and uncompensated magnetic response.
* [neutral_energy.py](neutral_energy.py) checks [T69](../theorems/neutral-energy.md) on a displaced field, a coupled strip, twin oscillators, resonant probes and residual port costs.

## P01d, P09d.11 and R1i/R3i

Run **python3 check.py moving_cut nested_clock boundary_counter bounded_exchange band_junction**. All five scripts are deterministic.

* [moving_cut.py](moving_cut.py) checks [T70](../theorems/moving-cut.md) on a moving charge, timing registers and magnetic control.
* [nested_clock.py](nested_clock.py) checks [T71](../theorems/nested-clock.md) on two wires, precession, hidden switches, cycle interference and trial counts.
* [boundary_counter.py](boundary_counter.py) checks [T72](../theorems/boundary-counter.md) on an atom, interacting pair and gauge loop, then reconstructs the clock energy from a phase intervention.
* [bounded_exchange.py](bounded_exchange.py) checks [T73](../theorems/bounded-exchange.md) by exact integer pairs, reaction minors and restricted clock propagation.
* [band_junction.py](band_junction.py) checks [T74](../theorems/band-junction.md) by two-channel quadrature, finite collision ranks and independent finite-time evolution up to 44,310 basis states.

## P09d.12 and R1j/R3j

Run **python3 check.py recoil junction_clock contact_marks** from the root. Deterministic, one BLAS thread. The largest clock box has 178,816 states per clock branch and uses sparse matrix-vector products.

* [recoil.py](recoil.py) checks [T75](../theorems/mobile-junction.md) with branch-cut quadrature and relative periodic rings, then tests [T77](../theorems/energy-current.md) on two outgoing configurations and a moving head.
* [junction_clock.py](junction_clock.py) checks [T76](../theorems/junction-clock.md) by open-box unitary evolution, successful and failed records, joint endpoint selection, visibility, accuracy and clock-off fidelity. Marks are compressed by the exact endpoint isometry. Run **JUNCTION_EXPM=1 python3 check.py junction_clock** for a slower independent exponential propagator.
* [contact_marks.py](contact_marks.py) checks both repair matrices over integers and modulo two, explicit link memory with and without head transport, and a balanced loop.

## P09d.13 and R1k/R3k

Run **python3 check.py releasing ramsey_motion record_cuts reference_cone** at the root. No additional dependencies.

* [releasing.py](releasing.py) checks [T78](../theorems/releasing.md) on count cubes, full hard-core components up to 40,960 states, leakage, a parity mark and a surviving open scattering channel. Imports the free resolvents from recoil.py.
* [ramsey_motion.py](ramsey_motion.py) checks [T79](../theorems/ramsey-motion.md) with two copies, an autonomous finite analyzer, momentum spread, bound eigenvectors and an exact interval sign for a 128-site determinant.
* [record_cuts.py](record_cuts.py) checks [T80](../theorems/record-cuts.md) with two indistinguishable port models, a binary tag and permuted elementary records using the T78 transition rules.
* [reference_cone.py](reference_cone.py) checks [T81](../theorems/reciprocal-records.md) and [T82](../theorems/collision-kinematics.md) with algebraic matrices, finite filter cycles, a second reference on T78 and a Galilean continuum control.

### Switching observers

Run **python3 check.py role_exchange local_clock record_transport exchange_loops**.

* [role_exchange.py](role_exchange.py) compares the [T83](../theorems/role-exchange.md) two-rail amplitudes and flux-normalized probabilities. Includes wave packet subtraction, independent principal values and finite matrix checks of the bound poles and moving interaction.
* [local_clock.py](local_clock.py) computes [T84](../theorems/local-clock.md) contact resolvents, pole overlaps and the timing signal of a shared load with all failed branches.
* [record_transport.py](record_transport.py) tests [T85](../theorems/record-transport.md) on shuffled carrier slots, full three-site operators, rational commutants in all six calibration orders, a twisted square torus and a two-qubit pooling channel.
* [exchange_loops.py](exchange_loops.py) enumerates [T86](../theorems/exchange-loops.md) equal-occupation comparisons and exact total variation through eight channels.

Run **python3 check.py inverse_band storage_probe common_source local_loop**. No stochastic sampling. These use earlier modules in this directory.

* [inverse_band.py](inverse_band.py) constructs two independent positive densities for [T87](../theorems/inverse-band.md), fits five sharp scattering matrices and a bound pole, and compares three packet widths.
* [common_source.py](common_source.py) computes [T88](../theorems/common-source.md) outgoing amplitudes at finite launch separation with two acceptances, packet projection and a finite-time allowance.
* [local_loop.py](local_loop.py) tests [T89](../theorems/local-loop.md) two-port transport, exact recoil paths, optimal finite counter overlaps, a five-state autonomous circuit and the joint contact.
* [storage_probe.py](storage_probe.py) compares [T90](../theorems/storage-probe.md) bound bodies with a spectator, a static scalar and a quantum doublet. It combines T88 and T89 for the differential clock readout. The doublet spectrum is tested separately.

### One periodic spin model

Run **python3 check.py relational_faces order_meter hidden_stress split_rigidity**. The four programs use the same ring parameters. The first also tests other graphs.

* [relational_faces.py](relational_faces.py) reconstructs the [T91](../theorems/relational-faces.md) contacts, orientation and phase ratios from exact reduced matrices. Seed 93091.
* [order_meter.py](order_meter.py) propagates the [T92](../theorems/order-meter.md) finite reference in its energy shells, checks hidden sector choices, two orientations, blanks, leakage and time ambiguity.
* [hidden_stress.py](hidden_stress.py) compares [T93](../theorems/hidden-stress.md) analytic response with full quantum spectra, matches relaxed energies and checks the [T94](../theorems/split-rigidity.md) kinetic change independently. Seed 93093 fixes sparse initialization.
* [split_rigidity.py](split_rigidity.py) checks the [T94](../theorems/split-rigidity.md) spectral bound, 128 product links (seed 9401), the reversal branch and an entangling counterexample.

### T95–98 · Energy transfer on the T91 cycle

Run **python3 check.py return_clock current_witness moving_exchange clock_ratio**. All four are deterministic. The last three import the earlier ring or rail definitions.

* [return_clock.py](return_clock.py) tests the [T95](../theorems/return-clock.md) stationary and captured clocks, certified two-level ambiguity, eight-level separation, local challenge and branching control.
* [current_witness.py](current_witness.py) checks [T96](../theorems/current-witness.md) held and mobile response orders, gap grouping, two-copy projection and equal energy distributions.
* [moving_exchange.py](moving_exchange.py) solves [T97](../theorems/moving-exchange.md) symbolically and propagates all 384 states of the loaded sector, including conditional reaction and free kinetic response.
* [clock_ratio.py](clock_ratio.py) compares [T98](../theorems/clock-ratio.md) shortest powers, spectral integration, quadrature and the high-rate expansion. Rare-event probabilities are computed expectations.
