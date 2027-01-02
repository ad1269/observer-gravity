# Results ledger

The register [A01–A116](../assumptions/) records inputs. Only the statements listed in [Lean](../formal-proofs/) have been kernel checked. The remaining entries are arguments for review.

## T01 · Energy ambiguity (finite, A01–02)

On all density matrices let V be the real span of measured Hermitian observables and identity. The maximum absolute energy difference between states with identical means is twice the operator-norm distance of H from V.

Subtract any element of V from H. The trace norm of a state difference is at most two, giving the upper bound. For positive distance, take a norming dual functional on the quotient. Its Hermitian representative has trace norm one and trace zero since identity belongs to V. Its positive and negative parts each have trace one half. Doubling each gives states attaining the bound. For zero distance take identical states. Restricted state families can invalidate attainment. Lean proves the underlying decoder criterion for functions.

## T02 · Disjoint implementations (Lean, A02)

If commuting physical actions intertwine two logical actions through the same injective encoding, their logical actions commute. Push both compositions through the encoding, exchange the physical actions and use injectivity. Compression alone loses the intermediate-code premise. This matters when assigning noncommuting charges to disjoint patches.

## T03 · Exchange and response (conditional, A05–07)

For sector divergences J and −J, conservation gives (w₁−w₂)J = 0. Independent nonzero exchanges on a spanning tree equate all constant weights. This leaves a normalization and separately conserved improvements.

For null k,p set q=k+p and S=k⊗p+p⊗k−g(k·p). Contraction gives q·S=0. Assuming the mixed high-frequency source isolates q·L(S) parallel to q for L the stress derivative of the trace-free Ricci response, the [exact calculation](../simulations/stress_checks.py) gives rank 89 on 90 coefficients. Trace-free projection satisfies every row and spans the kernel. On a connected open stress domain, mixed partials force its scalar multiplier to be constant because the projection has rank greater than one. Covariance with metric alone removes a stress-independent trace-free term. Conservation and Bianchi then give a cosmological integration constant. Realizability through second order and isolation under backreaction require separate proofs.

## T04 · Phase data (conditional)

For finitely many spanning rays, absolute overlaps and oriented cycle products fix the Gram matrix up to rephasing. Make nonzero spanning-tree entries positive, then each remaining edge closes a known cycle. Equal Gram matrices induce an isometry on the spans. To identify evolution, calibrate all times in a common frame. Unitaries agreeing on a spanning connected family of rays differ by a single phase by preservation of overlaps. Two incommensurate times generate a dense subgroup. Continuity then fixes a time-independent Hamiltonian up to a scalar. Unknown clocks or disconnected overlap graphs weaken this conclusion.

## T05 · Four-point curvature (conditional, A04–05)

For four cyclic points define D as the sum of squared diagonals minus the sum of squared sides. In Hilbert space D is minus the squared norm of the alternating sum. For intrinsic distances between exponential images of ±r along two orthogonal axes, the normal-coordinate expansion gives D = 4Kr⁴/3 + O(r⁵), where K is sectional curvature. Positive curvature distinguishes these distance rules. At vanishing extrinsic curvature in three spatial dimensions, summing over three coordinate planes gives G(U,U) = (3/4) lim ΣD/r⁴ by Gauss contraction. This reconstructs a geometric quantity. Equating it to a matter energy requires an additional law.

## T06 · Constraint classification (provisional, A08–10)

Assume the normal-normal bracket generates a tangential displacement β(N dM−M dN) and the tangential brackets act geometrically. The mixed Jacobi identity then tests the Lie transformation of β. At β=I the symmetric gradients span six shifts. The [symbol calculation](../simulations/overlap_gravity.py) tests ranks 6/6, 18/18 and 30/36. In the minimal rotationally invariant ansatz the trace reversal in three dimensions follows by inverting X ↦ X−I tr X, whose inverse is Y ↦ Y−I tr Y/2. Deriving the ansatz, excluding extra modes and proving nonlinear closure remain open. A rank count cannot establish a propagating graviton.

## T07–T10 · Local energy recovery (conditional, A01–03 and A13–15)

| ID | Result | Evidence |
|---|---|---|
| [T07](patch-energy.md) | The ready-battery corner of the generated patch algebra equals the record span. The largest within-block energy diameter is the exact ambiguity. A proper tensor boundary misses independent interior energy. | Finite proof and dual states |
| [T08](patch-energy.md) | Battery improvement requires repeated gaps. Excluded shift fibers bound the penalty. The sharp uniform width cap is twice the spectral diameter for a fixed start, once for selectable starts. | Finite proof, T09 sharpness, conditional integer prefix lemma in Lean |
| [T09](../models/patch-energy.md) | Sharp level threshold for four interacting qubits. Full pulses return the battery, while weak pulses can give ill-conditioned means. | Proof, exact matrix search, dense pulse check, reduced integer gap in Lean |
| [T10](weak-port.md) | A local perturbation at unchanged spectrum makes an energy term invisible. A matching order of contact defect restores contrast. | Finite proof and numerical checks |

The full quantum proofs await independent review. [Lean](../formal-proofs/)
covers only the listed fragments. [Prior art](../literature/patch-energy.md)
and [the next test](../open-problems/P02.md).

## T11–T14 · Ordered records and dynamics (finite, A01–03, A13–15)

| ID | Claim and scope | Evidence |
|---|---|---|
| [T11](ising-records.md) | Uniform-field Ising thermodynamics leaves a volume-sized singleton ambiguity. Two-site access identifies the rotation pairs. Conditional error-function crossover for the Li et al. series. | Analytic argument, integer cube, four-spin Lean witness |
| [T12](operator-history.md) | With A16, signed jumps determine the diagonal generator modulo component constants. Cubic flip needs 12 sites and 7 energies. | Analytic proof, signed path and torus checks, discrete Lean lemmas |
| [T13](phase-action.md) | In T09 one temporary bit reduces the total action exponent from two to one under a battery amplitude cap. | Analytic lower bounds and exact pulse construction, numerical peak checks |
| [T14](orbit-channel.md) | Orbit support, energy levels and reset criterion for time-averaged channels. No exchange by proper contacts on transverse Ising trees. A square evades it. | Analytic proof, exact shell and square checks, numerical inversion, conditional Lean induction |

Each note includes prior work and limits. The general arguments await
independent review. [P02b](../open-problems/P02.md) and
[O02c](../open-problems/O02.md) remain open.

## T15–T17 · Finite clocks and gate defects

| ID | Result | Evidence |
|---|---|---|
| [T15](autonomous-reset.md) | A17. Exact all-input clock return forbids exchange through a single specified leaf interaction. | Endpoint proof, conditional Lean lemmas, fifth-moment control |
| [T16](clock-tradeoff.md) | A17–18. Approximate readout on every fixed nontrivial transverse Ising tree. Sharp inverse-amplitude time exponent for a calibrated qubit clock. | Analytic bounds, dense four-site star, [separate three-state clock](clock-reader.md) |
| [T17](tapered-mode.md) | O01c. With A13 relaxed to a commutator budget, the unit path admits vanishing defect through a growing patch. Bounded patches retain a positive threshold. | Analytic, dense through eight spins and coefficient tests to 4096 |

These are model-specific results. [Lean scope](../formal-proofs/) ·
[Next experiment](../open-problems/O02.md).

## T18–T21 · Cost geometry and response

| ID | Result | Evidence |
|---|---|---|
| [T18](observation-cost.md) | A19. The perfect local bit cost equals a shortest-path metric for scaled-unitary links, even with coherent control. | Cut-angle proof. Serial metric and comparison lemmas in Lean. |
| [T19](observation-cost.md) | A19–20. One Kramers doublet gives common times. Two allow opposite deficit changes in an irreducible network. | Singular vector proof, rational cuts, propagators and conditional Lean bounds. |
| [T20](cost-curvature.md) | A04, A19, A21. Smooth optical limit, opposite sectional signs and a cubic conversion bias. | Analytic error bounds, symbolic coefficients, finite paths in three planes. |
| [T21](static-response.md) | A05, A22. The spatial constraint requires a pole. In a reciprocal static model the massless projections decide universality. | Linearized argument, numerical controls, integer Gram criterion in Lean. |

[Next tests](../open-problems/P04.md) · [Formal boundaries](../formal-proofs/).
None of these results discharge A11.

## T22–T25 · P09b · Conservation and long-range response

| ID | Result | Evidence |
|---|---|---|
| [T22](shift-gain.md) | A23. Derivative vertices cancel the acoustic pole. Three forward band tests leave a basis rotation. | Analytic proof, exact rank, oscillator and band calculations |
| [T23](energy-copy.md) | A24. Sharp minimum error for copying Ising energies under a commutator bound. Exact independent copies erase bare currents. | Analytic proof, dense witnesses, scalar optimization in Lean |
| [T24](charge-motion.md) | A25. A commuting charge is constant along connected transitions. Screening preserves a gauge redundancy. | Form factors, exact and numerical mode controls, discrete Lean lemmas |
| [T25](constraint-gain.md) | A26–27. Tensor constraints forbid a mass term. Collision tests select energy on participating packets. Linear closure leaves a free tensor speed. | Conditional derivation, symbolic tests, numerical source propagation, finite Lean reductions |

[Next test](../open-problems/P09.md) · [Lean scope](../formal-proofs/).
A26 is an input. A11 and the microscopic gravitational mechanism remain open.

## T26–T29 · P09c and the microscopic test

| ID | Result | Evidence |
|---|---|---|
| [T26](retarded.md) | A26–28. Prescribed exchange is retarded at arbitrary tensor speed. A separate cubic conservation test fixes charge and speed. | Wave equations, tidal pulse quadrature, trilinear polynomial certificate |
| [T27](wave-charge.md) | A26 vacuum plus A29. Weak closure on corrected data forces equal quadratic flux per unit free energy and equal vacuum speeds. | Analytic necessity argument, exact finite transfers, reduced coefficient proof in Lean |
| [T28](band-shift.md) | A25, A30. Two slope tests imply quadratic dispersion. A full periodic shift misses the second test by RMS at least one. | Matrix and refinement checks, analytic bounds and integer cycle in Lean |
| [T29](mixed-shift.md) | A30–31. Reversing the mixed leg detects stress. A local factorization requires six responses in 3D. Temporal averaging suppresses pair leakage. | Exact endpoint, rank and scaling arguments, finite sums and stress variation |

[Review and decisions](../open-problems/P09-review.md) ·
[Bottom-up experiment](../open-problems/P09.md).
No derivation of the number of generators or uniqueness of GR.

## T30–T32 · P09d.1 · A reference that carries stress

| ID | Result | Evidence |
|---|---|---|
| [T30](reference-bound.md) | A32. Correcting a reverse stress signal requires a product of off-sector amplitudes. Four states saturate the bound. | Analytic inequality and finite integer Lean proofs |
| [T31](slot-reference.md) | A33. A finite reference supplies the stress on prepared packets. Two varying rates pass on walker outputs but cannot move the whole apparatus. | Stencil proof, finite-count identity, open-chain calculations, local Lean identities |
| [T32](reader-history.md) | A34. A history clock reads the loops. Coherent repetition gives an asymptotic pointer distinction at high cost. | Analytic control bounds, dense finite evolution and packet error estimates |

[Next test](../open-problems/P09.md) · [Referee log](../open-problems/P09d-review.md).
A successful mixed response does not establish the full algebra.

## T33–T34 · P09d.2 · Which displacements can be observed?

| ID | Result | Evidence |
|---|---|---|
| [T33](mobile-clock.md) | A35. Tunable allocation current, lower bound on mixed error, one relative count detects failure after removing the cyclic origin. | Finite analytic identities, pulses, overlap and quotient matrices, Lean link and recoil proofs |
| [T34](material-reference.md) | A36–37. Local completion for arbitrary positive rod energy, unequal-speed interacting example, sharp conditional comparison bound and reverse mixed failure. | Classical characteristics, symbolic jets, finite algebra in Lean |

[Review](../open-problems/P09d2-review.md) · [Next experiment](../open-problems/P09.md).
The continuum example is independent of the quantum mechanism.

## T35–T37 · P09d.3 · What do interaction coincidences fix?

| ID | Result | Evidence |
|---|---|---|
| [T35](interaction-events.md) | A38. Identical collision logs coexist with unequal tagged speeds. Decoding a classical spatial phase has quartic error while loop separation is quadratic. | Reversible circuit, analytic leading error and finite quantum matrices |
| [T36](echo-geometry.md) | A39. Mixed returns select a common front. Triangle reversal selects ellipsoids. Finite noise estimate and order $1/N$ optimal worst log defect for 3D menus with at most $N$ vertices. | Conditional analytic proof, rational controls, numerical sampling and Lean algebra |
| [T37](incidence-front.md) | A40. Balanced incidence hopping realizes an ellipsoidal reliable vacuum front. Two graphs agree at the front. Detuning spoils the one-particle shape. | Analytic upper bound and packets, finite spectra and overlaps, Lean inequalities |

[Review](../open-problems/P09d3-review.md) · [Next experiment](../open-problems/P09.md).
The observer operations and the propagation medium have separate constructions.

## T38–T41 · Relational foundations · R1, R3 and R2a

| ID | Result | Evidence |
|---|---|---|
| [T38](modular-clock.md) | A41. Conditional modular clock accuracy has a sharp spectral bound, with generic obstruction and noisy variant. The marginal alone is stationary. | Analytic, finite discrimination checks, Lean telescoping and ordered sums |
| [T39](modular-route.md) | A42. An overlapping commutator cycles qubits. Exact alignment with the total generator selects chiral states. All pairs together miss the orientation. | Analytic, matrix tests, Lean permutations and cubic |
| [T40](modular-defect.md) | A43. Information bounds a compensated comparison on typical probes. Rare probes can signal. The corrected bracket costs bandwidth to the power 3/2 in the RMS estimate. | Analytic, quadrature and high precision |
| [T40b](modular-words.md) | A43. Uniformly faithful qubit families have sharp minimum action exponents 1/6 in general and 1/4 with a commuting overlap, for fixed signaling contrast. | Analytic all-word estimate, symbolic series and finite pulse tests |
| [T41](modular-gluing.md) | A44. Two overlapping triple clocks can lack a joint state despite agreeing on every shared measurement. Opposite orientation repairs existence but fails a reset test. | Analytic and exact symbolic matrices |
| [T41b](modular-degree.md) | A44. Exact number-of-copies criterion at fixed handed correlation around one common pair. | Analytic spin reduction, finite spectra, Lean rational elimination |
| [T42](global-clock.md) | A44–45. No faithful extension realizes both chiral marginal clocks on freshly prepared overlap records. The axis-averaged responses have a finite-window discrepancy at h=1. | Analytic, exact matrices, interval estimates and Lean power lifting |
| [T43](classical-clock.md) | A46. Three classical write rules at 16 settings exclude any faithful global clock with both full marginals. Exact agreement forces a bound on hidden coherences. | Analytic, symbolic and numerical checks, Lean bit and spectral identities |
| [T44](classical-history.md) | A47. One faithful model reproduces all shared classical histories and initial triple bit distributions. A later comparison of private bits has a rank obstruction. | Analytic construction, numerical tests, Lean diagonal and branch induction |
| [T44b](delayed-records.md) | A47. Repeated shared resets locate the hidden bit in the exterior. Bounds on the delayed private error improve with the three-level spectrum and a coherent flag. | Analytic and four numerical controls |
| [T45](relational-echo.md) | A48. Local reversible histories recover the same echo distance. A cone volume controls the earliest unconditioned stamp. Matched energy distributions can give opposite changes in that coefficient. | Analytic, exact records and loading ratios, finite dynamics, Lean fronts and decoding |
| [T46](record-brackets.md) | A49. A one-site lag isolates every edge weight in the reverse bracket. Clock words cannot move data independently at identical full readings. | Analytic, signed ring tests and exact diamond ranks, Lean two-clock entry |
| [T47](record-dimension.md) | A50. At degree eight the local horizon can hide zero to four large directions. Deterministic and independently seeded probes have different thresholds. | Analytic, integer controls, Lean deterministic transcript and sharpness |
| [T48](route-reader.md) | A51. Two delayed readers classify invisible orders. A separate runner moves a marker. Both lags obstruct clock-generated shifts. | Analytic, exact matrices and Lean block and lag tests |
| [T49](incidence-load.md) | A52. Four pinned echo comparisons select proportional dilution. One load or the entire first-order test can fail. | Variational proof, slot spectra, Lean row certificates |
| [T50](recoil-readout.md) | A53. Two arrival records give an exact variance and a bound on frozen anisotropy. | Analytic, mobile charge simulation, Lean weighted identities |
| [T51](dressed-source.md) | A54. Source excitations split the quadratic bands in every direction despite identical pinned cones. | Analytic Schur bounds, exact minors and finite solves |
| [T52](record-force.md) | A55. One contact factor predicts attraction and kinetic clock shifts. Matching distant binding fixes a cubic response. | Analytic weak response, diagonalization and Lean scalar tests |
| [T52b](relative-beat.md) | A55. Relative beats remove a visibility divergence. Saturation defeats the next binding test. | Analytic torque and flux bounds, finite and bulk controls |
| [T53](harmonic-binding.md) | A56. An equal-energy visibility criterion selects the coupling of all static binding in a harmonic model. | Analytic equivalence, finite truncations, Lean tuning and graph identity |
| [T54](wave-vacuum.md) | A57. Conditional dimension filter. In the canonical wave model a separated vacuum Hessian obstructs the scalar matching law. | Analytic and numerical controls |
| [T55](surface-reader.md) | A58. A growing detector face retains a one-bit charge test. Fixed click noise erases it. Two-state references restore contrast. | Analytic, heat integrals, finite convolution, Lean algebra |
| [T56](wave-kinetic.md) | A59. Local kinetic and bond changes cannot remove the separated scalar vacuum term in three and four dimensions. | Analytic asymptotics, spectral and lattice checks |
| [T57](local-reader.md) | A60. Bounded-time neutral preparation from an empty medium selects the binding law when energy is balanced through the contacts. | Analytic, two-site dynamics, Lean conditional inequality |
| [T58](paired-wave.md) | A61. A matched fermion sector gives vacuum cancellation, conditional visibility and a finite controller. A localized excitation violates universality. | Analytic, spectra, finite evolution, Lean graph factorization and paired sum |
| [T58b](wave-shell.md) | A61. A thin-face field average loses contrast while measurements across several thick regions resolve charge. | Analytic and free-kernel quadrature |
| [T59](boundary-load.md) | A62. The original trap fails. A gapped replacement counts relaxed occupations under a common scaling and predicts a radar shift. | Analytic, spectral and Green checks, Lean graph algebra |
| [T60](deadline.md) | A63. Thickness, deadline and capture work limit one-bit access. A trapped wave stays exponentially hard to detect. | Analytic and numerical |
| [T61](quantum-load.md) | A64. Ordinary kinetics miss energy. A homogeneous alternative matches boundary energy while suppressing deep clocks. | Analytic, finite basis checks, Lean conditional inequalities |
| [T62](removal-sum.md) | A65. Noncommuting loads can give a positive removal moment, an equal-energy far signal and a finite deadline test. | Analytic, finite spectra and two-port check, Lean moment bounds |
| [T62b](permanent-record.md) | A65. Sharp site threshold for perfect equal-energy discrimination. A bounded-energy local controller faces a quadratic time lower bound. | Analytic, no uniform gap assumption |
| [T63](matched-load.md) | A66. Exactly matched means with distinct exterior statistics on five sites. | Analytic near zero, numerical mixer |
| [T64](regular-charge.md) | A67. At regular drives the monopole classifies asymptotic exterior states. Two uniform controllers and a quadratic obstruction. | Analytic and finite algebra checks |
| [T65](charge-crossing.md) | A68. Three sectors at a crossing defeat mean matching. Separate work and support tests. | Analytic, finite illustration |
| [T66](dimension-wave.md) | A69. Wave dispersion changes which dimensions support a permanent exterior record at finite cost. | Gaussian bounds and heat integrals |
| [T67](gauss-record.md) | A70. Gauss flux passes in every d ≥ 3. Weighted resistance characterizes arbitrarily reliable recovery from one noisy electric snapshot. | Analytic upper bound and converse, network checks, finite Lean identities |
| [T68](flux-reader.md) | A71. Local flags compensate magnetic evolution during a timed charge scan. Fresh offset noise sets the serial contact cost. | Hamiltonian construction and finite plaquette simulation |
| [T69](neutral-energy.md) | A72. All exterior histories can miss neutral energy. A coupled strip has exponential detection time. Calibrated conversion would constrain charge per energy. | Analytic bounds and counterexamples, mode tests, finite Lean identities |
| [T70](moving-cut.md) | A73. Persistent hopping obstructs exact initial records. A shared clock permits two readings with a separate timing cost. | Operator bounds, sparse evolution, finite Lean identities |
| [T71](nested-clock.md) | A74. Equal timing at unequal distances. Random contact operations recover the tree metric and expose shortest paths on cycles. | Analytic, numerical, Lean parity checks |
| [T72](boundary-counter.md) | A75. A resonant counter sees net imports, including binding and loop energy. Exact remaining ambiguity with and without a clock kick. | Analytic, 910-state dynamics, finite Lean calibration and balance |
| [T73](bounded-exchange.md) | A76. Irrational gaps prevent exact finite rigidity. Bounded increments require logarithmically many types for a specified accuracy. | Determinant bound, exact reaction tables, Lean error reduction |
| [T74](band-junction.md) | A77. Three open conversions fix a common additive scattering charge up to scale while speeds can differ. Near closure, the witness becomes rare. | Scattering proof, packet dynamics, finite Lean slope and offset lemmas |
| [T75](mobile-junction.md) | A78. A mobile head permits one residual charge offset. Triple shells give measurable rigidity and a stability estimate. Two bound branches survive. | Analytic proof, quadrature, finite spectra, Lean offset checks |
| [T76](junction-clock.md) | A79. Conditional delay record and speed-independent marked contacts on a tree, given a clock and excited head transport. | Delay covariance, finite packets, Lean visibility and paths |
| [T77](energy-current.md) | A80. Mirror outcomes reverse current at fixed energy and momentum. A further current condition constrains dispersion. | Analytic argument, numerical clock test, Lean scaled arithmetic |
| [T78](releasing.md) | A81. A releasing split removes finite-range count corrections, preserves a closed mirror channel and leaves exceptional global sectors. | Analytic graph and leakage bounds, finite dynamics, Lean reductions |
| [T79](ramsey-motion.md) | A82. Three two-copy exchange and recoil comparisons rule out a shared squared dispersion on a finite ring even with arbitrary energy offsets. | Integer interval certificate, finite detector, Lean determinant implication |
| [T80](record-cuts.md) | A83. Two memories cannot identify a hidden cut. One additional comparator can distinguish crossing ranks. Reaction triples recover a graph under coincidence. | Intertwining proof, algebraic checks, Lean history induction |
| [T81](reciprocal-records.md) | A84. Composite readings give a one-positive form. Two triangles per test direction diagnose reciprocal quantum filters. | Analytic bound, rational counterexamples, Lean cone theorem |
| [T82](collision-kinematics.md) | A85. A Galilean model conserves Lorentzian readings. Changing the sum of rest energies constrains the dispersion with further assumptions. | Analytic collision theorem, controls, Lean drift identities |
| [T83](role-exchange.md) | A86. Compare complex return amplitudes by exchanging two complete collision rails. Common separable dressing fails. A moving elastic correction is forced for a specified first-order vertex. | Analytic scattering, bound poles, quadrature, Lean identities |
| [T84](local-clock.md) | A87. A two-head contact reads a finite relative phase. A constant gap fails to identify inverse momenta. | Scattering and packet numerics |
| [T85](record-transport.md) | A88. A symmetry on sharp records has one common ring map. Three coherent control tests bound residual error including the head. Pooling loses joint records. | Conditional proof and exact elimination |
| [T86](exchange-loops.md) | A89. Equal-occupation comparisons probe cycles of bounded length. A six-channel example needs three coherent uses. | Exact copy bound and enumeration |
| [T87](inverse-band.md) | A90. Independent moving profiles fit every finite set of sharp collisions and the pole, yet fail a calibrated packet test. | Analytic obstruction, interpolation and numerical fit |
| [T88](common-source.md) | A91. A static common source produces a signed delay record. A fixed window loses contrast with distance. | Asymptotic analysis, finite mode deadline and quadrature |
| [T89](local-loop.md) | A92. Two ports can bound a translation error. Correlating conserved counters with input order restores ideal loop visibility. | Finite proof, optimization and contact simulation |
| [T90](storage-probe.md) | A93. Equal relaxed sources force one coupling in a scalar family. Identical frozen data allow different quantum transitions. | Analytic converse, energy bound and numerical spectra |
| [T91](relational-faces.md) | A94. Infer contacts and irregular cyclic marks from conditional two-register coherences. Unobserved spin permutations hide interaction energy. | Qubit classification, inverse formula, partial traces |
| [T92](order-meter.md) | A95. Compare the orders with finite work stores. A projected phase costs leakage. Stationary histories leave the rate law ambiguous. | Constraint and release, spectral bound and exact shell numerics |
| [T93](hidden-stress.md) | A96. Making the bonds responsive transmits the hidden load to another register. Universal leading gain can fail at finite coupling. | Perturbation theory and matched ground energies |
| [T94](split-rigidity.md) | A97. In a product-link class a midpoint test forces axis transport or reversal. A dressed flip restores exact ground-sector partition independence. | Finite spectral proof, bound checks and reduction |
| [T95](return-clock.md) | A98. Recover a rate at fixed ready energy. Certify an identical whole return qubit at different ranges. Sufficient finite clock under a size bound. | Resolvent, integer certificate, interpolation |
| [T96](current-witness.md) | A99. Opposite internal currents have equal full energy statistics. A stationary two-copy test identifies the occupied flip and source commutator. | Operator proof, spectral and commutator checks |
| [T97](moving-exchange.md) | A100. Under an additive internal reaction test the scalar must include exchange energy. A kinetic gain survives. | Three-state proof, Lean, 384-state propagation |
| [T98](clock-ratio.md) | A101. Two local readings of the same loaded clock give disjoint limiting distance bands and test the kinetic gain. | Asymptotics, propagation and rare-event costs |
| [T99](frontier-walk.md) | A102. A reversible finite controller recruits archive cells. Bound a single prefix observation. | Path reduction, spectral argument, local checks, Lean bookkeeping |
| [T100](self-model.md) | A103. A learned differential body response predicts every five-port modification. All intact tests still leave four choices. | Exact finite counts, Lean steering and channel results |
| [T101](causal-pair.md) | A104. A common scalar history can mask a two-ibit difference in IIT 4.0 system integration at one grain. | Exact basis cuts, projectors and Lean subclaims |
| [T102](edge-scan.md) | A105. Recover all 36 alternating path metrics with one ternary edge code. A fixed binary table yields at most 23 classes. | Lean recovery, finite search and tap control |
| [T103](loaded-observer.md) | A106. A local field sees a change in turn energy but may miss a change in computational result. | Path intertwiner, analytic proof and finite propagation |
| [T104](calibration-drift.md) | A107. Paid diagnostics cost 1.5 expected contacts at the clean optimum from horizon four. | Lean recursion, exact noisy policies and finite propagation |
| [T105](integration-budget.md) | A108. Fixed norm allows unbounded integration. A directed COPY cycle has system score two and growing structure. | Permutations, partition proof, exact checks and Lean reductions |
| [T106](integration-geometry.md) | A109. Conditional geometric bounds from causal cuts, optical range and weak influences. | Likelihood argument, Lean graph and line steps, finite controls |
| [T107](gravity-access.md) | A110. A common intervention code and a light-sheet entropy bound constrain scores, area loss and span. | External entropy inputs, analytic reduction, Lean integer comparisons |
| [T108](three-readings.md) | A111. A finite history admits replay. A self-test separates body and source. Broken calibration can preserve prediction and write detection. | Lean protocol and trit identities, finite controls, external counting |
| [T109](path-calibration.md) | A112. A line identifies a common write and locates drift in separate tasks exactly when n > 2t. | Lean equivalence and both directions for all nontrivial groups, permutation checks |
| [T110](law-discovery.md) | A113. A fixed law preserving the gate defeats each adaptive full-law learner. Finite-support convergence can coexist with no finite stopping certificate. | Lean diagonal, replay and finite-support proofs |
| [T111](law-discovery.md) | A114. Growing search selects the earliest correct total predictor or escapes every fixed prefix. | Lean finite search, limit and missing law |
| [T112](law-discovery.md) | A115. Learning survives reversible extension and reordered evidence. A closed finite reversible orbit cannot permanently repair an initial readout error. | Lean recurrence, bijection, retention and prefix equivalence |
| [T113](law-discovery.md) | A116. Individual influences are learnable. Finite locality is undecidable in the limit across all tables. Unknown finite width suffices for recovery. One internal tap resolves the working gate ambiguity. | Lean intervention, locality, circuit and impossibility results. Exact staged tests |
| [Comparison](closed-light.md) | Closed Maxwell waves, topology and a proposed electromagnetic coupling. | Independent geometry and arithmetic checks |

[R1p/R3p](../open-problems/Relational.md) · [P09d.18](../open-problems/P09.md) · [Review through R2a](../open-problems/Relational-review.md).
These results distinguish conditional readings, active gates and genuine histories. The engineered dynamics in T45 still needs a physical selection principle. An independent spatial translation remains open.
