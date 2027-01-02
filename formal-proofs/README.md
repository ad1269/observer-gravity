# Lean 4

Run `lake build` here using Lean 4.19.0 and Std. The build prints the axioms of each statement.

| Declaration | Verified content | Boundary |
|---|---|---|
| hiddenEnergy | Equal records with unequal energy rule out an exact decoder | Arbitrary functions, no metric |
| recover | Constancy on fibers implies recovery for a surjection | Classical choice, no efficient algorithm |
| commutingLift | Commuting physical actions force commuting logical actions under an injective intertwiner | No norm or leakage estimate |
| midpointBound | Integer price inequality from two accounting premises | The cut geometry premises remain external |
| [Port](ObserverGravity/Port.lean) | selection, historyBlind, copyControl, sharpGap, noDecoder | Integer two-bit model. Entry balance on both spectator blocks, scalar zero laws, finite sums and free phases. Includes every final apparatus effect. The gap is proved on basis fibers. |
| [Ladder](ObserverGravity/Ladder.lean) | directFlip, tightShell, exactGap, exactShellGap | Integer signs and shell arithmetic. Visibility is between direct and shell flips. Reduction from quantum records is external. |
| [Excursion](ObserverGravity/Excursion.lean) | firstExit, sharedShift, band | Integer cumulative shifts and spectral fibers. The operator norm-test implication is an explicit premise. |

In the P01 axiom report from Lean 4.19.0, copyControl has none.
selection, sharpGap, tightShell, signBound, signMatch, signDiff and
exactGap use propext and Quot.sound. The remaining printed new
declarations additionally use Classical.choice. These proofs do not
formalize the quantum algebra, the general minimax bound, T10 or
the proposed P02 leakage estimate.

## O01

| File | Formal content | External steps |
|---|---|---|
| [Ising](ObserverGravity/Ising.lean) | Four-spin path at cosine 3/5 and sine 4/5. Scaled orthogonality, magnetization, eigenbasis, seam entry 576, singleton contact restriction, finite pullback histories, indistinguishable extremal columns of energies −3 and +3, bare copy. | Apparatus-block laws abstracted with a consistency witness. The necessary entry equation follows from conservation. No complex matrix library instantiation, thermodynamic limit or cubic lattice theorem. |
| [Echo](ObserverGravity/Echo.lean) | Integer balance, matched lift on unrestricted ticks, path integration up to constants, mixed difference and neighbor dependence | Choosing available levels, quantum gate realization, exponentials and error bounds are analytic |
| [Shell](ObserverGravity/Shell.lean) | Central-coefficient polynomials in double commutators, induction extracting separate battery conservation, concrete noncommuting integer matrix certificate | T14 supplies the layer certificate on each tree analytically |

The O01 build printed 43 reports. In Ising,
dimer, orthogonal, seam, extremal and bareReader need no axioms.
All other Ising reports and all Echo reports except liftInv use
propext and Quot.sound. liftInv also uses Classical.choice.
Shell.polynomialComm and Shell.batteryComm use propext, the two
matrix checks also use Classical.choice and Quot.sound. No proof
placeholders. The T13 action bounds have no Lean formalization.

## O02

[Autonomous.lean](ObserverGravity/Autonomous.lean) proves firstMoment,
secondMoment, intertwine, clockStep, derivativeContact and offLevel
from explicit endpoint identities. The first derivative argument is
used to obtain equal trigger compressions. The separate fifthMoment
lemma assumes zero trigger-axis compression on both branches, free
intertwining, tensor and involution laws and a cancellable clock
coefficient. It transports the second column and expands its energy
matrix elements. Example.ticking instantiates the basic flight
assumptions on an integer two-state clock.

[ClockBounds.lean](ObserverGravity/ClockBounds.lean) verifies the
integer revival obstruction, the roots of the three tridiagonal
determinants (scale 40, quadratic coordinates), and the noDischarge
kernel argument conditional on saturation, positivity, the leaf block
being onto and the discharged block intertwining.

The clean Lean 4.19.0 build printed 54 reports. Of the 11 additions,
fifthMoment, Example.ticking and qubitParity use propext and Quot.sound.
The other eight report no axioms. The Pauli substitution, instantiation
on complex Hilbert spaces, matrix exponentials, asymptotic estimates
and T17 are outside these proofs. See [T15](../theorems/autonomous-reset.md)
and [T16](../theorems/clock-tradeoff.md).

## P04 and P09

* [Relay.lean](ObserverGravity/Relay.lean) checks attainment, metric
  laws, a sharp potential certificate, two-menu comparison and a
  surviving-minimizer test for connected reciprocal integer steps.
* [Hinge.lean](ObserverGravity/Hinge.lean) checks the orbital cuts,
  widths, timing penalty and equality case given the two angular
  inequalities. Times are in eighths with a common denominator.
  The direct schedule attains the relaxation. The final two lemmas
  check rational cosine ranges and signs relative to one half.
* [Doublet.lean](ObserverGravity/Doublet.lean) proves the scalar Gram
  identity from conjugate column relations and elementary scalar
  laws, with an integer instance.
* [Response.lean](ObserverGravity/Response.lean) proves the pairwise
  Gram contrast, zero criterion and equal-gain equivalence for any
  finite list of integer mode pairs. A concrete witness separates
  diagonal agreement from equality of all entries.

Lean 4.19.0 printed 78 reports in a clean build. Of the 24 new reports,
seven are axiom-free. The others use subsets of propext, Quot.sound
and Classical.choice. All ten Relay reports and Hinge.time_bound
include choice. The Schrödinger inequality, physical implementation,
Regge angles, continuum estimates and static susceptibility are
analytic arguments. See [T18–19](../theorems/observation-cost.md),
[T20](../theorems/cost-curvature.md) and [T21](../theorems/static-response.md).

## P09b

* [CopyBound.lean](ObserverGravity/CopyBound.lean) solves the scalar
  relaxation of T23, including the equality cases, stronger residual
  bounds and witnesses, on a common rational grid for the square root
  of the commutator parameter, second moment and correlation.
* [Charge.lean](ObserverGravity/Charge.lean) proves the integer matrix
  element relation under endpoint eigenvalue rules, constancy along
  nonzero transitions when the maps commute, a bandwidth inequality
  and the finite affine reaction test of T25.
* [Tensor.lean](ObserverGravity/Tensor.lean) proves the vacuum scalar,
  mixed, longitudinal and trace coefficient eliminations for integer
  representatives. It preserves a free wave stiffness and a trace
  improvement and exhibits a false one-radius solution.

Lean 4.19.0 printed 96 axiom reports on the clean build. Of the 18 new
ones, three use no axioms, two use propext, ten use propext and
Quot.sound, and three additionally use Classical.choice. The
Hilbert space estimates, continuum limits, collision lemma, field
equations and physical reading of the coefficients remain outside
Lean. See [T23](../theorems/energy-copy.md), [T24](../theorems/charge-motion.md)
and [T25](../theorems/constraint-gain.md).

## P09c and the band test

[WaveCharge.lean](ObserverGravity/WaveCharge.lean) has two parts.

* For [T27](../theorems/wave-charge.md), **commonGain** proves the
  last coefficient inference in any type with the stated left unit
  and right cancellation at nonzero factors. The inputs include the
  reduced identities and kinetic coefficient test. **consistent**
  supplies an integer witness. **neutralControl** and **mixedControl**
  separately omit the kinetic and tensor mixed tests at squared speed
  four. These controls are algebraic, without interacting Hamiltonians.
* For [T28](../theorems/band-shift.md), **Ring.telescoping** keeps the
  end correction for the sum and squares. **Ring.ringBounds** gives
  the cleared mean, worst-edge and RMS bounds on a common integer
  grid. **Ring.sharp** attains them. Form factors, Hilbert spaces
  and continuum analysis are outside the formalization.

Of 105 clean-build axiom reports, nine are new. The gain inference
and the two unequal-speed controls use no axioms. The witness,
nonnegative squares and sharpness use propext. The other three
use propext and Quot.sound. No custom axioms or proof placeholders.

## P09d.1 · Leakage and the moving reference

* [Reference.lean](ObserverGravity/Reference.lean) proves [T30](../theorems/reference-bound.md)
  after representing the real products as integer channels. Endpoint
  decomposition from the two given contractions, finite sum inequalities,
  a product bound, positive-signal exclusion and an exactly commuting
  four-state witness saturating the sum bound. Energy and shift scales
  must be cleared consistently, with product units for tolerance.
* [Slot.lean](ObserverGravity/Slot.lean) verifies [T31](../theorems/slot-reference.md)'s
  three-link flip amplitudes, count transport, the telescoping count
  identity, the first bond variation and a fixed-strength control.
  The ready state is an unnormalized constant in the link X basis.
  This calculation uses real matrix entries for the generator iY.

Clean Lean 4.19.0 build with 119 printed axiom reports. All 14 added
reports use propext and Quot.sound. Complex norms, slot normalization,
nonlinear remainders, limits, clock synthesis and terminal readout
remain outside these proofs.

## P09d.2 · Transfer and relative comparisons

* [Mobile.lean](ObserverGravity/Mobile.lean) proves the two-column
  commutator of twice each link rate, ready transport and mixed
  response, the four-cell stencil, and a sum of squares on every
  nonempty finite path with zero exterior link sums.
  **chainBound** uses four times the spacing times each flip residual.
  The link variable is the sum of its two rates' profile values,
  twice the average. [T33](../theorems/mobile-clock.md) restores units.
* [Relational.lean](ObserverGravity/Relational.lean) proves the
  four-site zero-momentum recoil polynomial and lower bound.
  For [T34](../theorems/material-reference.md), **entries**, **common**
  and **gap** use the four transverse comparisons to bound a two-by-two
  discriminant. **sharp** and **split** check saturation and the failure
  of axis probes alone. All use integer units. The continuum reduction,
  response as an observable, spectrum interpretation, complex
  operators and estimates for real coefficients are analytic.

Clean Lean 4.19.0 build. Of 138 axiom reports, the 12 new Mobile
and first two Relational reports use propext and Quot.sound.
The three comparison implications additionally use Classical.choice.
The two concrete comparison examples use no axioms.

## P09d.3 · Cleared arithmetic for T36–T37

* [EchoCone](ObserverGravity/EchoCone.lean) verifies the mixed comparison, chord products, three-point rigidity, symmetric error bounds on the cleared numerator and the two-point counterexample.
* [Cycle](ObserverGravity/Cycle.lean) relates anchored triangle balance to a potential, propagates it to all triangles under positivity and checks the midpoint defect of a chord product.
* [Incidence](ObserverGravity/Incidence.lean) verifies finite sum residuals, strictness and saturation, a directional Cauchy inequality, a near-sharp family and the detuned axis square, bound and equality.

The inputs are integers with denominators cleared where applicable.
Convex body reconstruction, the interpolation and volume estimates,
the physical propagation and readout model, and quantum norms are
analytic arguments in [T36](../theorems/echo-geometry.md) and
[T37](../theorems/incidence-front.md). [T35](../theorems/interaction-events.md)
uses analytic and simulation evidence.

Lean 4.19.0 built with 161 reports including 23 new ones. The new
reports use propext and Quot.sound, with the following exceptions.
EchoCone.echo and Cycle.cancel use only propext. EchoCone.twoPoints
uses no axioms. EchoCone.stability and Cycle.nonconstant additionally
use Classical.choice. No new axioms were introduced.

## R1, R3 and R2a · Finite modular calculations

* [ModularClock](ObserverGravity/ModularClock.lean) proves additive telescoping and periodicity of a conditional orbit with invariant sum. Weighted and spectral inequalities on arbitrary integer lists verify the cleared amplitude comparison in [T38](../theorems/modular-clock.md).
* [ModularRoute](ObserverGravity/ModularRoute.lean) proves swap and cycle identities on arbitrary amplitude functions, intertwining with a spectator and the integer polynomial steps for [T39](../theorems/modular-route.md). The scalar evaluation of the exponential is analytic.
* [ModularDegree](ObserverGravity/ModularDegree.lean) proves the square slack, rational feasibility elimination, two-copy and limiting inequalities for [T41b](../theorems/modular-degree.md).

Clean Lean 4.19.0 build with 176 reports. Of the 15 new reports,
involutions, cycle, pulseValue and route use no axioms. telescope
and periodic use propext. The other nine use propext and Quot.sound,
with Classical.choice additionally in substitute and two. No custom
axioms. Matrix logarithms, the general discrimination argument,
modular transport bounds, entropy and the spin reduction remain
analytic. Symbolic Python checks have separate status.

### R2b

[GlobalClock](ObserverGravity/GlobalClock.lean) proves the power induction
given compression, a faithful norm splitting and matching moments, then
a common functional and an explicit contradiction for opposite bit values.
The [T42](../theorems/global-clock.md) application derives the inputs
analytically. The spectral calculation, rate, interpolation, matrix
certificate and robust estimates are outside Lean. Clean Lean 4.19.0
build with 179 reports including three new ones. The induction uses
no axioms. The two consequences use Quot.sound.

### R2c

* [ClassicalBits](ObserverGravity/ClassicalBits.lean) verifies the
  bit-count and shifted projectors on joint eigenspaces, the selected
  branch and dephasing coefficients of [T43](../theorems/classical-clock.md).
  For [T44](../theorems/classical-history.md) it checks both diagonal
  marginals after clearing denominators, flag decoding and induction
  over arbitrary branch sequences given one-step intertwining and closure.
* [ClassicalSpectrum](ObserverGravity/ClassicalSpectrum.lean) proves that
  three complete spectral resolutions with the bandwidth in T43 §5
  have common orthogonal layers and decomposes each energy level.
  Orthogonal projection onto the stated spans is an explicit input.

Clean Lean 4.19.0 build with 191 reports. Of the 12 new reports, eight
use no axioms. The diagonal marginal identity and the three spectral
reports use propext and Quot.sound. No custom axioms. The operator
inferences from sharp data, moment argument, rate, thermal weights,
trace-norm bound and quantum realization of the history hypotheses
remain analytic.

## R1b, R3b and R4a · T45–47

* [RelationalEcho](ObserverGravity/RelationalEcho.lean) checks 13 statements on reversible scalar updates, first hits, shortest-path multiplicities modulo a supplied modulus, the Boolean repair, relays and clock differences. A rooted layer certificate is input. Path reversal and certificate construction, register allocation, legal-cut transport, unitary dynamics and the loading calculation in [T45](../theorems/relational-echo.md) are analytic.
* [RecordLag](ObserverGravity/RecordLag.lean) checks five statements on the signed two-clock products, the full finite reverse entry and its scaling by an integer. The reduction to two clocks on any graph is the height argument of [T46](../theorems/record-brackets.md).
* [RecordDimension](ObserverGravity/RecordDimension.lean) checks 11 statements including short return, periodic lifting, the deterministic root history, classifier failure and a translating witness. The channel argument and volume exponent in [T47](../theorems/record-dimension.md) are outside Lean.

Clean Lean 4.19.0 build with 220 axiom reports. Of 29 additions six use no axioms. The others use only propext, Quot.sound and Classical.choice in subsets. No custom axioms or proof holes.

## T48–54 · Relative records and static response

Lean 4.19.0, Std, clean build with 252 axiom reports. Of the 32 additions, three are axiom-free and the rest use subsets of propext, Quot.sound and Classical.choice.

* [RouteReader](ObserverGravity/RouteReader.lean), six reports. Two-reader block commutant and the two lag residuals in cleared components. The operational reduction, probabilities and paid runner are external.
* [IncidenceLoad](ObserverGravity/IncidenceLoad.lean), seven. Cleared integer two-load identity and row rigidity, shared incidence, one-load failure and flat variational minimum. The four experimental comparisons and matrix proof are analytic.
* [RecoilReadout](ObserverGravity/RecoilReadout.lean), seven. Integer weighted pair variance, equality criterion, reconstruction and a blind example. The quantum measurement and norm bound are analytic.
* [ClockCharge](ObserverGravity/ClockCharge.lean), five. Calibrated connected increments, interaction contrast, parity cancellation and feedback tuning. Spectral response, resolvents and torque remain analytic.
* [HarmonicBinding](ObserverGravity/HarmonicBinding.lean), seven. Scalar energy defect, tuning, comparison necessity, square response and the graph product rule. The oscillator ground state, infrared visibility and choice of comparison menu remain analytic.

T51, T52b and T54 have no standalone Lean formalization. See the [result ledger](../theorems/README.md) for the evidence boundaries.
## T55, T57, T58 · Finite parts

[SurfaceReader](ObserverGravity/SurfaceReader.lean) adds 15 axiom reports. Two use propext alone, the rest propext and Quot.sound. Clean build total 267. Integer statements include factorization and the sign ambiguity of intensity, equal nonnegative inferred charges on a distinct-binding pair, the squared error budget, graph exterior equality, a conditional preparation-time inequality with denominators cleared, the signed-profile quadratic form and mode sum. The real measurement maps, growth estimates, spectral pairing, ground states and evolution bounds remain analytic. T56 and T58b have no Lean spectral proof.

## T59, T61, T62 · Finite parts

[BoundaryLoad](ObserverGravity/BoundaryLoad.lean) adds 25 axiom reports. One uses propext alone, 22 also use Quot.sound and two additionally use Classical.choice. Clean build total 292. The integer statements cover a finite boundary identity, bilinear matter, reciprocity and one-site increments, calibrated transition paths with an anchor, the upper-trap form bound and occupation concavity under variational premises. They include a subtracted virial identity, the cleared local decay step and moment bounds for finite spectra with nonnegative integer gaps and weights. The spectral identity is an input to the last implication. The quantum operators, existence proofs, infinite graphs and detector arguments remain analytic.

## T63–65 · Finite estimates

[MatchedLoad](ObserverGravity/MatchedLoad.lean) adds 20 axiom reports. Fifteen use propext and Quot.sound, four use propext alone and one uses neither. Clean total 312. Integer formulas with denominators cleared cover the spectral resolvent bound and cutoff weight, cancellation of a common source, and a local transition bound from projection onto a common exterior reference with finite real amplitudes. A separate example has equal means and disjoint supports. The proofs do not construct the interacting ground states, establish the thermodynamic estimates, implement a controller or prove T66.

## T67 and T69 · Finite identities

[GaussRecord](ObserverGravity/GaussRecord.lean) adds 19 axiom reports. Three use propext alone and sixteen also use Quot.sound. Clean total 331. Integer proofs cover discrete summation by parts and measured charge, the weighted minimum given a potential certificate, the cleared estimator identity, square costs and one-link ambiguity. The finite gap and leakage identities include an explicit three-state example where compression loses a commutator. They do not construct the gauge Hilbert space, derive the statistical or large-box estimates, verify T68 dynamics, or prove the neutral strip and conversion bounds.

## T70–74 · Finite transfer and exchange

[Transfer](ObserverGravity/Transfer.lean) adds 20 axiom reports. Seventeen use propext and Quot.sound, one uses propext alone and two use neither. Clean total 351.

* T70. Integer screening, the contact transposition and timing pointer induction, and a binary real tag identity with denominators cleared.
* T71. Boolean path telescoping, an odd cycle obstruction and an endpoint criterion given reference walks.
* T72. Entrywise conservation and offsets on connected components with a calibrated port, an error bound along paths, nested accounting under local continuity and a two-battery example.
* T73. Propagation of integer discrepancy bounds through a binary conversion tree.
* T74. Common slope from one-step redistributions on finite equally spaced levels, plus exact and approximate elimination of three offsets.

No Lean statement proves the autonomous quantum dynamics, detector performance, determinant or asymptotic arguments, measurable functional equation, scattering theory or threshold law.

## T75–77 · Recoil and the clock

[Junction](ObserverGravity/Junction.lean) adds 19 axiom reports. Seven use none, five use propext and Quot.sound, and seven additionally use Classical.choice. Total 370.

* T75. Integer residual after clearing denominators, two and three split laws, a non-energy assignment, elimination with an unchanged controller and sharp two-budget bounds.
* T76. Shifted gap, complex Cauchy–Schwarz on a finite list of integer amplitude pairs, visibility with orthogonal leakage, arbitrary Boolean potential and induction on routes including excited head hops, and an odd-link counterexample.
* T77. Equal scaled energy and momentum, opposite scaled outgoing currents for supplied mirror data.

The dispersion, scattering, visibility as a detector statistic, bound spectrum, locality of the physical marks, stability integral and continuum argument are outside Lean. The opposite-flip repair is checked separately by integer matrices.

## T78–82 · Reference comparisons and motion

[RelationalMotion](ObserverGravity/RelationalMotion.lean) and [FilterMotion](ObserverGravity/FilterMotion.lean) add 35 axiom reports. Five use none, four use propext, 23 use propext and Quot.sound, and three also use Classical.choice. Clean total 405.

* T78. Releasing and parity offset equations plus scaled arithmetic for the surviving mirror channel.
* T79. Reference subtraction, fixed-projection clock gap, shifted balance and the three-row determinant implication. The physical determinant sign uses Python integer intervals.
* T80. Intertwining of all operation words and the tag contrast given the spin weights.
* T81. Integer bilinear batches, calibrated crossed ratios, extension to signed directions, strict negativity after removing the invisible subspace, a passing model and a failing three-standard example. Filter cycle necessity, diagonal identity and flatness given the spectral lower bound.
* T82. Equal-norm midpoint rigidity, the Galilean identity, cancellation of the energy coefficient and a dispersion reduction for two inferred components.

No formalized operator Schur complement, scattering support, real signature theorem, packet propagation, leakage bound or spacetime derivation. The integer statements use exact data after clearing common denominators where applicable.

### T83–86

[RoleExchange.lean](ObserverGravity/RoleExchange.lean) adds 18 statements.

* T83. Additive swap, interference and polarization identities, packet variance subtraction, two-spread correction and error. Rationalization of the virtual propagator, scaling and sign implications, a finite positive-sum obstruction and the second-order numerator.
* T84. Three-outcome Bayes arithmetic in the measured regime.
* T85. Parity preservation, decoding and accumulation of error on a path of exact and approximate comparisons with a supplied integer distance.
* T86. Congruent shift counts must coincide below the winding threshold. At threshold only the extreme pair can differ.

These finite implications use integers after clearing denominators where needed. There is no kernel proof of wave operators, integrals, operator-norm transport, bounded copy tomography or physical realization of the controls.

### T87–90

[Storage.lean](ObserverGravity/Storage.lean) adds 16 statements in Lean 4.19.0.

* T87. Channel normalization cancellation, the sign of a complex product's imaginary part and joint vanishing of the two return errors.
* T88. Sum and contrast of the two sign channels in each real quadrature.
* T89. Dark eigenvector on six addresses, conservation and erasure in correlated counters and a path length bound.
* T90. Cancellation in the spectator beat, the stationary energy identity, strict ordering and the matched-source converse, rank-one reflection loss, and the implication of a supplied hopping bound for a saturated test.

These are integer statements with denominators cleared as needed. The wave operators, analytic continuation, interpolation, spectral gap estimate, sign of the pole derivative, variational minimum, detector and continuum limits remain outside Lean. The analytic assumptions are spelled out in the associated notes.

### T91–94

[Relations.lean](ObserverGravity/Relations.lean) adds 16 integer results. Use common denominators and consistent units when passing from the analytic formulas.

* T91. Mixed difference of squared lengths, imaginary part of the triangle closure and uniqueness after clearing denominators.
* T92. Port sum, charge compensation, allowed battery levels and return condition, orientation and a scalar phase inequality.
* T93. Three-direction test for the symmetric part and the cancellation and transverse identities for a rotation plus dilation.
* T94. Cubic loss, midpoint equality, classification of zero subset sums, elimination of the discarded weight from two bounds and the implication of vanishing cost.

The partial traces, identification of a circle, quantum program, operator norm estimates, energy perturbation series and spectral computations are outside Lean. In particular the midpoint theorem in Lean takes the two spectral inequalities as hypotheses.

### T95–98

[MovingExchange.lean](ObserverGravity/MovingExchange.lean) adds 13 statements. The key result **reaction** starts with equality of two explicit three-by-three matrix products and proves proportionality in every entry, including the exchange and conditional reaction. Integers represent common rescalings. Other statements verify reciprocal quadratic injectivity, rail counting and parity, conjugation of a real quadratic form, two-copy subtraction, a finite sum of squares, cancellation and positivity of the response coefficient, a wedge relation and the scalar distance-band separation. The clean Lean 4.19.0 build reports only propext, Quot.sound and, for distanceBands, Classical.choice among these results.

The clock interpolation and contraction proof, spectral averaging, nested operator expansion, limits, numerical tolerances, preparation and physical interpretation remain external.

### T99–103

32 additional statements in Lean 4.19.0 with Std. Six have no axioms, 23 use propext only and three use propext with Quot.sound.

* [SelfModel.lean](ObserverGravity/SelfModel.lean) checks the increment of the write index, saved-state injectivity and finite port arithmetic. **learned** identifies the matching command from two equality scans and one internal comparison scan, for any hidden nonzero body slope and every new context and displacement. **samePassive** and **singleWinner** give a family with identical intact pilots and mutually exclusive displaced solutions. **strictRefinement** and **followUp** check the extra channel.
* [CausalPair.lean](ObserverGravity/CausalPair.lean) counts fair replacements through the three cuts, checks loss ties, the two-tap readout, the absence of a flagged fixed point, number preservation and odd pulse factors. **allPowers** is an abstract induction given an intertwiner.
* [EdgeScan.lean](ObserverGravity/EdgeScan.lean) covers the six permutations, proves the 36 allowed two-channel words determine both permutations, counts 23 distinct first-channel words and checks one collision.

The legal path induction, Bessel estimate, memory and prior bounds, 512-table maximum, IIT interpretation, energy spectra, construction of the field intertwiner and continuous propagation remain outside Lean. No theorem assigns subjective experience to a physical system.

### T104–107

35 additional axiom reports on Lean 4.19.0 with Std. Six are axiom-free, six use propext only, 18 use propext with Quot.sound and five also use Classical.choice.

* [Drift.lean](ObserverGravity/Drift.lean) checks the passive ambiguity, repairs, pair test, charge identity and the exact clean loss recurrence including both all-horizon values. The decision model, noisy optima and history implementation are external.
* [IntegrationBudget.lean](ObserverGravity/IntegrationBudget.lean) checks the involution, independent replacement criterion, two run inequalities, conditional winner and structure accounting. The run decomposition, IIT identification of distinctions, spectral generators and exclusion remain on paper.
* [IntegrationGeometry.lean](ObserverGravity/IntegrationGeometry.lean) derives consequences of the normalized cut inequality, strong connectivity, the line bound given its crossing count, optical gap summation and a complete yet dormant example. Likelihoods, geometric embeddings and the optical integral are external.
* [GravityAccess.lean](ObserverGravity/GravityAccess.lean) proves integer-scaled entropy arithmetic, the forward and inverse bounds, the two-neighborhood cap and finite examples. Readability, entropy and neighborhood packing premises are inputs. Lean proves neither a gravitational entropy law nor a correspondence with experience.

## U1–U2 · Learning from inside

* [InsideView.lean](ObserverGravity/InsideView.lean) gives three results on finite deterministic action histories. The tape may be chosen separately for each policy and horizon. The active impossibility result assumes a matching successor relation.
* [ThreeReadings.lean](ObserverGravity/ThreeReadings.lean) gives 16 reports on masked trit observations, body and source prediction errors, reconstruction, transfer, injectivity of exact delayed codes, comparison, private writes, stable differences and drift ambiguity. The controller schedule and switch law are supplied. Counting, independence and the physical realization are external.
* [PathCalibration.lean](ObserverGravity/PathCalibration.lean) gives seven reports including **sharp** and **writeSharp** for every nontrivial group, positive path length and natural fault budget. Exact edges and a bound on changed sites are assumptions. The finite decoding implementation and link-deletion extension are external.

## U5 · Law discovery and its limits

50 additional axiom reports on Lean 4.19.0 with Std. Eleven use propext alone, seven use Quot.sound alone, 14 use both and 18 use both with Classical.choice.

* [DiscoveryLimit.lean](ObserverGravity/DiscoveryLimit.lean) gives 13 reports. The adaptive diagonal fixes the first four responses and defeats simultaneous correctness on all inputs at every stage. Separate statements cover sequential prediction, a public inverter and finite-support identification without certification.
* [RankedLaws.lean](ObserverGravity/RankedLaws.lean) gives five reports. The finite search uses a sentinel. Eventual index stabilization requires a correct member of the supplied list. The missing-law and escape results hold for arbitrary total lists.
* [LearningArrow.lean](ObserverGravity/LearningArrow.lean) gives seven reports. They cover period, retention, permanent readout, a bijective archive lift with exact forward simulation and the longest available prefix under evidence inclusion. The latter applies to fixed scans.
* [LocalDiscovery.lean](ObserverGravity/LocalDiscovery.lean) gives 19 reports. They cover pointwise success, exact finite-width recovery in both directions for this learner, the shorter-block test, bounded witness detection and eventual single-site influence answers, adaptive finite-width twins with the same gate, fixed NAND wiring, circuit transfer, correction and masking. The hidden-port extension derives the compatible raw gates from the finished truth table, then proves the necessity and sufficiency of one raw tap in that case. The larger decision tree is external.
* [LocalityTest.lean](ObserverGravity/LocalityTest.lean) gives six reports. A static target preserves four hardware entries, reproduces all provisional histories and defeats any proposed eventual finite-width classifier on the unrestricted family.

The point-query interface is formal. Its implementation as a line, the completeness of preparation, the interpretation of a bit flip as a site intervention, the staged gate traces, the cost counts and the claims about effective evaluation are external. There is no proof of an autonomous physical implementation, a thermodynamic arrow or a criterion for experience. See [scope and controls](../theorems/law-discovery.md).
