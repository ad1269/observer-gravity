# Progress

**Active** [U3](open-problems/Inside.md#u3--which-interventions-can-i-trust), [P09d.18](open-problems/P09.md) and [R1p/R3p](open-problems/Relational.md) · **Parallel** [R6i](open-problems/Relational.md#r6i), R2d.2, [P09d.4](open-problems/P09.md), P04b, [O02c](open-problems/O02.md), [P02b](open-problems/P02.md) and R04 · **Last baseline** 2027-01-02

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

## 2026-12-30 · O01a–b and P02a · Local probes and protected dynamics

**Baseline.** [039ea71](https://github.com/ad1269/observer-gravity/commit/039ea71f8e678e68c8561c4a1d1c2cb623327079).
Keep A13–15. Add A16 only for inversion from verified sign flips.
Every note gives its prior work, assumptions and limitations.

**O01.** [T11](theorems/ising-records.md) preserves every uniform-field
partition function and changes the singleton ambiguity from zero to
the full spectral diameter. It includes a separate conditional
error-function limit for the Li et al. pressure series. Common waits
give no new neutral records. [T12](theorems/operator-history.md)
instead resolves signed energy transfers between ordered histories.
A dressed cubic flip requires twelve physical spins and seven energies.
At the rational rotation, omitting any required spin costs at least
9/50 average failure. In a commuting model verified flips recover
the generator and provide an exact echo.

[T14](theorems/orbit-channel.md) gives an orbit-support criterion
and a reset obstruction for general time-averaged channels. Every
proper contact on a transverse Ising tree conserves battery energy
separately. Changing the omitted site does not help. A four-cycle
defeats the extension to connected graphs. A full-chain edge probe
requires 2n+1 levels and its ideal level distribution identifies
all coupling magnitudes in the assumed open-chain family.

**P02a.** [T13](theorems/phase-action.md) establishes matching action
exponents for the T09 phase. Under a peak amplitude cap ℓ, exchange
action is Θ(1/ℓ). Total action is Θ(1/ℓ) with one usable neutral bit,
Θ(1/ℓ²) if memory must also stay within ℓ of blank. Exact final
restoration, interaction picture, unlimited switching. P02b remains open.

**Evidence.** In a clean staged export, Python 3.12.16 with pinned
packages completed all 18 scripts. The [index](simulations/) separates
exact and numerical tests. Lean 4.19.0 built cleanly with all 43
printed axiom reports inspected. The [new proofs](formal-proofs/)
cover the four-spin counterexample, discrete energy identities and
conditional commutator induction. The lattice, channel and action
theorems are analytic arguments for review.

**Next.** [P02b](open-problems/P02.md) tests synthesis on a proper
code. [O01c](open-problems/O01.md) tests the summed defect needed for
energy exchange on long paths. Exact local conservation may be too
restrictive for the microscopic model. Keep A11 open.

## 2026-12-30 · O02a–b and O01c · Autonomous local readers

**Prior and change.** [da9ee87](https://github.com/ad1269/observer-gravity/commit/da9ee87fcc490024b2d0186abf3ecb80c5116a57)
proved T14 for proper gates conserving free energy. Replace that
gate rule by A17–18 for the autonomous experiment. Keep locality
of the interaction and conserve total energy including the trigger.
No external schedule. Charge the initial clock state and specify
the readout time. Automatic stopping and repeated use remain open.

**Results.** [T15](theorems/autonomous-reset.md) extracts a second
compressed observable from fifth moments. Returning the clock
exactly for every source input forbids battery exchange for the
stated leaf coupling. [T16](theorems/clock-tradeoff.md) gives a
positive result at approximate return. On a fixed finite transverse
Ising tree a calibrated qubit clock can mark absorption at one leaf,
with optimal time Θ(1/η) for clock leakage amplitude η within the
specified hardware family. At 1024 cycles on a four-spin star, ground
miss probability was 1.125e-8 and clock failure 1.277e-7. The
[three-state construction](theorems/clock-reader.md) gives an exact
dimer sector swap and approximate mode readout through one spin
on a full path. The clock never supplies the order-one source gain
in the weak-coupling limit.

**Separate question.** [T17](theorems/tapered-mode.md) resolves
the original O01c unit path question by an explicit one-gate
construction. The summed defect can vanish with growing support.
Uniformly bounded patches give a positive lower bound even with
arbitrary neutral memory. The defect is not a work budget.

**Checks.** Clean staged export, Python 3.12.16 with pinned packages,
`python check.py` passed all 21 scripts. Lean 4.19.0 `lake build`
passed, 54 printed axiom reports inspected. The [new fragments](formal-proofs/)
cover endpoint transport, fifth-order compression, a kernel argument,
clock roots and parity. The physical instantiation and norm bounds
are analytic, pending independent review. [Calculation index](simulations/).
Next [O02c](open-problems/O02.md) changes only the single-trigger
restriction. The [proper code test](open-problems/P02.md) is open.
No implication to A11 or continuum gravity is claimed.

## 2026-12-30 · P04a and P09a · Cost, curvature and coupling

Tested whether calibrated agreement survives one source excitation.
[T18–19](theorems/observation-cost.md) give a shortest-path theorem
under one shared hopping budget and a counterexample with all 28
unloaded distances identical. The two loaded orbital preparations
give deficits +0.411984 and −0.851067 radians. The commutant on a
fixed rail and source sector is scalar once the port projectors are
included. One Kramers pair protects agreement. Removing the shared
budget separately permits a faster parallel route.

[T20](theorems/cost-curvature.md) derives a smooth cost metric under
A21 and quantifies the effect of conversion. At 128 subdivisions
the fast and slow readings with fixed conversion cost were −1.249923
and +0.749955, against exact limits −1.25 and +0.75. Cubic conversion
delay produces a finite bias even with a common leading metric.
[T21](theorems/static-response.md) replaces a local density law by
a static field and derives a cross-response test. Equal projected
couplings in the positive example are inputs. No dynamical gravity,
physical clock at refinement, or moving-frame universality follows.

**Checks.** Clean staged code export, Python 3.12.16 with pinned
packages. All 23 scripts passed **python check.py**. Targeted rerun
with **python check.py observation_cost cost_curvature**. Lean 4.19.0
**lake build** passed, 78 axiom reports inspected including 24 new
ones. [Lean scope](formal-proofs/) · [Calculation index](simulations/).
The analytic proofs await review. Next [P09b](open-problems/P04.md)
tests whether the symmetry protecting a long-range field suppresses
its source or readout vertex. P04b keeps the autonomous clock question
separate. P02b and O02c remain open.

## 2026-12-30 · P09b · Can conservation protect a universal field?

From [95f661d](https://github.com/ad1269/observer-gravity/commit/95f661d9516ce88c265a7d32cc2dc424aa69fef5)
rechecked T19 cut accounting and the T20 cubic bias. Both previous
geometry scripts and the Lean baseline passed. T21 left the pole
and its energy coupling as inputs.

[T22](theorems/shift-gain.md) resolves the regular acoustic conjecture.
The response gain vanishes even with an exact shift. A bending control
restores the pole with divergent one-dimensional energy cost.
[T23](theorems/energy-copy.md) bounds local Ising copy errors sharply.
Exact independent copies forbid bare matter currents.
[T24](theorems/charge-motion.md) gives a regular band obstruction and
gauge controls with and without a gap.

[T25](theorems/constraint-gain.md) changes the field content explicitly.
Four linear vacuum constraints rule out a tensor mass. The second
source conservation law and a rich reaction menu yield a common
energy gain for tested packets. Reaction offsets survive without
number-changing data. The prescribed-source tests pass at tensor
speeds 1/2, 1 and 2 in common matter units. A26–27 are inputs, not
a microscopic derivation. No full self-coupling or A11.

**Checks.** Python 3.12.16, pinned packages. All 27 scripts passed
**python check.py** in a clean staged code export. Targeted checks
**python check.py shift_gain energy_copy charge_motion constraint_gain**
passed separately. Clean Lean 4.19.0 **lake build** passed. Inspected
96 axiom reports, 18 new. [Lean scope](formal-proofs/) ·
[Calculations](simulations/). Analytic arguments await independent
review. Next [P09c](open-problems/P09.md) asks whether a tensor wave
must contribute its own energy and share the matter speed. Keep P04b,
P02b and O02c open.

## 2026-12-30 · P09c · Boundary energy and vacuum speed

**Prior.** At [4c5d602](https://github.com/ad1269/observer-gravity/commit/4c5d60204f343ec9be819a43b2f2e7d4864c70bf)
the T25 linear constraint test left tensor speed free.

**Results.** [T26](theorems/retarded.md) gives retarded signals
at all three speeds and a separate cubic conservation obstruction.
[T27](theorems/wave-charge.md) allows independent quadratic sources
and imposes weak closure and propagation through second order on
corrected data. In A29 the tensor and KG field must have identical
integrated charge per free energy and equal vacuum wavefront speeds.
A nonzero matter monopole and the A26 vacuum constraints are inputs.
No uniqueness or general causal cone follows.

**Bottom-up turn.** [T28](theorems/band-shift.md) separates energy
current from displacement and tests a controlled window in any
dimension. [T29](theorems/mixed-shift.md) finds the missing stress
by reversing the mixed bracket. A finite-duration filter controls
pair creation. A physical clock implementing it remains open.

**Checks.** Python 3.12.16, pinned packages, all 32 scripts passed
**python check.py** from a clean staged code export. The five new
tests are indexed in [simulations](simulations/). A clean Lean
4.19.0 **lake build** passed. Inspected 105 axiom reports including
nine new ones for [coefficient and cycle proofs](formal-proofs/).
Continuum work is analytic. [Internal review, source comparisons and
revisions](open-problems/P09-review.md). No external peer review.

**Decision.** Switch to [P09d](open-problems/P09.md) on one
microscopic dressed reader. Look for the missing term without assuming
metric variables. Retain P04b, O02c, P02b and R04.

## 2026-12-30 · P09d.1 · Can a reference supply the stress?

**Prior.** [35b0377](https://github.com/ad1269/observer-gravity/commit/35b03775a28e7ee439ca53f252e2df18fb062ce9)
found the missing stress when the uniform clock and the mobile
band share eigenstates. Allow intermediate reference motion.

**Outcome.** [T30](theorems/reference-bound.md) gives a sharp
leakage bound. [T31](theorems/slot-reference.md) obtains the missing
coefficient from finite memory allocation with a fixed contact
budget. In one dimension the mixed response passes on bulk packets
and coherent sums. The two varying clock rates reproduce the walker
part of a displacement but cannot move the reference. A fixed gap
spoils the action estimate. [T32](theorems/reader-history.md)
constructs a finite autonomous terminal meter. The large coherent
amplification result is analytic and has very expensive scaling.

**Checks.** Following [internal review and a numerical correction](open-problems/P09d-review.md),
all 36 scripts passed **python check.py** in a clean staged code
export with Python 3.12.16 and pinned dependencies. Lean 4.19.0
**lake build** passed cleanly with 119 axiom reports inspected.
[Fourteen new proofs](formal-proofs/) cover finite inequalities,
a witness and local response identities. Continuum and controller
bounds remain analytic. No external review.

**Next.** [P09d.2](open-problems/P09.md) tests clock operations
that transport the reference itself. Keep P02b, P04b, O02c and R04
open.

## 2026-12-30 · P09d.2 · Relative motion and clock order

**Prior.** [e6763c6](https://github.com/ad1269/observer-gravity/commit/e6763c672e9f4f414d5ed3f007c683bf60bb65ad)
had clocks diagonal in slot allocation. Allow coherent tunneling,
charge active slots and keep only relative records in the ring test.

**Outcome.** [T33](theorems/mobile-clock.md) gives a tunable reference
current and a sharp mixed lower bound. A mobile origin with a single
relative count reveals the failure after drift. Three independent
finite responses survive removing common cyclic motion. In a separate
classical spatial quotient, [T34](theorems/material-reference.md)
constructs local completions of arbitrary smooth positive reduced
energies, including interacting fields with speeds 1 and 2. It gives
a conditional four-pattern bound on squared vacuum speeds, a loaded
counterexample and a reverse mixed obstruction. Physical stress,
a genuine Hamiltonian constraint, and a quantum limit remain open.

**Checks.** Clean staged code export with Python 3.12.16 and pinned
packages. All 38 scripts passed **python check.py**. Lean 4.19.0
**lake build** passed with 138 axiom reports inspected. Nineteen new
reports cover [finite algebra](formal-proofs/). [Review and revisions](open-problems/P09d2-review.md).
The continuum proof is analytic and local. No priority claim.

**Next.** [P09d.3](open-problems/P09.md) asks whether recoverable
copies imply common local transport. Begin with a counterexample and
charge the correction process. Retain P02b, P04b, O02c and R04.

## 2026-12-30 · P09d.3 · Interactions, coincidences and reliable signals

**Prior.** [2e13f80](https://github.com/ad1269/observer-gravity/commit/2e13f80c238b4785b16e4966f8f4f27c2d9598da)
left open whether recovery could imply common transport. Start with
ordered contacts, then add symmetry between experiments, then replace
freely routable paths with coherent hopping. See [A38–40](assumptions/).

**Findings.** [T35](theorems/interaction-events.md) gives exact matching
collision logs at mixed ratio 5/4. A shared phase reader achieves
quartic error despite quadratic separation. This uses external controls.
[T36](theorems/echo-geometry.md) conditionally selects a common
ellipsoid by two return tests, with a finite-error estimate and a
3D direction-count bound. [T37](theorems/incidence-front.md) derives
the vacuum signal cone for balanced hopping and tests two different
realizations. Density interactions are allowed in the upper bound.
The matching packets use one particle. No selection of three dimensions
or derivation of a dynamical metric.

**Checks.** Clean export with Python 3.12.16 and pinned packages.
All 42 scripts passed **python check.py**. Lean 4.19.0 **lake build**
passed, 161 axiom reports, including [23 new finite statements](formal-proofs/).
Continuum and operator estimates remain analytic.
[Review and revisions](open-problems/P09d3-review.md).

**Next.** [P09d.4](open-problems/P09.md) tests common response to
a single physical load, including interaction energy and recoil.
Keep the bounded-energy mobile copy and reverse mixed tests, P02b,
P04b, O02c and R04 open.

## 2026-12-30 · R1a, R3a and R2a · Conditional clocks and record transport

**Prior.** [274f17c](https://github.com/ad1269/observer-gravity/commit/274f17c8010a7886bcd80bf022e15361dd6abc00)
supplied a graph and time. Start instead with finite factors and
a static state. [A41–44](assumptions/) distinguish readable correlations
from access to active operations.

**Results.** [T38](theorems/modular-clock.md) gives a sharp bound on
predicting a uniform tick when the records' own average generates
their orbit. [T39](theorems/modular-route.md) gives a three-qubit
route and opposite global flows at identical pair data. In the
aligned example the commutator and the total generator are dependent.
[T40](theorems/modular-defect.md) bounds typical compensated signals
and tests rare writes. [T40b](theorems/modular-words.md) gives sharp
qubit action exponents at a uniform spectral floor.
[T41](theorems/modular-gluing.md) and [T41b](theorems/modular-degree.md)
derive finite overlap thresholds. Reversing orientation can restore
a state while breaking agreement after a write. No physical time
unit, independent spatial direction, autonomy or gravity derived.

**Verification.** Clean Python 3.12.16 export with pinned packages,
**python check.py** passed all 47 scripts. Lean 4.19.0 **lake build**
passed with 176 axiom reports including 15 new ones. [Proof scope](formal-proofs/)
and [review](open-problems/Relational-review.md). The operator,
entropy and spin estimates are analytic. No priority claim.

**Next.** [R2b](open-problems/Relational.md) compares an actual global
modular flow with local predictions at a shared pair. Alternate with
[P09d.4](open-problems/P09.md). Keep P02b, P04b, O02c and R04 visible.

## 2026-12-30 · R2b · Global modular time after a write

**Result.** [T42](theorems/global-clock.md) rules out equality under A44–45.
The same-sign T41 triples at $h=1$ admit a faithful extension and predict
identical overlap responses. A global reset and two rotations would force
unit calibration and make the readout at $2T$ equal to each of two
distinct outer bits. This works for all feasible $h>0$ even with extra
finite spectators. With just one triple a product spectator works.

**Stability.** At $h=1$ on four qubits either the mean transfer error
exceeds $1/25000$ or the mean kick contrast differs by more than
$10^{-5}$ somewhere in $[0,2\pi/3+3]$. Continuous window, no lower
bound on eigenvalues. The derivation uses an analytic Fisher information
gap, symbolic positive matrices and scalar interval estimates. Two
extensions give different numerical errors at equal rates.

**Verification.** Python 3.12.16 **python check.py** passed 48 scripts,
including [modular_global.py](simulations/modular_global.py). Rechecked
the added dimension-dependent interval bounds with **python check.py
modular_global**. Clean Lean 4.19.0 **lake build** passed 179 axiom
reports. [Scope](formal-proofs/README.md). No independent review yet.

**Next.** [R2c](open-problems/Relational.md) removes coherent control
from the observer. The global obstruction leaves physical succession,
independent displacement and gravitational backreaction open. Retain
[P09d.4](open-problems/P09.md) for the alternating comparison.

## 2026-12-30 · R2c and R2d.1 · Which classical records are shared?

**A46.** [T43](theorems/classical-clock.md) excludes both target
quantum marginals and one global clock even for three classical
write rules. The proof uses 16 exact probabilities, the initial
pair data and an irrational timing ratio. It reconstructs a
correlation, fixes the rate and bounds a hidden coherence. No
finite shot or timing tolerance has been established.

**A47.** [T44](theorems/classical-history.md) drops full marginal
tomography. One faithful state reproduces both initial classical
distributions and every adaptive history on the shared ports.
Its physical marginal logarithms need not predict those records.
A later private comparison is stronger. [T44b](theorems/delayed-records.md)
locates the third bit by a repeated reset, bounds the leading
error at positive spectral floor and improves the upper construction
using flag coherence. The liminf bracket at $h=1$ is 28.0119 to
29.0234 for worst private error divided by minimum allowed eigenvalue.
An ordinary limit is open.

**Verification.** Python 3.12.16 **python check.py** passed 49
scripts. [New checks](simulations/modular_classical.py) include
all 264 rules, two-step controls and four coherent flag examples.
Lean 4.19.0 **lake build** passed 191 reports. [Scope](formal-proofs/README.md)
includes joint-bit identities, the three spectral layers and branch
induction. The measurement and asymptotic arguments are analytic.
Internal review of the classical witness and diagonal construction,
no external review or priority claim.

**Next.** [R2d.2](open-problems/Relational.md) varies the floor
between resonances and adds a priced ready register. The experiment
still supplies interventions, a parameter and a tensor decomposition.
Autonomous time, space independent of the clock and universal
backreaction remain open. Alternate with [P09d.4](open-problems/P09.md).

## 2026-12-31 · R1b.1, R3b.1 and R4a · Records, displacement and dimension

**Change.** Move from supplied writes and comparison times to actual finite tapes and reversible propagation with neighboring counters. [A48–50](assumptions/) keep a contact graph, ready state and common logical delay explicit. The active Hamiltonian still has an evolution parameter. R2d.2 remains open.

**Evidence.** [T45](theorems/relational-echo.md) repairs a binary cancellation on the square. Both corrected rules recover the same distance on 7,521 pairs per rule over 771 graphs. An analytic isometry gives order independence and a cone-volume law. Two loads with equal initial total and individual interaction-term energy distributions change the leading receipt probability in opposite directions while leaving hop distance fixed. [T46](theorems/record-brackets.md) gives an exact arbitrary-graph lag obstruction and a two-qubit path-dependence control. [T47](theorems/record-dimension.md) supplies fixed-degree alternatives with growth exponents zero to four. A finite local transcript can conceal compactification. This is an identifiability result.

**Checks.** Python 3.12.16, pinned dependencies, **python check.py** completed 52 scripts in the exported tree. **cd formal-proofs && lake build** passed on Lean 4.19.0 with 220 axiom reports including 29 new. See [proof scope](formal-proofs/README.md) for inputs and analytic steps. Internal adversarial checks of the clocks, reverse entry and matched-energy comparison. No external review or priority claim.

**Next.** [R1c/R3c](open-problems/Relational.md) separates a genuine carrier route from rescheduling using delayed reads on the two-clock diamond. Retain P09d.4 for internal loading measurements. Time selection, independent spatial transport, three large dimensions and a universal gravitational response remain open.

## 2026-12-31 · R1c/R3c, R4b and P09d.4a–5 · Can shared records select gravity?

**Prior and change.** T45 recovered distance on a provided graph. T46 excluded a class of clock-generated shifts. [T48](theorems/route-reader.md) adds delayed occupation and coherent comparisons, a paid marker route and a second lag. Even with arbitrary unitary edge data the lag obstruction survives. [T49](theorems/incidence-load.md) tests two incidence networks at equal contact budgets. Four mixed comparisons select uniform dilution in the specified pinned class. [T50](theorems/recoil-readout.md) supplies two internal recoil flags. In [T51](theorems/dressed-source.md) the two loaded quadratic bands split in every direction despite matching frozen cones.

**Gravity.** [T52](theorems/record-force.md) holds kinetic contacts in the same spin medium. Like charges attract, kinetic clocks shift and an inert gap stays unchanged. A diagonal term restores the first binding response. [T52b](theorems/relative-beat.md) shows a remaining cubic charge mismatch and an infrared advantage of relative clocks. [T53](theorems/harmonic-binding.md) changes the saturating medium to oscillators. A conjectured coherent comparison at equal energy selects exact proportionality of the distant charge and the static energy change, including binding, within A56. The squared response obeys a discrete form of the 1912 Prague scalar equation. A bypass battery invalidates the premise. [T54](theorems/wave-vacuum.md) keeps the wave vacuum energy and finds a nonlocal second-order obstruction. A conditional dimensional filter admits three or four large directions for the working quadratic model. Neither dimension nor GR is derived.

**Verification.** Fresh staged export on Python 3.12.16 with pinned packages, **python check.py** passed all 59 scripts. Lean 4.19.0 **lake build** passed with 252 axiom reports, including 32 additions. [Formal scope](formal-proofs/README.md) and [checks](simulations/README.md) list the separation of algebra, analytic proofs and numerical evidence. Internal adversarial review of the spectral, torque, visibility and vacuum arguments. External replication pending. No priority claim.

**Next.** [P09d.6](open-problems/P09.md) varies the kinetic and bond response before recomputing the separated vacuum Hessian. [R1d/R3d](open-problems/Relational.md) asks whether a finite, energy-accounted observer can implement the T53 comparison itself. Loaded reliable fronts, physical constraints, general matter and the tensor sector remain open.

## 2026-12-31 · R1d/R3d and P09d.6 · From distant access to a wave reader

**Operational test.** [T55](theorems/surface-reader.md) distinguishes the whole cloud, a fixed observer and an array. A single classical output can retain finite charge contrast with adequate reference resources. [T57](theorems/local-reader.md) changes the T53 premise from pre-existing overlap to bounded-time preparation of one nontrivial energy-neutral redistribution. The same tuning is necessary and sufficient in a class of local label controls with all energy changes through the coupled contacts. A separate battery defeats the inference. The time comparison takes volume before gap removal.

**Wave test.** [T56](theorems/wave-kinetic.md) leaves a negative inverse-cube vacuum discrepancy after static calibration in three dimensions even with kinetic and bond responses. [T58](theorems/paired-wave.md) adds a second real wave and a filled fermionic band. Exact spectral pairing cancels the static vacuum change. A finite clock can compare compact signed profiles in this supplied medium. A two-site test with cutoff four per normal mode gives .999559 correct completion versus .842311 after removing the partner at the same gain and time. A stationary localized quantum of energy 3.52148 adds no distant monopole. [T58b](theorems/wave-shell.md) tests field averages on nested collections of regions. No horizon, spacetime dimension or universal dynamical geometry follows.

**Evidence.** Clean export, Python 3.12.16 with pinned packages, **python3 check.py** passed all 65 scripts. Lean 4.19.0 **lake build** passed, 267 axiom reports including 15 additions in [SurfaceReader](formal-proofs/ObserverGravity/SurfaceReader.lean). No proof holes or new axioms. Spectral, dynamical and long-range arguments remain analytic. Internal cross-checks only. No claim of priority.

**Next.** [P09d.7](open-problems/P09.md) uses the localized mode as the first falsifier of gravitational universality. [R1e/R3e](open-problems/Relational.md) prices a deadline, shared references and nested access with a one-way output. The bare-gap and bypass-battery counterexamples remain active.

## 2026-12-31 · P09d.7 and R1e/R3e · Can a distant record resolve equal energies?

**Static source.** The T58 trap fails after relaxation. [T59](theorems/boundary-load.md) changes the matter gap and counts both occupation increments under a supplied degree-two scaling. For contact 5 the costs are .958363 and .878136. Both far ratios agree with unity within one part per million on axis at radius 512. A probe wire with supplied flat lengths misses half the relativistic logarithmic delay.

**Quantum source.** [T61](theorems/quantum-load.md) finds ordinary field kinetic energy omitted by the boundary and exponential suppression of interior clock response in a homogeneous alternative. In [T62](theorems/removal-sum.md) a coherent boundary avoids collapse but adds a positive removal moment to the charge. Two incompatible qubit projectors give a cubic leading defect at fixed volume and a separate strictly positive lower bound uniform in cubic box size at stiffness 40. A four-site calculation gives a .001872 probability difference at matched energy.

**Access.** [T60](theorems/deadline.md) bounds arbitrary single-copy measurements on thin wave slabs and the price of one-bit access before a deadline with independent taps. An extra trapped T58 quantum is exponentially hard to detect. T62 instead uses a coherent background and a number-only receiver. Neither derivation supplies autonomous timing, a horizon or a dimension selection principle.

**Checks.** Python 3.12.16, pinned environment, clean export, **python3 check.py** passed all 69 scripts. Lean 4.19.0 **lake build** passed with 292 axiom reports including 25 additions. See [formal scope](formal-proofs/README.md) and [simulation index](simulations/README.md). Internal review only. Operator proofs and large-volume bounds remain analytic. No claim of priority.

**Next.** [P09d.8](open-problems/P09.md) and [R1f/R3f](open-problems/Relational.md) ask whether the finite distant distinction grows into perfect discrimination and rules out any local coherent comparison. Count the supplied boundary field and battery. Keep the universal quantum source and the spatial metric open.

## 2026-12-31 · P09d.8 and R1f/R3f · A permanent equal-energy distinction

**Analytic extension.** [T62b](theorems/permanent-record.md) conditions on a smooth far reading whose energy cost is smaller than the soft frequency scale. A one-sided variational bound gives perfect single-copy discrimination precisely when the mask count divided by radius squared diverges for the T62 pair. A projection onto nearly empty relative modes proves necessity. The proof includes the unit drive without assuming a differentiable bulk energy. A smooth-mode propagation estimate gives a separate lower bound quadratic in box radius on bounded-energy local conversion time. No extra simulation or Lean verification is claimed for this extension.

**Next.** [P09d.9](open-problems/P09.md) and [R1g/R3g](open-problems/Relational.md) match both charge and energy before testing local coherence. Price the prepared field and collective capture. Universality and autonomous measurement remain unresolved.

## 2026-12-31 · P09d.9 and R1g/R3g · Which field records persist?

**Analytic results.** [T63](theorems/matched-load.md) matches energy and every one-point field while leaving a second-order endpoint bit. [T64](theorems/regular-charge.md) proves an exterior charge criterion for fixed loads at regular drives and gives two explicit transfers at unit drive. The large-box energy correction controls very soft modes. Bounded local forcing needs at least quadratic time for unequal regular charges. [T65](theorems/charge-crossing.md) exhibits equal energy and mean charge with disjoint exterior records at a tuned crossing. A global hard battery and a strictly local commuting gate have different capabilities. A local autonomous receiver is open.

**Dimension control.** [T66](theorems/dimension-wave.md) bounds optimal annular discrimination for a separate Gaussian model. Finite static cost plus a permanent record selects three for linear waves and admits four for quadratic dispersion. This is conditional on an imposed observation criterion. [Two proposal checks](theorems/closed-light.md) compare spherical quotients and reproduce a finite electromagnetic candidate. They supply no gravitational field equation or independent charge calibration.

**Checks.** Clean export with Python 3.12.16. The 72-script suite and the additional dimension_wave check passed, 73 in all. Lean 4.19.0 clean build passed with 312 reports including 20 new finite checks. [Proof limits](formal-proofs/README.md) and [scripts](simulations/README.md). Internal review only. The large-volume and analytic perturbation claims need independent scrutiny. No priority claim.

**Next.** [P09d.10](open-problems/P09.md) and [R1h/R3h](open-problems/Relational.md) ask what changes when a constraint supplies the flux and a finite observer must collect it. A constraint that merely relabels energy assumes the target. Independent spatial curvature and common dynamical propagation remain open.

## 2026-12-31 · P09d.10 and R1h/R3h · What does a Gauss boundary measure?

**Dimension.** [T67](theorems/gauss-record.md) defeats extending T66 to arbitrary linear waves. Enforced Gauss flux gives an exact record at finite field cost for all d ≥ 3. With a mean transverse energy budget an effective resistance gives a necessary and sufficient test for reliable noisy snapshots. One missing link and a growing stack of punctured cuts behave differently.

**Observer.** [T68](theorems/flux-reader.md) gives a time-independent finite clock, hard battery and local magnetic compensation. The scan returns a conserved charge bit with the field on its free trajectory. On a regulated square the joint success probability falls to .27230 in one uncompensated control. There is no hard transient Maxwell work bound. Fresh offsets and persistent calibration errors have different costs.

**Gravity.** [T69](theorems/neutral-energy.md) hides positive energy from every exterior history by a removable interaction. Changing to exchange gives a strip with a complete end history but exponential detection time for a bounded linear force. Conversion against a common standard would force a charge-to-energy ratio if all remainders are sublinear. Ordinary electric charge obstructs that conversion.

**Checks.** Clean export, Python 3.12.16. The 75-script run and the separate neutral_energy check passed, 76 scripts total. Lean 4.19.0 clean build passed with 331 axiom reports including 19 new finite statements. [Proof limits](formal-proofs/README.md) and [calculations](simulations/README.md). Internal review clarified the simulation energy origin and the cost of an initially loaded residual port. Quantum dynamics and asymptotic bounds remain analytic, pending independent review. No priority claim.

**Next.** [P09d.11](open-problems/P09.md) and [R1i/R3i](open-problems/Relational.md) compare imported energy with a local battery transfer using a physical boundary clock. Keep the timing, energy and dimension questions separate.

## 2026-12-31 · P01d, P09d.11 and R1i/R3i · What crosses a cut?

**Time and distance.** [T70](theorems/moving-cut.md) bounds initial readout with independent hopping and constructs exact endpoint records under a common finite clock. Reading a coherent crossing slot costs interference. [T71](theorems/nested-clock.md) gives identical times at distances four and eight, a one-bit tree protocol with quadratic trial count for exact recovery, and a controlled interference test for cycles.

**Energy.** [T72](theorems/boundary-counter.md) distinguishes imports from internal spending with one meter, including a neutral loop and a bound pair. On the full path code with J=1 the passive ambiguity is seven. A clock phase intervention leaves five. [T73](theorems/bounded-exchange.md) gives a finite irrational-gap obstruction and matching logarithmic order for the number of bounded-size exchange types at fixed accuracy.

**Convergence.** [T74](theorems/band-junction.md) replaces the tuned merger ladder with continuous bands. Virtual transitions redistribute pair energy. Three open conversion settings fix the only common additive scalar up to normalization, with unequal maximum speeds possible. The predicted splitting probability .2485440172 agrees with .2485440169 in a 44,310-dimensional finite packet check. This result concerns scattering sectors and presumes a common observable across switch settings. It supplies no gravitational source for stored energy.

**Checks.** Clean exports on Python 3.12.16. The 76 previous simulations and the five new scripts passed in separate runs. Lean 4.19.0 clean build gives 351 reports, including 20 new finite reductions. [Proof limits](formal-proofs/README.md) and [calculation index](simulations/README.md). Internal review only. No priority claim.

**Next.** [P09d.12](open-problems/P09.md) and [R1j/R3j](open-problems/Relational.md) replace the prescribed setting by a dynamical junction and give the observer its own timing and energy budget.

## 2026-12-31 · P09d.12 and R1j/R3j · A moving observer at a collision

**Prior and change.** [T74](theorems/band-junction.md) used a pinned switch. [T75](theorems/mobile-junction.md) puts all three orientations in one mobile device and pays for a changing head. Three-body redistribution classifies bounded additive charges on free scattering blocks and admits a stability estimate. The constituent assignment retains particle count minus head excitation. The two external poles bind to the head. Adding a releasing split kills the real offset for a restricted local operator class and retains parity, but opens higher sectors.

**Time and space.** [T76](theorems/junction-clock.md) stops a two-level clock on a genuine conversion. In one finite packet pair its delay accuracy is .90211 conditional on .33875 yield. Also requiring five certified link marks gives .90696 conditional on .11806 yield with a separately optimized analyzer. The fixed C analyzer gets .90233 of split labels correct on C but .35680 on A in matched boxes. Omit excited head transport and the record can fail. Coherent inputs narrower in energy than the clock splitting give no asymptotic phase visibility. The timing origin, edge hardware and inspection window are resources.

**Gravity.** [T77](theorems/energy-current.md) finds mirror outputs separated in energy current by $11\sqrt3/8$ at equal energy and zero momentum. Imposing conservation of that current under rich continuum collisions recovers a common relativistic dispersion under additional assumptions. The clock gap fails the associated inertia test in the original device. No implication for gravitational response has been established.

**Checks.** Python 3.12.16, 81 previous scripts in a clean baseline and three additions in separate runs via **python3 check.py recoil junction_clock contact_marks** (the recoil substring includes a prior control). Independent exponential and Chebyshev propagation agree in printed key rates. Clean Lean 4.19.0 **lake build** passed, 370 axiom reports including 19 new finite statements. [Limits](formal-proofs/README.md) and [calculations](simulations/README.md). Internal review clarified the constituent ambiguity and return conditioning. No priority claim.

**Next.** [P09d.13](open-problems/P09.md) and [R1k/R3k](open-problems/Relational.md) test higher particle sectors, a moving clock and hidden contact labels.

## 2026-12-31 · P09d.13 and R1k/R3k · Which records describe motion?

**Energy.** [T78](theorems/releasing.md) adds the releasing split. The finite-range charge repair works but the A channel retains opposite currents. The occupation graph has $4L+14$ components for $L\ge3$. From a separated B and head the higher-sector probability starts at order eight. On five sites at time one it is .00484538, with state error below $1.2\times10^{-7}$ at particle cutoff six.

**Time.** [T79](theorems/ramsey-motion.md) compares two copies using a finite rail and opposite recoil. A 128-site integer interval certificate excludes a common squared dispersion for the empty head and bound A even with free energy offsets. The ideal detector needs calibrated mode gates and a finite setting register. Its near-perfect transfer is compatible with near-chance discrimination.

**Space.** [T80](theorems/record-cuts.md) hides one versus three crossings from arbitrary endpoint controls. A binary comparator breaks equivalence. Addressable reaction supports recover the ring under a coincidence rule. [T81](theorems/reciprocal-records.md) derives one-positive signature from composite comparisons, tests filter reciprocity with two triangles per direction and finds a classical mixture obstruction for two qubits.

**Convergence.** [T82](theorems/collision-kinematics.md) gives a Galilean quantum scattering model conserving Lorentzian scores. In a continuum, conserved sharp-mode readings of fixed norm, aligned rest, common translation labels and rich open collisions imply a common relativistic dispersion if total rest energy changes. Changing the interaction strength with total label defeats boost covariance even then. The finite device does not realize all these premises.

**Checks.** Python 3.12.16, 84 baseline scripts plus **python3 check.py releasing ramsey_motion record_cuts reference_cone**. Clean Lean 4.19.0 **lake build** passed, 405 axiom reports including 35 new finite statements. [Scope](formal-proofs/README.md) and [simulation index](simulations/README.md). Internal reviews clarified the control register, batch normalization and sharp-mode premise. No priority claim.

**Next.** [P09d.14](open-problems/P09.md) and [R1l/R3l](open-problems/Relational.md) compare actual transition probabilities under a change of quantum reference and test whether internal transformations really transport records.

## 2026-12-31 · P09d.14 and R1l/R3l · Can observers exchange roles?

**Decision.** Separate agreement on one event, permutation of identical devices, and physically changing which moving system interacts. Only the third tests the reaction law. Use independent phase standards or specify exactly which order comparisons survive without them.

**Dynamics.** [T83](theorems/role-exchange.md) constructs a two-rail return flag and a packet background subtraction. At invariant mass 5 a common bare exchange gives conversion .012351 at rest and .021883 moving. Correcting leading flux gives .011891 moving. An analytic inverse-scattering obstruction excludes all common profile corrections with an energy-independent two-channel coupling matrix at fixed nonzero momentum. With a specified first-order secant vertex, matching forces a positive moving elastic term at second order. Including interaction in mass supplies a known covariant control. A separate bound-state check exposes the defect. No local synthesis of the rail switches.

**Time.** [T84](theorems/local-clock.md) implements a relative phase test by a static contact. Normalizable inverse packets give .998895 delay accuracy among roughly .110 successful records per launch. A constant gap makes the sign a false positive for opposite momenta. The shared source, independent sum setting and a deadline-free declaration of failure remain open.

**Space.** [T85](theorems/record-transport.md) forces one common map of the three carriers on the ring given exact symmetry and occupation permutation. Three operator tests at one site bound global deviation up to phase by six times the largest flip error. On three sites the remaining dimensions are 90, 4, 2 and 1 in A,B,C order. Beginning with B or C leaves 14 after one test. Pooling discards all Bell-label information.

**Composition.** [T86](theorems/exchange-loops.md) classifies coherent parallel comparisons at fixed occupations. A six-channel model with exact interchange symmetry needs three copies to detect the preferred setting, with optimal total variation 1/4 including all trials. This is a phase around a channel graph. Spacetime curvature has not been measured.

**Checks.** Python 3.12.16, 88 scripts on a clean baseline plus **python3 check.py role_exchange local_clock record_transport exchange_loops**. Clean Lean 4.19.0 **lake build**, 423 axiom reports including [18 new statements](formal-proofs/README.md). Internal checks included reverse reaction equations, all six calibration orders and an independent finite matrix check of bound masses. Analytical results pending independent review. No priority claim.

**Next.** [P09d.15](open-problems/P09.md) and [R1m/R3m](open-problems/Relational.md) challenge independent form factors, spectator independence, a common local source and what three coherent switches can certify.

## 2026-12-31 · P09d.15, R1m, R3m · Bound energy, physical references and quantum response

**Question.** Can we distinguish the storage mechanism after matching inertia, reaction records and a static field? Which records can two physical heads actually carry?

**Dynamics.** [T87](theorems/inverse-band.md) proves an obstruction over a band for one independent radial profile per channel. Any finite sharp sample plus the bound energy admits a simultaneous fit. The illustrative fit gives .00521 conversion over a packet versus .01276 for the target. The separation theorem does not supply an experimentally useful lower bound.

**Time and transport.** [T88](theorems/common-source.md) starts with one coherent parent at an extra junction. A fixed aperture loses timing contrast with separation. At 96 a restricted window retains 99.76% conditional accuracy on 6.42 detections per million. The deadline estimate uses a separate packet receiver. [T89](theorems/local-loop.md) bounds translation error on an accessible space when the two ports cover it. A conserved phase survives outside it. Three levels per counter recover ideal order visibility given a joint fixed-charge preparation. A physical momentum recoil remains open.

**Stronger experiment.** [T90](theorems/storage-probe.md) matches moving bound energies, then matches total relaxed energies in a separate held trial. Requiring identical distant fields forces uniform coupling in a one-parameter model. A different, isospectral construction passes the static tests and changes a weak quantum splitting by 15.02% for one binding at fixed bare hopping. Transforming the link too restores equality. The finite lower bound constrains a transported ground ray. The kinetic law, free bands, scalar medium, clock transfer and tested sectors are inputs.

**Checks.** Python 3.12.16, 92 baseline scripts plus **python3 check.py inverse_band storage_probe common_source local_loop**. Clean Lean 4.19.0 **lake build**, 439 axiom reports with [16 new statements](formal-proofs/README.md). No placeholder axioms. Analytical and numerical claims remain subject to independent review. Assumptions A90–93 and the counterexample register record the boundaries.

**Next.** [P09d.16](open-problems/P09.md) and [R1n/R3n](open-problems/Relational.md). Test the order of two local changes using one finite reference. Keep the missing controls and universal stress response open.

## 2026-12-31 · P09d.16, R1n and R3n · One stationary ring and its response

**Question.** Do relationships in a single finite model determine time, space and universal response? Keep the same paired registers and internal spins while changing access and the field kinetic law.

**Time and space.** [T91](theorems/relational-faces.md) infers a hidden contact graph and irregular circular markings from two-register coherences despite uniform independent pointer counts. The constant-gap hypothesis restricts additive two-ended qubit couplings. Branching graphs pass too. [T92](theorems/order-meter.md) implements an order comparison with complementary counters, spin batteries and a stop. The sign phase .666946 radians disappears in the unfiltered blank. Identical stationary vectors admit release probabilities with inequivalent relative rates.

**Gravity test.** A .52 change in interacting spin energy is invisible to all paired-register reductions. [T93](theorems/hidden-stress.md) adds a quantum deformation on the same bonds. A second-order remote signal follows from the strain susceptibility. Dilation plus rotation gives universal leading source gain in the tested family but a residual polarization difference of about 4.49e−7 after matching exact ground energies numerically at g=.12. [T94](theorems/split-rigidity.md) proves a quantitative redistribution bound for three identical spin transport factors. Carrying the axes with the field removes the partition dependence in the ground branch. No response law for arbitrary energy, spacetime or Einstein gravity is derived.

**Checks.** 96 Python scripts from a clean prior snapshot plus **python3 check.py relational_faces order_meter hidden_stress split_rigidity**. Clean Lean 4.19.0 **lake build**, 455 axiom reports including [16 new statements](formal-proofs/README.md). The operator and inverse results are analytic arguments for review. See [A94–97](assumptions/) and [counterexamples](counterexamples/).

**Next.** [P09d.17](open-problems/P09.md) and [R1o/R3o](open-problems/Relational.md) replace variation of couplings with transfer of an actual excitation between working observers.

## 2026-12-31 · P09d.17, R1o and R3o · A mobile reference and internal exchange

**Question.** Can observable transformations constrain succession, range and energy response beyond a shared state? The model extends the T91–94 bonds with resonant two-rail ports. The allowed transitions remain inputs.

**Time and space.** [T95](theorems/return-clock.md) adds a calibrated clock and capture law. A neighbor and opposite turn share the entire returned qubit including misses at one setting, certified by integer residuals and a contraction. Under a dimension bound a larger clock recovers the probability curve. A separate closed comparator identifies a relative T92 rate at fixed launch energy. [T98](theorems/clock-ratio.md) uses two home counts to separate distance bands in the rapid-capture limit even with a field-sensitive clock. The joint yield can fall below one per hundred million launches at rate 10.

**Response.** [T96](theorems/current-witness.md) reverses internal phases without changing any total-energy probabilities. Two jointly averaged devices detect what one stationary sensor misses. A null forces the occupied flip to align and the source to commute with storage energy in the stated model. [T97](theorems/moving-exchange.md) supplies a second transition and additive diagonal response. The resulting three-state source is proportional to the whole internal energy. The gain can vanish. Kinetic gain and field self-energy are unconstrained. The conditional null, readout and initial correlations require justification.

**Checks.** Clean prior snapshot, 100 Python scripts. Four additional deterministic scripts passed via **python3 check.py return_clock current_witness moving_exchange clock_ratio**. Clean Lean 4.19.0 **lake build**, 468 axiom reports including 13 new results. [Proof scope](formal-proofs/README.md), [assumptions](assumptions/) and [counterexamples](counterexamples/). The spectral proof, stationary implementation, inverse estimates and analytic interpolation are outside Lean.

**Next.** [P09d.18](open-problems/P09.md) and [R1p/R3p](open-problems/Relational.md). Exchange motion with storage on matched support and test finite capture at useful yield.

## 2027-01-01 · R6a–d · A physical test of self-calibration, access and integration

**Prior.** [T95](theorems/return-clock.md) has a supplied turn and capture law. A claim that greater access establishes a conscious observer or a particular source for gravity needs independent tests. We introduce [A102–106](assumptions/) while keeping P09d.18 and R1p/R3p open.

**Construction.** [T99](theorems/frontier-walk.md) implements a reversible returning head and growing external archive. A wall can undo a record. [T100](theorems/self-model.md) learns a response to changing the head itself. Four different responses survive the entire intact pilot table. On 3,600 held-out attachments the learned command succeeds 3,600 times, a fixed compensation 900 times and a deliberately corrupted estimate zero times. A compiled policy can match the model. The sensor, calibration reference and model class are supplied.

**Inverse geometry and response.** [T102](theorems/edge-scan.md) recovers 36 labeled unit paths using a ternary contact predicate. The best fixed binary table gives 23 classes. Changing the output tap reverses the ranking of two buffers whose prescribed IIT pair scores differ. [T101](theorems/causal-pair.md) matches block energy histories on all basis interventions despite that difference. [T103](theorems/loaded-observer.md) couples a local turn of the learning head to a two-spin field. Incorrect inference is invisible to the matched field, while a bit-dependent change in turn energy yields a detectable response. No derivation of consciousness, universal gravity or distance from a color count.

**Checks.** Clean baseline at [6e6eefe](https://github.com/ad1269/observer-gravity/commit/6e6eefe33a332f7fc034475ce8ba76cc2a5bd35b) passed 104 Python scripts. Run **python3 check.py frontier_walk self_model causal_pair edge_scan loaded_observer**. Full **python3 check.py** completed 109 scripts. Clean Lean 4.19.0 **lake build** passed with 500 axiom reports including [32 new statements](formal-proofs/README.md). The propagation argument, the binary maximum and the physical interpretation remain outside Lean.

**Next.** [R6e](open-problems/Relational.md#r6e--restricted-result--when-should-the-observer-recalibrate) makes calibration a choice under hidden drift with a finite budget. Test an internal trigger separately from external inspection.

## 2027-01-01 · R6e.1–R6h.1 · Calibration, integration and geometry

**Starting point.** [T101](theorems/causal-pair.md) and [T103](theorems/loaded-observer.md) let a scalar field miss a change in internal processing. We tested a paid response to drift, then looked for geometric restrictions that survive without assigning an extra gravitational charge to experience. [A107–110](assumptions/) separate the new assumptions.

**Results.** [T104](theorems/calibration-drift.md) obtains 10.5 expected correct second-bit routes from twelve clean contacts. Routine reads carry evidence, and noisy self tests can cease to help. [T105](theorems/integration-budget.md) saturates a known binary system ceiling with a reversible gate at fixed norm. A uniform COPY cycle has a growing structure at fixed system integration. [T106](theorems/integration-geometry.md) bounds the system score through every directed spatial cut. A small separator limits that score even with arbitrarily many units. [T107](theorems/gravity-access.md) gives a conditional lower bound on light-sheet area loss from a common readable intervention code and a branch entropy floor. With six units allowed and four optical steps required, the system ceiling drops from 30 to six ibits.

**Verification.** From [d362aea](https://github.com/ad1269/observer-gravity/commit/d362aea81f72868bda2102d7b8ff54cf090b8a9b), **python3 check.py** completed 113 scripts. The extended **python3 check.py gravity_access** also passed 87,157 endpoint checks. Clean Lean 4.19.0 **lake build** passed with 535 axiom reports including [35 new statements](formal-proofs/README.md). The full IIT reductions, random access argument, optical geometry and gravitational inputs remain outside Lean. No priority or empirical claim is made.

**Next.** [R6i](open-problems/Relational.md#r6i) tests whether the two calibration latches admit delayed decoding on a single paid receiver. Preserve P09d.18, R1p and R3p.

## 2027-01-02 · U1–U2 · What can an observer learn from inside?

**Decision.** Begin with experience as the motivation. Ask for the [simplest universe](open-problems/Inside.md) permitting discovery, testing and correction of a model of the world and the instrument itself. Make access to records, actions and other observers explicit. Preserve the gravity and clock problems.

**Results.** [T108](theorems/three-readings.md) distinguishes a finite replay from a private intervention. Four three-port shots identify 81 possible rigs under [A111](assumptions/). A stuck switch gives perfect forecasts with wrong explanations on 54 rigs. At one fixed setting two shots still reveal a shared change despite unknown stable bias. A change of bias can imitate that same event. [T109](theorems/path-calibration.md) proves the exact threshold n > 2t for reading a common change or identifying at most t local drifts from faithful neighbor comparisons under A112. The threshold holds for any nontrivial group.

**Scope.** The supplied observer tests a rule within a small family. The tests do not detect subjective experience, force a particular symmetry group, or derive dynamical geometry. See [Lean scope](formal-proofs/README.md) for the boundary between checked statements and the external counting and implementation arguments.

**Verification.** Based on 4b5a435. Lean 4.19.0 clean Lake build passed with 561 axiom reports, including 26 new reports. Only standard Lean axioms appeared. The full `python3 check.py` run completed all 115 scripts. Both new integer checks also passed independently.

**Next.** [U3](open-problems/Inside.md#u3--which-interventions-can-i-trust) tests a failure shared by several receivers. Compare a persistent fault with one that moves between an active calibration and a private intervention. Keep R6i, R1p/R3p and P09d.18 open.

## 2027-01-02 · U5–U6a · Discovering the rule that runs the observer

**Decision.** Separate eventual correctness for each intervention, eventual simultaneous correctness for the full response law, and a sound announcement of completion. Leave the experimental interface explicit. See [T110–T113](theorems/law-discovery.md) and [A113–116](assumptions/).

**Results.** A single learner discovers every fixed site's influence in the limit with no range bound. When a finite range exists, exhaustive patch experiments eventually recover the whole response. No finite record certifies that result across unbounded widths. Even classifying whether a finite width exists defeats every proposed deterministic adaptive point-query judge on some static law with unchanged hardware. A ranked program search can settle on the first correct program if present. Reversible learning with a growing archive survives. Permanent correction from error fails on a closed finite reversible orbit.

**Self-test.** The same unknown operation powers the correction circuit and answers world probes. A hidden exception at address 64 defeats an apparently stable two-site fit. In the hidden-port control, two raw gates give identical finished outputs even with the entire external table available. One mixed-input internal reading suffices to separate them. Duplicate addresses remain ambiguous. A fixed intervention wins this test. The case for adaptive experiment selection remains open.

**Scope.** Classical one-dimensional staged experiments suffice for these tasks. Order of arrival, physical duration, logical erasure, higher dimension and gravitational response have different removal tests. The proofs retain prepared inputs and reliable memory. No inference about subjective experience, autonomous construction or physical entropy follows.

**Verification.** Based on 4ae1e42. Clean Lean 4.19.0 Lake build passed with 611 axiom reports, 50 new, all standard. The full `python3 check.py` run passed 116 scripts. After adding the hidden-port control the final `python3 check.py law_discovery` passed separately, including all 17 hidden placements. The [Lean register](formal-proofs/README.md) separates kernel-checked results from physical interpretations.

**Next.** [U6b](open-problems/Inside.md#u6--which-part-of-the-instrument-is-mine) asks when one chosen test can beat every fixed test of the same cost. Keep U3, U4, R6i, R1p/R3p and P09d.18 open.
