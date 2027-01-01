# Relational foundations · R1p, R3p and R6i

**Program.** Can a quantum state and its accessible subalgebras support clocks and spatial transport without assumed spacetime? Start with finite tensor factors. Their identification, allowed comparisons and internal symmetry are substantial inputs. The target omits external geometry and time. Distinguish that target from the supplied generator in the R1b dynamics. Use [A41–57](../assumptions/). R1–R6 refer to this track, separate from the old R00–R04 baseline.

## R1a, R3a, R2a · Restricted resolutions

1. [T38](../theorems/modular-clock.md). Simultaneous modular transformation of a state and all its records is undetectable. Change the test to stationary conditional readings. Their optimal accuracy has a sharp bound, and generic spectra do poorly at exact covariance.
2. [T39](../theorems/modular-route.md). Two pair logarithms can supply a three-cycle on every input. When the total generator aligns continuously with their commutator, the conditional clocks and route are realized by one chiral family. This also collapses the prospective extra direction. Opposite global flows have identical pairs.
3. [T40](../theorems/modular-defect.md) and [T40b](../theorems/modular-words.md). Conditional mutual information limits typical pulse signals. A spectral floor permits bounds for arbitrary preparations and signed pair words. Rare input, long action and noncommuting overlap controls identify distinct failure modes.
4. [T41](../theorems/modular-gluing.md) and [T41b](../theorems/modular-degree.md). Agreement of shared states fails to imply global existence. A different test requires equal reduced predictions after writing a new record. It rejects opposite orientation, even where a joint state exists. Agreement of unreduced operator actions is too strong for interacting triples.

## R2b · Resolved in the specified class · Can the universe itself reproduce both local clocks?

**Falsifiable target.** On four qubits $A,B,C,E$, take $h=1$ and the equal-sign triples $\rho_h$ on $ABC$ and $EBC$ of T41. Does **any** faithful extension $\Omega$ and one scale $\lambda>0$ give the same $BC$ output under global and triple modular evolution on a neighborhood of zero for every trace-preserving preparation $\mathcal W$ on $BC$? With $U_\omega(t)=\omega^{it}$ define

$$
G_\omega(t,\mathcal W)=\mathrm{Tr}_{\text{outside }BC}
[U_\omega(t)\mathcal W(\omega)U_\omega(t)^\dagger].
$$

Test $G_\Omega(\lambda t,\mathcal W)=G_{\rho_h}(t,\mathcal W)$. The two triple predictions already agree. The missing comparison is to the four-body generator. Do not fit a different rate per intervention or recompute the generator after writing. The proposed test is stronger than agreement of records. Document whether it is physically motivated.

**Answer.** [T42](../theorems/global-clock.md) excludes every faithful extension, including additional finite systems. One bit reset and opposite coherent turns at the readout suffice. The transfer fixes a two-point correlation, the turn data fix the rate via that correlation, and a norm equality lifts the readout to both triples. At twice the transfer time these give distinct operators. The three-axis quantitative version controls a continuous time window. The proof assumes the intervention menu. It has not derived the menu from an autonomous quantum observer.

## R2c · Resolved for the specified protocols · Are classical records alone inconsistent?

**Change one resource.** Keep both triples, $h=1$, the global four-qubit model, fixed pre-write generators and one rate from R2b. Restrict both writing and readout to the $Z$ basis. Allow an arbitrary stochastic channel from the two input bits to the two output bits, implemented by measuring $BC$, discarding the measured pair and preparing the resulting basis state. Also allow a single-port version leaving the other qubit untouched. No coherent kicks, external retained measurement outcomes or conditioned comparison. Read the joint $Z_B,Z_C$ distribution after the evolution. Can all these probabilities agree on an interval?

1. Begin with the two single-port $B$ resets. The sharp transfer still forces $Z_C(T)=Z_B$ by T42. Check the reverse transfer and the period. A diagonal operator identity alone does not fix the action on coherences.
2. Enumerate deterministic writes. By convexity it suffices to test the 256 two-port functions and four functions at either single port. Derive the remaining accessible response coefficients. Test whether they recover any kick data without assuming arbitrary coherent control. A fit at selected times needs verification between them.
3. If agreement survives, exhibit a faithful extension and the undetectable part of its action. If it fails, identify the smallest classical witness. Price measurement, replaced records and any history that must remain accessible. A weaker test changes the observer model and cannot undo T42.

**Answer.** [T43](../theorems/classical-clock.md) rules out exact agreement for the prescribed full marginals with just three of the 264 rules. [T44](../theorems/classical-history.md) keeps the initial classical distributions of both triples and all shared classical histories. A faithful global model now works, although the actual marginal logarithms give wrong predictions. A later comparison of both private bits is strictly stronger.

## R2d · Parallel · What does it cost to compare the delayed private records?

At $h=1$ keep A47 in four qubits. Fix the full shared density matrix, initial triple bit distributions and all shared classical histories from T44. Assume a minimum eigenvalue at least $η>0$ and no extra clean register. For either fresh bit $c$ reset only $C$ to $c$, wait $T$, and bring $A,E$ together. Minimize the **worst over the two inputs** of the probability that at least one outer bit disagrees with $c$.

1. [T44b](../theorems/delayed-records.md) bounds the liminf of error divided by $η$ between 28.0119 and 29.0234. Determine whether the ratio has a limit. The coherent flag construction uses resonant floors. Vary the flag phases and spectra at intermediate floors before conjecturing a constant. The 16 settings of T43 give a necessary relaxation with a three-level decomposition. Repeat with opposite bit labels for the two-excitation sector. Test candidate minimizers on longer histories before claiming sufficiency.
2. Separately add one fresh memory bit. Include its initial spectrum, the permitted coupling, the order of access and any surviving record of the input. An externally supplied copy gate demonstrates capacity only. Distinguish autonomous comparison, a paid intervention and a relabeling.
3. For a noise-tolerant variant, fix a floor and a bounded rate. Control timing error and replace exact zeros by explicit leakage. Distinguish a bound on the 16 observed probabilities from the bound on hidden coherence at exact agreement.

**Selection and convergence.** Independently compare the responses of the pair commutator and total modular generator on identical records as in [T39](../theorems/modular-route.md). Rank gain alone would still need finite transport and both [mixed brackets](../theorems/mixed-shift.md). Alternate with [P09d.4](P09.md) for a comparison under joint loading. Keep the [T36 echo tests](../theorems/echo-geometry.md) as targets without importing their affine geometry.

## R1b.1, R3b.1 and R4a · Restricted resolutions

* [T45](../theorems/relational-echo.md) gives two finite observers that store receipts and infer the same shortest contact distance in all completed branches of a fixed local Hamiltonian. The static kernel needs no update order, while active accumulation still uses a prepared boundary and evolution law. The cone exponent and two matched loads distinguish an external change in receipt probability from internal geometry.
* [T46](../theorems/record-brackets.md) separates the shift and clock responses on arrival records. One lag exposes every edge coefficient in the reverse bracket. Fixing all clock readings leaves only scalar data action for words in these clocks.
* [T47](../theorems/record-dimension.md) gives equal finite transcripts and different global growth powers. Hold the rule fixed across dimensions. Neither a supplied contact graph nor its inferred dimension answers why three large directions persist.

## R1c/R3c · Restricted resolution · Which order differences are physically observable?

**Smallest test.** Two adjacent clocks at heights 0 or 1. Each observer has a public bit and a private two-state carrier slot. Keep one excitation in the two slots. On the four directed raises use local reversible maps with identical public logs for both paths to 11. Start with the identity versus SWAP example of T46. The unrestricted flat construction and an exact common kernel for arbitrary ready data are already excluded as sources of a nontrivial loop action.

1. First restrict path independence to the public algebra. Can the two orders move a marker at fixed readings while all allowed later exchange experiments agree? Include a local occupation copy into a fresh bit on either side as a control. It should reveal a moved basis marker immediately. Classify the remaining invisible actions when only a specified set of later contacts can be read. Vary one allowed reader at a time.
2. Distinguish a change of route that is a physical event from a mere change of schedule. If a route needs its own record, count it and incorporate it in the Hamiltonian. Require the same ready cost for both orders, use a conserved excitation and include interaction energy. Repeat the one-lag and both mixed tests on the new generators. Reject success confined to flat states or to a projected intermediate product.
3. With [P09d.4](P09.md) require an internal comparison under load. Match the initial currents and available joint stress data as well as the energy statistics of T45. Compare two carriers on identical receipts. Distinguish a changed waiting time from a changed inferred distance. Reuse the rule in more than one growth dimension before considering a selection claim.

**Answer under A51.** [T48](../theorems/route-reader.md) gives the two-reader classification, a paid independent route and an obstruction for both clock lags with arbitrary unitary edge data. [T49–51](P09.md) distinguish pinned echoes, moving source records and loaded spectra. A complete dynamical comparison including matched stress, clocks and moving relays is open.

## R1d/R3d · Restricted resolution · Is the relative comparison physically available?

At fixed finite gap, use [T52b](../theorems/relative-beat.md) and [T53](../theorems/harmonic-binding.md). Begin with two neighboring sites with two alternative source configurations of identical dressed energy. Model the label mixer, its clock, transported charge and battery explicitly. A global off-diagonal matrix element between labels is presently a supplied operation.

1. Construct a finite local Hamiltonian that prepares the two branches and transfers their phase to one readable bit. Compare an exchange of equal contacts with a redistribution that changes their binding. Include source dressing of the apparatus and keep total costs fixed between arms.
2. At positive gap, bound readout contrast and time with a finite occupation cutoff. State the order of the thermodynamic, gap, mixer and cutoff limits. A nonzero overlap of formal ground states is insufficient for bounded-cost preparation.
3. Compare the same experiment allowing an isolated battery to compensate energy. If the visibility premise becomes false, identify a reason the extra energy participates in the response, or retain this counterexample. Coordinate with [P09d.6](P09.md).
**Result.** [T57](../theorems/local-reader.md) prices a bare label reader with a coupled reserve, and finds an independent battery loophole. [T58](../theorems/paired-wave.md) extends it to a prepared paired wave ground sector. A physical reason for the reserve to couple, independent gain calibration and passive control of stored records remain open.

## R1e/R3e · Restricted resolution · Which records can a finite observer gather?

Use the measurements of [T55](../theorems/surface-reader.md) and [T58b](../theorems/wave-shell.md). Hold the total phase reference budget fixed before growing the region. Put a finite clock at the receiver. For two nested sets of accessible sites, bound the advantage at fixed report deadline with local links. Compare a field average with an optimized measurement. Vary the deadline after the access test.

Add a one-way output. Compare escaped identical states with escaped orthogonal states under the same no-return rule. Measure both the source interference and the best record available at each receiver. Keep the complete state and energy budget. A horizon interpretation requires an independent causal model. A static large-distance limit does not supply one. Repeat with the loaded mode of [P09d.7](P09.md).

**Result.** [T60](../theorems/deadline.md) proves deadline and thickness bounds and prices capture with independent taps. A single aligned reference suffices given preparation. The escaped state, even at fixed cost, matters. [T62](../theorems/removal-sum.md) constructs a different receiver using an imposed coherent background.

## R1f/R3f · Restricted resolution · One distant bit or a permanent record?

Take the two T62 sources of equal energy. Does the optimal single-snapshot discrimination probability approach one with enough returning sites? Compare a distributed receiver with a fixed local source operation as in [P09d.8](P09.md). Start with the symmetric outgoing mode of the four-site path. Then grow a three-dimensional annulus and bound correlations before treating regions as independent. Compare the full quantum measurement with number-only readout.

Price the phase background and replace simultaneous swaps by sequential energy-conserving couplings with a hard battery ceiling. Keep the elapsed time, record quality and disturbance separate. For the T60 wave compare with independent weak taps at the same mean work. A no-return link is a channel assumption, not a derivation of a causal horizon.

**Result.** [T62b](../theorems/permanent-record.md) proves a necessary and sufficient site count for perfect discrimination over arbitrary masks in the collection box. An autonomous bounded-energy controller cannot prepare the opposite full branch quickly. The fixed reference preparation and capture model are still assumptions.

## R1g/R3g · Partial resolution · Price the field and test charge-matched access

Compare [P09d.9](P09.md) alternatives on the same distant masks. Estimate the residual number after removing the predicted mean. Test a collective coupling to one smooth mode with a hard battery ceiling instead of independent swaps. Explicitly supply any reference state or time-dependent gain, count its cost, and compare with a passive receiver. Keep the energy budget for preparing the branch separate from the work of capturing the record.

**Result.** [T64](../theorems/regular-charge.md) controls the total displaced exterior occupation. [T65](../theorems/charge-crossing.md) distinguishes a cheap collective pointer from a global spectral operation and proves a strict support obstruction. [T66](../theorems/dimension-wave.md) prices the static field and derives a conditional dimensional filter. A physical finite receiver has additional costs.

## R1h/R3h · Restricted resolution · Can a finite observer actually measure the flux?

Use [P09d.10](P09.md). Start with one plaquette, two matter sites and a compensating boundary. Can gauge-invariant probes at each link transfer the flux sum to a degenerate memory with a finite clock and hard battery while leaving the state close enough for the next reader? Give the time to return a bit. Then remove one link or impose fixed imprecision per reading, and compare cumulative noise to T66's correlated shells. Explain which physical principle would make the entire exterior record necessary. As an independent geometry control, compare the first echoes for the two [closed spaces](../theorems/closed-light.md) at equal clock calibration.

**Result.** [T68](../theorems/flux-reader.md) works with no crossing current and engineered magnetic terms. It has a finite battery but no hard bound on transient bare Maxwell work. [T67](../theorems/gauss-record.md) characterizes incomplete snapshot access. The permanence requirement remains a choice. The independent [closed-light comparison](../theorems/closed-light.md) distinguishes the two first returns at the same radius.

## R1i/R3i · Restricted resolution · Can an observer record a transfer through its cut?

Pair with [P09d.11](P09.md). Begin with T68's square. Let a carrier cross between the two contacts in a coherent superposition of arrival times. The old phase need no longer commute with free evolution. Specify whether the desired bit is initial charge, final charge or net transfer. A measurement of trajectory can itself destroy interference.

1. **Time.** Build a finite, autonomous two-reading memory. Measure return probability, battery change, clock resolution and disturbance against the freely evolved state for each specified input class. Start with sharp endpoint sectors. Test whether a superposition requires dephasing or an explicit reference.
2. **Space.** Repeat with two nested cuts and compare their clock readings. Send a neutral excitation as well as a charge. Test distance estimates against an adjustable dwell time or a localized mode as in [T69](../theorems/neutral-energy.md). Distinguish detection delay from propagation. Derive any claimed invariant from the records. The lattice dimension is still supplied.

**Result.** [T70](../theorems/moving-cut.md) distinguishes programmed crossings, independent hopping, coherent order and timing resolution. [T71](../theorems/nested-clock.md) recovers tree distance given physical switches and tests cycles with a different probe. [T72](../theorems/boundary-counter.md) records energy imports in another model. These are separate controlled experiments.

## R1j/R3j · Restricted resolution · Can an independent observer read the junction?

Pair with [P09d.12](P09.md). Launch a packet at an unknown time at the [T74 junction](../theorems/band-junction.md). Start with its degenerate conversion bit. Replace the prescribed final readout by a finite arrival-triggered clock and reserve. Compare a nonreturning packet, a reflected packet, and delayed re-emission by a trapped state. Bound failure and disturbance against the same dynamics with the detector removed. Define a timing window and price how it is established.

Use the same edge hardware for carriers with different speeds. Can both recover the same contact count when one splits into two? Require a rule for whose bit continues across a split, check the inverse process and test interference on a loop. Expose any identification of cells provided by the experimenter. Compare the recovered count to arrival delays after changing only the junction energy.

**Result.** [T76](../theorems/junction-clock.md) stops a clock on conversion and discriminates two free delays. Its physical time record is reversible. Recoil needs an extra transport mark on the excited head. Five supplied contacts survive on joint events across carriers. Independent origin of time, persistent reset and identification of contacts are still open.

## R1k/R3k · Restricted resolution · Can the observer identify motion itself?

1. **Time.** Compare the two internal energies of the moving head at fixed momentum. Build the preparation and final phase comparison into one experiment. Include the phase reference and use one analyzer across inputs. Report joint and conditional accuracy, failures, time window, aliasing and disturbance. Challenge the gap prediction in [T77](../theorems/energy-current.md) with momentum spread, bound branches and a clock whose reference recoils too.
2. **Space.** Give observers two independently writable and readable record algebras but hide the contact labels. Construct two realizations with identical allowed record histories in which one hop is respectively internal or crosses a boundary. Then add one comparison operation, such as a local reversible tag controlled by one independently addressable memory. Characterize which cuts become identifiable up to relabeling. A protocol that presupposes all edge switches fails this stronger test.

Pair with [P09d.13](P09.md). Test whether the releasing split preserving parity still lets the observer read a separation on one launch. No dimensional selection follows from a one-dimensional regulator.

**Result.** [T79](../theorems/ramsey-motion.md) uses one finite analyzer with supplied pairing and recoil. [T80](../theorems/record-cuts.md) breaks the two-memory ambiguity with one extra binary operation and recovers a ring given addressable reaction inputs. [T81](../theorems/reciprocal-records.md) reconstructs a Lorentzian form on reciprocal scores. [T82](../theorems/collision-kinematics.md) gives a false positive for actual motion.

## R1l/R3l · Restricted results · How can a reference change be physical?

1. **Time.** Replace the logical mode exchange in T79 by interactions that act only when records meet. Track reference depletion, failed preparations and shared phases. Compare bare and loaded clocks with a single apparatus, and bound the accuracy of identifying inverse mode pairs using the measured histories.
2. **Space.** Find two realizations with the same T81 inter-observer readings, one using internal rotations and one translating a record between independently addressable algebras. Identify a minimal further experiment sensitive to the translation action. In the T80 ring, require the putative translation to shift the independently acquired coincidence records of every species. Challenge the identification by local re-encodings, dark sectors and higher-dimensional graphs.
3. **Composition.** Compare pooling two streams and keeping both qubits. Test whether one can preserve the scalar comparison law and local correlations under a physical compression with a priced discarded register. A filter with an unrecorded failure branch is insufficient.

Pair with [P09d.14](P09.md). The central issue is whether the same transformation acts on the reference, the traveling excitation and the observed transition probabilities.

**Result.** [T84](../theorems/local-clock.md) implements the difference comparison by contact, with a finite shared phase and failed preparations. [T85](../theorems/record-transport.md) separates internal change from transport under sharp address symmetry and prices pooling. [T86](../theorems/exchange-loops.md) classifies bounded parallel uses at fixed occupations.

## R1m/R3m · Partial · Which comparisons can local observers actually perform?

1. **Time.** In T84 start with a single common local source and launch two heads. Make them meet again without a timed pulse. Compare the resulting signed records with the incoming scattering calculation as launch distance increases. Bound failure by a finite time or let another outgoing record certify it. Include the unused continuum and phase resource. Keep the T79 sum setting open.
2. **Space.** Restrict the T85 tests to states that this same source can prepare. Seek a phase twist invisible there but visible in a transported three-copy trial. Bound the translation error on the tested subspace without assuming a global operator-norm certificate. Check both orientations.
3. **Joint test.** Implement the six-channel T86 loop with local switches. If recoil leaks which order was used, compute how much of the 1/4 ideal total variation survives. Demand a blank comparison whenever a phase is attributed to the moving system.

Pair with [P09d.15](P09.md). Keep R2d.2 and the question of autonomous succession independent of delay discrimination.

**Result.** [T88](../theorems/common-source.md) supplies a static source contact with two encoded alternatives and bounds one finite detector mode. [T89](../theorems/local-loop.md) bounds a restricted translation and reveals which charge correlations preserve contrast. The one-load seed cannot expose a parity twist. [T90](../theorems/storage-probe.md) transmits a static differential clock phase through the same readout with a supplied transfer.

## R1n/R3n · Partial · Can a physical reference test two orders of field changes?

1. **R1n.** Replace the prescribed exposure or spectrometer in T90 by a finite clock with a resolvable level gap and a registered stop. Compare rotated and unrotated controls at the same bias. Include timing spread, preparation work, misses and a bound on finite observation time. Do not silently import the T88 traveling analyzer.
2. **R3n.** At the four configurations of [P09d.16](P09.md) let the same reference take either route to the opposite corner. Keep the clock and recoil in both alternatives. Can a transported relative phase survive tracing the apparatus? Compare a controlled blank, nondegenerate counters and bounded leakage out of the selected levels. Check the reverse orientation.
3. **Joint falsifier.** If a field-independent device phase mimics the whole effect, vary binding while holding the reference fixed. If edge saturation still permits a sector-dependent phase, identify which microscopic commutation or locality assumption excludes it.

Keep R1m's unsupplied launch and detector, R3m's missing sector, the T79 sum setting and R2d.2 open.

**Result.** [T91](../theorems/relational-faces.md) reconstructs a contact graph and cyclic pointer order from one stationary state with a specified observable algebra. [T92](../theorems/order-meter.md) implements a stop and distinguishes projection phases from microscopic phases. Relative rates remain unidentified even under a fixed trace budget. [T93](../theorems/hidden-stress.md) reads a distant response on the same marks. The nonzero-coupling active detector uses a spectral idealization.

## R1o/R3o · Partial · Can the same physical reference establish succession and distance?

1. **R1o.** Use the T92 ready, middle and finished records. Determine what additional energy or transition correlations fix the relative weights of two updates. Test first with the same ready energy as well as the same stationary data. Require a local record of the elapsed comparison cost. A prescribed interval in a matrix exponential is only a control.
2. **R3o.** Give the reference a single excitation to carry across the contacts inferred in T91. Remove arbitrary pair access from the operational trial. Compare hop distance with return readings under a local change of load and under a permutation of internal energy storage. Try a branching graph with the same measurement rule.
3. **Joint falsifier.** If all readings are reproduced by independent rotors with an externally programmed route, identify an internal comparison which excludes that explanation. Allow a swap between the reference and observed body in [P09d.17](P09.md). Check when the comparison apparatus itself reveals the hidden energy or produces the apparent delay.

Keep the T79 sum setting, R2d.2, missing parity sectors and the arrow of time separate.

**Result.** [T95](../theorems/return-clock.md) recovers a T92 rate at fixed ready energy using a second stationary generator. An imposed capture law permits a finite clock reconstruction, with an exact two-level counterexample. [T96](../theorems/current-witness.md) gives a stationary comparison requiring two synchronized copies. [T98](../theorems/clock-ratio.md) compares both home slots of a loaded reference, with rare successes.

## R1p/R3p · Active · A finite capture process at useful yield

1. **R1p.** Replace the exponential detector bath with local resonant memory levels and a finite escape chain. Specify ready energy, record and release. Bound false return, backflow and errors relative to the assumed law on an explicit window. Can a physical flag select the readout without an appointment? Distinguish one-shot records from access to coherent phases across trials.
2. **R3p.** Test one versus two contacts with the T97 field and the same receiving device. Compare the two-slot count with measurements at rates where a joint success is frequent. Hold launch and detector parameters fixed across unknown weights. Exhibit a new indistinguishable pair or a lower bound on discrimination per launch for a bounded family.
3. **Common stress test.** Include the energy of the detector and the new exchange in [P09d.18](P09.md). Try to pass every comparison with unequal kinetic and internal gains. Challenge the interpretation of an internal rail switch as motion with a secret local bit.

## R6a–d · Restricted results · Can an observer expand the distinctions it can act on?

A finite controller can [recruit a growing archive](../theorems/frontier-walk.md). The [five-port trial](../theorems/self-model.md) supplies a finite model class and a ruler. It learns the internal differential response needed to predict the effect of a new attachment. Active self calibration closes an exact four-way passive ambiguity. A table compiled from the same evidence passes. [Two registers](../theorems/causal-pair.md) can have different IIT 4.0 system integration at one tick with identical full-energy meter histories on basis inputs. [A six-site reader](../theorems/edge-scan.md) restores an order hidden by binary records. [A loaded turn](../theorems/loaded-observer.md) separates information access and energy response.

## R6e · Restricted result · When should the observer recalibrate?

After one successful installation, change either a body slope or a world slope without an announcement. Let the head choose whether to spend a contact on a pilot, a differential self test or a new data bit. Compare equal total contact counts and equal initial battery. Construct pairs of histories that remain indistinguishable to passive readers but require different repairs. Test both noiseless and noisy comparators. Count missed discoveries and energy spent on calibration, control, blank registers and reading the archive. First test whether the two drift types are even identifiable up to the common choice of origin.

Require the new response to control a subsequent probe. A replay and a compiled table with the same evidence are different controls. Measure integration only on a specified physical transition kernel with stated units and time scale. Include the selector and memory in a second candidate. Require any proposed gravitational signal to survive energy, stress and spatial-support matching. Keep finite internal capture in R1p/R3p and kinetic conversion in P09d.18 distinct.

**R6e.1 outcome.** [T104](../theorems/calibration-drift.md) gives the clean optimum for every horizon and exact noisy controls. Routine reads can identify a fit. A six-step hidden-onset test loses the advantage of self tests at 10% comparator error. The selector and memory form a two-register SWAP for one response table. Conditional integration of the pair leaves the full apparatus open.

## R6f–h · What does integration require of space?

[T105](../theorems/integration-budget.md) separates system and structure integration and shows why a bare Hamiltonian norm cannot bound either. [T106](../theorems/integration-geometry.md) uses physical range and the normalized partition to constrain geometry. [T107](../theorems/gravity-access.md) needs a common encoding of interventions before a readout choice and a physical bound on its entropy. No gravitational law follows from IIT alone.

## R6i

**Can an instrument afford to prepare and read its own intervention states?** Start from the two T104 latches. Load all four inputs uniformly. Under the SWAP control, choose which output to decode only after a common local receiver has been deposited. Hold memory, preparation and recovery energy, spatial access and inspection time fixed. Compare the same query announced before loading, the constant-response kernel, and the [T103](../theorems/loaded-observer.md) matched-field null. A one-bit receiver answering both delayed questions perfectly without side information would contradict the proposed code model. Measure branch entropies against one reference before treating mean excess as a capacity.

Then repeat on a three-site COPY cycle, keeping track of input support, intermediate gates, redshift and decoder resources. Change the reference independently of the body to test whether the diagnostic should itself be calibrated. Check if the controller can maintain positive integration at a fixed readout cost as the optical span grows. An energy budget on the realized trajectory alone is insufficient. The gravitational application remains open until the same physical degrees of freedom satisfy the entropy and causal hypotheses together.
