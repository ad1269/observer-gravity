# Can an observer discover the rule that runs it?

**U5 · T110–T113 · [A113–A116](../assumptions/)**

Suppose I know how to change one bit of the world. Can I find out whether changing it ever changes what I see? Yes, in the limit, even without a bound on how far influence can reach. Can I eventually settle whether there is *some* distance beyond which nothing matters? In general, no. The two answers hold for the same experimental interface.

In [U1](three-readings.md) the observer knew the form of its own bias. Here the response can be any fixed Boolean function of a finite patch. The device can be wired from the very rule it is trying to learn. Its program, memory and access to experiments still come from us. This is an experiment about learning one law inside a specified apparatus.

## One interface, several meanings of discovery

Number the sites of a binary line in the order $0,-1,+1,-2,+2,\ldots$. Set finitely many bits, with zeros elsewhere. The natural number $x$ encodes this preparation, least significant bit first. A measurement gives $f(x)$ at the origin. Any such $f$ is allowed initially. Reset, precise addressing, stable bit values and repeatability are strong physical premises. A hidden internal state, noise or a restricted trajectory changes the problem. The general negative results allow any adaptive choice of the next patch from the transcript.

| Test | Quantifiers or observable | Verdict |
|---|---|---|
| A particular response | For every $x$, eventually all estimates at $x$ are right | Yes for every $f$ with exhaustive probing |
| One causal dependence | For each site, does some preparation reveal its effect? | Yes in the limit. A positive witness is conclusive under the intervention premise |
| Whole law | After some stage every estimate agrees with $f$ on *all* inputs | Yes for all finite widths with one learner. Impossible for unrestricted $f$ |
| Eventual classification | Is there a finite width at all? | No universally correct eventual yes/no verdict, even with known working gates |
| Certified completion | Sound declaration at some finite stage | Impossible even with a promise of finite but unbounded width |
| Self-prediction | Raw output of every gate of a specified circuit with inputs fixed | Four known raw settings suffice. With a hidden address and a passing finished circuit, one internal reading suffices after the four output tests |
| Public prediction of one's response | The action is forced to negate the announced bit | Impossible even with the exact response law |

The central conjecture under attack was that one deterministic experimenter could eventually get *all* responses right simultaneously for every fixed law compatible with its hardware. A single fixed counterexample per experimenter refutes it. The law never changes mid-experiment. The negative results concern total guesses on a countable set of point experiments. They do not address randomized guarantees, average loss, uncomputable inference procedures restricted to computable targets, or direct access to a description of the dynamics.

## T113 · What can be learned without a range bound?

At width $n$ prepare all $2^n$ patches with addresses below $2^n$, reusing old answers. Store the table $T_n$. Predict

$$
H_n(x) = T_n[x \bmod 2^n].
$$

At the next stage predict each new reading **before** measuring it, then record the discrepancy and correct the prediction. For any fixed $x$, once $2^n>x$ this answer never changes. This much is memorization. The choice to pad untested sites with zero is an inductive bias.

**Actual interventions.** At site $j$ search the table for two prepared inputs $x$ and $x+2^j$ with bit $j$ initially off and different outcomes. Return yes once a witness appears. There are no false positives. If an effect exists on a finite background it has a finite witness, which eventually enters the table. Conversely, if no site outside a finite prefix ever matters, zeroing the finitely many set bits beyond it one by one preserves every answer. This gives a finite width. Otherwise the estimate stays negative. No range promise enters this proof. A negative answer at a given stage is provisional. Observing changes only on an uncontrolled trajectory would invalidate the causal interpretation.

**Transfer.** Say a law has width $r$ when $f(x)=f(x\bmod 2^r)$ for every $x$. Then $H_n=f$ for every $n\ge r$ by divisibility. Conversely every $H_n$ has width $n$, so even a single globally exact estimate from this learner entails some finite width. This is a characterization of this particular learner. Other learners can identify some infinite-range rules. Width counts sites in the given order. A symmetric radius $R$ fits within $2R+1$ sites.

To estimate the smallest width, test increasing $j\le n$ and take the first block of length $2^j$ that repeats throughout the table. Once width $n$ suffices, the test passes exactly for the true widths among those $j$. It can pass prematurely. For a homogeneous synchronous line with finite range the recovered table applies at every translate, including patches cut from infinite configurations. Iterating the same local update then predicts later configurations by induction. Homogeneity, update convention and the extension to infinite configurations are supplied. Point probes alone do not establish them.

**A finite record cannot certify completion.** Choose $b=2^k$ larger than every query to date and larger than three. Copy the first $2b$ entries of the actual law, flip only entry $b$, and repeat that block. This finite-width alternative has the same gate and produces exactly the same adaptive transcript. It differs at $b$. With a known upper width $r$, exhaustively testing $2^r$ inputs would settle the question. If each entry is free, skipping even one setting leaves a twin.

**Even indefinite yes/no testing can fail.** Suppose a judge eventually says yes forever on every finite-width law with the same four gate entries. Start on a periodic table with those entries. At stage $n$ simulate the first $n$ queries on the current table. Freeze all answers used so far. Whenever the judge says yes, choose a fresh $2^b$ outside the frozen region with $b\ge n$, give it the opposite answer to zero, and periodically repeat the enlarged block. Always increase the frozen region. Every coordinate settles, giving one static target with exactly the simulated histories. If only finitely many yes votes occurred, the final periodic table would force another yes. Hence there are arbitrarily late yes votes, each defeating all widths through $n$. The target has no finite width. A judge that fails the initial premise already fails on a finite-width law.

This is the difference between discovering every particular effect and discovering that the list of effects is complete. The judge can know the exact logic of its own hardware throughout. See [LocalDiscovery](../formal-proofs/ObserverGravity/LocalDiscovery.lean) and [LocalityTest](../formal-proofs/ObserverGravity/LocalityTest.lean).

## Running the observer on the unknown rule

Reserve the restriction $g(a,b)=f(a+2b)$ with all other inputs zero. Require that this restriction be NAND or NOR. The same fixed wiring works in either case and receives no gate identifier. To see why, write $I(x)=g(x,x)$, $B(x,y)=I(g(x,y))$ and $E(x,y)=g(I(x),I(y))$. In the NAND world $B,E$ mean AND, OR. In the NOR world they swap. The circuit

$$
E\left(B(1,g(x,y)), B(0,I(E(x,y)))\right)
$$

computes NAND in both. Constants, fan-out and the wiring itself are supplied. Four wired NANDs implement XOR. Two XORs compute the prediction error and flip the predicted bit exactly when it was wrong. The circuit works before the observer knows which raw gate it uses. Its visible NAND outputs alone cannot separate the worlds.

The first four patch measurements identify the raw gate. For **any** finite circuit of those raw gates with given wiring and inputs, substituting the learned gate now predicts every node, even inside the learning circuit. The executable check loads the four measured bits into multiplexers built from the same physical gates, uses them to predict a whole correction trace, then compares against a separate physical replay. The observer receives neither the hidden function definition nor the trace as training data. The harness records traces for scoring. This is conditional prediction given the inputs. It makes no claim to predict a fresh measurement in advance of learning its law.

This construction supplies the correspondence between world probes and internal gates. It leaves open how to discover that correspondence. The schedule, head, latches, bit convention, blank cells and test port are trusted. This is a staged line experiment with a shared primitive. A closed homogeneous automaton that builds and calibrates these facilities from its own dynamics remains open.

### U6a · Hide the connection to the world

Remove the given gate address. Keep the wiring fixed, allow **any** of the 16 deterministic two-input Boolean gates, and observe the four finished outputs. If they spell NAND, Lean proves that the raw gate must be NAND or NOR. This derives the two-way ambiguity from the finished device's behavior. It still assumes two reliable input pins, one output and the same operation at every node.

Even if the whole world table is given, it can contain both operations at different addresses. With the address hidden, both implementations have identical finished outputs. Any estimate from those two complete tables fails on at least one implementation. Consequently adaptive queries to those tables cannot work either. One internal tap on inputs $(1,0)$ gives 1 for NAND and 0 for NOR. That single measurement suffices for every subsequent circuit prediction. Tapping $(0,0)$ or $(1,1)$ fails. If the same operation occurs twice, the physical address is still ambiguous.

The independent finite check puts all 16 gate blocks plus a duplicate NAND in one world. Grouping by finished truth table leaves five groups of sizes 5, 2, 1, 7 and 1. For each group, split on each informative raw input pair. Choose the pair minimizing one plus the larger remaining query cost, with cost zero at a singleton. Optimal worst-case raw reads are respectively 3, 1, 0, 3 and 0 after four finished readings (48 raw evaluations). These are exact decision costs for an external diagnostician. Its search, tap hardware and readout memory are additional. All 17 placements predict the raw traces of a composite correction circuit. Duplicate NAND addresses remain indistinguishable. The test leaves open how a device with unreliable logic would run that search itself.

### Exact controls and costs

Run [law_discovery.py](../simulations/law_discovery.py) with `python3 check.py law_discovery`. All checks use integers. There is no random seed, fit tolerance or sampling prior.

* Across all 16 two-bit operations the wiring succeeds exactly for NOR and NAND. A constant-zero gate fails to correct a zero prediction of a one. This refutes universality of the wiring, leaving other constructions open.
* All 256 three-bit truth tables were checked for repetition and transfer over 64 addresses. The 32 compatible tables also ran the physical correction circuit. Two further rules used a hidden exception. In all 34 cases four forced input pairs gave 384 predicted raw gate events per circuit test, all correct.
* For either compatible gate, repeat its four outputs and flip exactly residue 64 modulo 128. The first 64 answers match the simpler law. The first new error is patch 64 after the two-bit fit. The smallest inferred width goes from 2 to 7. The next 128 predictions are correct. Both learned rules give all four successive configurations on all 512 initial nine-site rings. This is transfer to composite states conditional on the same local update, with no new training during rollout.
* An infinite-range alternative XORs the gate with the parity of bits beyond the two pins. A single far bit defeats every estimate of width at least two on a new input. The script checks widths 2 through 12. The single-bit argument continues indefinitely. In a class containing a parity program the same law could be easy.

At width $n$ the uncompressed observer holds $2^n$ bits with $2^n$ distinct preparations. Repetition testing for all candidate widths costs at most $(n+1)2^n$ comparisons for external scoring. A single-site witness search costs at most $2^n$ comparisons. The staged implementation uses a separate input track and a head shuttling out and back on the memory line. A trip to address $i$ costs $2i$ hops. At width eight, training uses 256 probes, 86,870 memory hops and 24,576 raw gate calls (12 per wired NAND, 96 per correction). Loading four entries adds 12 hops. Predicting and checking the four traces adds $384(144+1)$ calls. Total per hidden-exception run is 86,882 memory hops and 80,256 raw gate calls. These counts omit preparation, clock generation, measurement latency, resets, routing within the processor, trace instrumentation and external scoring. The calculation has no energy or thermal units.

## T110 · The limit of changing theories

[DiscoveryLimit](../formal-proofs/ObserverGravity/DiscoveryLimit.lean) allows **arbitrary** deterministic policies and total model builders, including ones that invent new representations. At each stage pick an address above the already frozen region and outside every prior query. Fix that answer opposite to the current model's prediction there. Answer the policy's next query consistently and freeze through both addresses. Leave the first four hardware entries unchanged throughout. Evaluating coordinate $i$ uses at most $i+1$ construction stages. The final static law reproduces the actual transcript at every stage. Some fresh coordinate is wrong at every stage, possibly a different one each time. This says nothing about the error rate on the actual queries. A separate sequential construction can defeat every next-bit forecast when the next setting must always be fresh and sequential.

Both this diagonal and the locality test are effective relative to total executable policies and estimators, with an executable starting table. Thus restricting targets to computable laws alone does not rescue a computable total learner. This effectiveness inference is external to Lean, which verifies the functions and equalities. One construction stage can be arbitrarily expensive. Neither diagonal establishes that a particular finite-range autonomous universe defeats every possible resident observer.

The simpler control starts with all zeros and permits finitely many exceptions at unknown positions. Sequential recall with zero default converges globally on exactly those tables and can never soundly certify completion within the family. Finite support of the *response table* is different from a finite interaction range, which produces a repeating table.

## T111 · What Occam's razor buys

[RankedLaws](../formal-proofs/ObserverGravity/RankedLaws.lean) sees the first $n$ answers and tries the first $n+1$ entries of an ordered list of total predictors. Take the earliest exact fit or return sentinel $n+1$ if none fits. Every false candidate has a finite witness. If a correct program occurs, the learner eventually selects the earliest correct index. If none occurs, its output eventually exceeds every fixed index. Escaping the list's finite prefixes supplies no finite alarm. A uniformly executable list always misses the executable law $i\mapsto 1-H_i(i)$.

Ranking may encode simplicity only after a description language and a total evaluator are chosen. There are at most $n(n+1)$ response comparisons using $n$ stored readings. Predictor execution cost is additional. Expanding beyond a fixed menu works. A guarantee for every law still needs a restriction somewhere. The unrestricted pointwise and influence results explain what survives without it.

## T112 · Try to remove each proposed necessity

[LearningArrow](../formal-proofs/ObserverGravity/LearningArrow.lean) gives two useful controls. First, any deterministic transition on a state with decidable equality lifts to a bijection using a direction bit and a stack of complete prior states. Starting with a blank stack reproduces every step, storing one extra state per tick. Second, if a closed injective system visits at most $M$ possible states, it returns to its initial state within $M$ ticks. An unchanging readout function that eventually stays correct was already correct. After an error, $N$ consecutive correct ticks require $M>N$. Include every clock, store and reference in that count. Occasional success, a long useful lifetime or accuracy at selected readout times are weaker tasks.

| Proposed necessity | Removal attempt and boundary |
|---|---|
| Time | For a fixed scan, replay the longest complete prefix of an unordered set of labeled answers. Eventual stabilization over evidence inclusion is equivalent to stabilization over prefixes. Arrival order, a common clock and a duration scale drop out. Accumulating evidence and acting on a prediction still require logical order. No derivation of physical time. |
| Entropy increase | The reversible lift preserves the observed learning history. Logical erasure is dispensable with an initialized, growing archive. A finite closed permutation fails permanent correction from error. Neither result decides the thermodynamic cost of preparation or a cosmological entropy gradient. |
| Spatial metric | Store addressed experiments in an abstract transition system. Even on the line, change all link lengths from 1 to alternating 1 and 2 at fixed ticks per hop. The histories agree by induction. A metric cannot be recovered this way. Addresses and causal access remain. A fixed speed per unit length would change the test. |
| Three dimensions | One spatial line suffices for the staged apparatus. At the abstract level a single state variable could encode the full transcript, with growing state capacity. No absolute minimum dimension follows. |
| Quantum mechanics | Deterministic classical bits suffice for the exact task. A physical implementation in our universe is a separate question. |
| Relativity | A preferred discrete update order suffices. The ring test uses synchronous updates. Lorentz symmetry is absent. |
| Gravity | No dynamical metric or gravitational response appears. A finite-area observer with a required common readable code faces a separate conditional [T107](gravity-access.md) constraint. |
| A triad | One instrument with repeatable interventions suffices here. [T109](path-calibration.md) needs redundancy under its fault model. A trusted experiment port trades away that protection. |
| Consciousness | Adding either value of an inert experience label changes no transcript. This is an identifiability failure. It does not construct an unconscious observer or resolve whether experience requires additional physics. |

The smallest next attack is to make the observer choose and operate its own test port. Can adaptive testing beat every fixed probe of the same cost when the finished device works? See [U6](../open-problems/Inside.md#u6--which-part-of-the-instrument-is-mine).

### Context and reproduction

Identification in the limit has a long history. Compare [Gold (1967)](https://homepages.math.uic.edu/~lreyzin/papers/gold67.pdf), [Legg on prediction](https://arxiv.org/abs/cs/0606070) and [Wolpert on inference devices](https://arxiv.org/abs/0708.1362). Their tasks and quantifiers vary. No priority claim is made. The proofs here are self-contained.

Run `cd formal-proofs && lake build` and inspect the reports described in the [Lean register](../formal-proofs/README.md). Only the listed formal statements are kernel checked. The physical interpretation, simulation, cost model and feature comparisons need independent review.
