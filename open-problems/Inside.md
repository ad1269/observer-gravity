# What can I learn from inside a universe?

**First premise.** I exist. I experience something. I can be mistaken about what I am, what caused the experience, and how much of the scene I perceive is constructed. Even the continuity of the person remembering yesterday is a further claim. The first premise gives a reason to ask the question. No Lean type or numerical score in this project is a definition of experience.

**Central question.** What is the simplest universe in which an observer can discover, test and correct its understanding of the universe and itself?

## What follows if I can act?

Seeing the night sky gives me a record. Turning a telescope and predicting what I will see asks whether the record depends on an action. Reversing the instrument asks how much of the image comes from the instrument. A second observer can point a lamp at a patch of sky without telling me which color they chose. Can I infer their choice from what reaches me?

Each sentence introduces a premise. Memory lets me compare. A repeatable setting lets me test. An intervention selected independently of the candidate recording gives a possible falsifier. Independent access to another observer's choice requires a physical communication hypothesis. Keep those premises visible. No finite history by itself establishes the ultimate origin of the scene.

[U1 / T108](../theorems/three-readings.md) makes the distinction concrete. An instrument with a stuck switch can give perfect forecasts while attributing its own bias to an external source. It may still detect a change. [U2 / T109](../theorems/path-calibration.md) shows exactly what a third receiver adds when one instrument can drift. Agreement is weaker than an intervention with consequences observable elsewhere. A sufficiently responsive simulation can implement those consequences too.

## What does “simplest” charge for?

Compare models on the same task. Hold fixed the allowed hidden states, questions, interventions, success criterion and access to side information. Report the local update rule and preparation as well as the number of sites. Count internal state alphabets, initialized correlations, memory, clock, communication, resets and, where defined, energy. If one construction needs fewer sites but a larger preloaded table, report both costs. Use a fixed description language before comparing program lengths. A hardwired answer stored in the initial state must be counted.

The first line experiment is a finite counterexample to needing dynamical geometry for this **limited** learning task. Its observer is supplied, and the controller already knows which experiments to try. A simpler universe could concentrate all of this in one large state machine if channels and internal memory were free. A meaningful minimum is relative to a specified interface. The stronger target is a local autonomous system that can find a useful test when the initial family of explanations fails.

## What can many measurements tell us about experience?

A collective receiver can contain information unavailable to its parts. A passive register, a controller that uses the record, and a controller that tests its own interpretation can be compared experimentally. If two accounts assign different experience to exactly the same allowed histories and interventions, this protocol cannot adjudicate between them. This includes assigning experience to every triad. Any connection to subjective experience needs a further premise and a discriminating prediction. Compare the separate [integration](../theorems/causal-pair.md) and [energy](../theorems/loaded-observer.md) controls.

## How could gravity enter?

For a line of proper length $L$, the product $L\ell_P$ has units of area. Assuming minimum spacing $\ell_P$ would instead give at most $1+\lfloor L/\ell_P\rfloor$ sites. Neither that spacing nor a finite number of locally distinguishable states follows here. For $n$ sites with $q$ states apiece, independent configurations number $q^n$. What an internal observer can distinguish may be much smaller.

A different question has a conditional bound. Give the U1 controller $m$ independent uniform world trits and one uniform bias trit. A single code accessible before the question, answering every response exactly, distinguishes all $3^{m+1}$ models. In a quantum implementation exact deterministic answers also require orthogonal supports for any pair separated by a question. Hence the information required is $(m+1)\log_2 3$ bits. If the **same** code satisfies [T107](../theorems/gravity-access.md)'s light-sheet entropy assumptions with branch deficit at most $\delta$ bits, then

$$
(m+1)\log_2 3 \le \frac{\Delta A}{4\ell_P^2\ln 2}+\delta.
$$

For four trits and zero deficit this would require $\Delta A\ge16\ln(3)\ell_P^2$. This is a substitution into a conditional capacity bound. Neither the 1D line nor experience supplies a light-sheet, gravitational equation, or entropy premise. A query-dependent sender needs only one answer trit after training and evades the common-code argument. The same inequality applies to a passive archive with the same access requirements. A gravity claim specific to observers has to go further.

## U3 · Which interventions can I trust?

**Active.** Remove the trusted reporting links. Three receivers on a path observe one common write. The middle one must infer it without access to the sender. A fault on one outgoing edge of the source may affect multiple reports. Identify the affected sets before counting faults.

1. Start with the smallest ambiguity. For additive trits let $D$ be all allowed drift vectors including zero. A write is identifiable exactly when $D-D$ contains no nonzero constant vector. Test the supports $\{1\}$, $\{2\}$, $\{3\}$ and $\{2,3\}$ when only one support can fail. The disjoint blocks $\{1\}$ and $\{2,3\}$ can already mimic a common change. Keep this counterexample when scaling.
2. Allow one local intervention that reroutes a calibration pulse before the private write. Charge its timing, stored baseline, reset and any new link. Does an active choice fix an ambiguity that every fixed passive readout leaves? Compare a fault that persists across both trials with one that moves. Demand either correct attribution or two physical explanations with the same transcript. Always abstaining fails on identifiable inputs.
3. Replace the schedule with a finite moving head as in [T99](../theorems/frontier-walk.md). Require the observer to choose its next test based on a discrepancy and commit to a previously unobserved consequence. Compare a fixed lookup controller of equal description length. For [R6i](Relational.md#r6i), hide the question until the common code is deposited and include hardware outside the code in the budget.

Keep the [clock and distance](Relational.md), [energy exchange](P09.md) and [gravity](../ROADMAP.md) questions open. A derivation of Einstein dynamics would require excluding alternative dynamics that support the same observations.

## U5 · What if I start with the wrong theory?

In [T110–T113](../theorems/law-discovery.md), each finite intervention eventually gets the right answer. Every actual single-site influence has a finite witness. Yet no deterministic point-query procedure can always stabilize even on the yes/no question of whether a finite range exists. The target is fixed throughout and can leave the observer's own logic untouched.

If the range is finite, the rule is learnable without its range or form being specified. The learner still chooses a way to extrapolate. If instead the observer grows a library of theories, the first exact theory wins eventually when one exists. Ranking a list by simplicity cannot guarantee that it contains the answer.

## U6 · Which part of the instrument is mine?

**U6a.** Hide which block of the world table feeds the raw gate. [T113](../theorems/law-discovery.md#u6a--hide-the-connection-to-the-world) shows that if the finished circuit computes NAND, its raw gate is either NAND or NOR. No external reading can separate those two possibilities when the world contains both. One mixed-input tap suffices. Even then, a swapped pair of symmetric pins or two duplicate blocks can remain indistinguishable.

**U6b.** This result defeats one proposed necessity. A single probe fixed before any experiment is already sufficient in the working case. When would the device actually have to choose a test based on what it saw?

1. Try two observable fault patterns, each leaving two possible internal mechanisms. Force the two pairs to disagree at disjoint sets of accessible settings. Require identical budgets and compare all fixed one-probe policies. Require the test to predict a previously unseen compound response.
2. Make the observer route a raw bit back to its memory and implement the selection from its own surviving operations. Pay for the switch and selector. Check whether a fixed compound probe with the same resources can defeat the proposed advantage.
3. Remove the staged schedule. Put the query generator, memory, clock, feedback and logic on a single autonomous line with specified local dynamics. Count prepared cells, blank space, head moves, state alphabet and resets. Compare the same budget with a passive archive. Keep the shared-fault control from U3.

The target is a test that becomes possible only through an action selected by the learner. Require a matched failure without it. No inference about experience follows from passing this test.
