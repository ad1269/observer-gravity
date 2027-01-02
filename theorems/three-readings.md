# T108 · What can an observer learn from the inside?

**U1 · [A111](../assumptions/) · Exact finite model.** Suppose my instrument gives a surprising reading. Did the world change, is the instrument wrong, or am I watching a recording? Each question requires a different experiment. Here the instrument can test an assumption about itself, reject a rule for the world, and use its revised forecast to control the next reading. The model begins with an available record. It assigns no experience to the instrument.

## One history and a choice

Fix a deterministic controller, its initial state, a deterministic environment and a finite horizon. There is a tape with one output per step, ignoring every action, that reproduces the full action and observation history and the final controller state. Record the original outputs and use induction. This works for adaptive policies. The tape can depend on the policy, initial state and horizon. A different policy may require a different tape.

Reverse the quantifiers. Fix the tape first, then allow the observer to choose between two actions with different predicted outputs. At least one choice exposes the tape. This tests independence from the choice. A responsive emulator that gives the same answers and stays in corresponding states after each action survives **every** finite adaptive test. The Lean proof allows different hidden state spaces. Neither result decides where the responder is, whether it has experience, or whether the observer has a body of the kind it imagines.

## A line with three readouts

The middle site is an instrument. Its left neighbor returns a background sample. Its right neighbor responds to a setting $u$ with an unknown stable table $W(u)$. The instrument has a hidden additive bias $s$ whose sign it can reverse with a switch $v$. All quantities are trits, with arithmetic modulo three, and $v$ is $+1$ or $-1$.

One shot issues $u$ to the right and sets $v$ locally. On return, the three ports expose only

$$
 (L,M,R)=(a,\ a+d+vs,\ a+2d+W(u)).
$$

The offset $a$ and slope $d$ may change arbitrarily from shot to shot. A line implementation preloads the three local backgrounds $(a,a+d,a+2d)$ for each shot. The right port adds its response locally. The middle port adds the signed bias. The controller can read the outputs but cannot read the hidden registers or background tapes directly. One outward and one return communication tick suffice per shot, allowing local arithmetic at the tick boundaries. No direct end-to-end link is used.

**Prediction.** For every one of the $3^4=81$ choices of $(s,W)$ and every sequence of backgrounds, the same four-shot controller must answer any later question $(u,v)$ and hit any trit target with one committed offset. A single miss refutes sufficiency. Conversely, no three-shot policy or policy restricted to two ports per shot can guarantee that task under A111. A smaller exact construction in this class refutes minimality.

**Why three readings?** The sum $q=L+M+R=W(u)+vs$ cancels both nuisance parameters. For each fixed $s,W,u,v$, any pair of ports takes every ordered pair of values exactly once as $(a,d)$ ranges over its nine choices. Two equations at distinct positions determine the two background parameters. Thus every pair transcript remains possible under every model, even with adaptive choice of ports and controls. With fresh independent uniform backgrounds it also has identical probability. A repeated read is of the same sample. Access to a third port before the background changes violates the restriction.

This is a property of the supplied drift and masking law. Reuse one background across shots and middle and right differences recover $s$ and all $W(u)-W(0)$. With known background the right port alone reads the world. Three means three simultaneous samples here, not three minds. The uniform case is an additive threshold sharing construction, related to [Shamir (1979)](https://dspace.mit.edu/entities/publication/91c51bfc-5678-409c-80c5-44ce8fcdbadf).

## Discover, test, correct

Even **all three** ports at positive polarity leave a calibration ambiguity. Change $s$ to $s+1$, every $W(u)$ to $W(u)-1$, and every slope $d$ to $d-1$. Each raw reading is unchanged. The missing information comes from doing something different to the instrument.

| Shot | Setting | Forecast made before receipt | Update from the sum |
|---|---|---|---|
| 1 | $(0,+)$ | No evidence yet | Take $p$ as a provisional constant world and guess zero bias. |
| 2 | $(0,-)$ | Same $p$ | Read $n$. Since $-2=1$ modulo three, the error $n-p$ is exactly $s$. Set $x=p-s$. |
| 3 | $(1,+)$ | $x+s$ | Subtract $s$ from the new sum to get $y=W(1)$. Fit the line through $x,y$. |
| 4 | $(2,-)$ | $2y-x-s$ | The error is $W(2)-2y+x$. Add it to the provisional third entry, retaining an arbitrary table if the line failed. |

For example take $s=1$ and $W=(2,1,1)$. The sums are $0,1,2,0$. The second shot rejects zero bias. The fourth rejects the line, which predicted a sum of 2. At the untried setting $(2,+)$ the corrected forecast is 2. To target zero the controller must commit to adding 1 before the return. Keeping the fitted line would give the wrong command.

A fifth shot asks for arbitrary $(u,v)$ and target $t$ after training. Latch $k=t-\hat W(u)-v\hat s$ before the fresh shot, and add it to the readout. The corrected sum is $t$ even at the two unused combinations $(1,-)$ and $(2,+)$. All three world inputs have by now been sampled. The test transfers across combinations, not beyond the table's domain. A lookup controller with identical behavior passes too.

## What is minimal?

* **Shots.** For fixed controls and a fixed sum, the nine backgrounds yield all nine triples with that sum. In particular $(0,0,q)$ is possible for every compatible model. Restrict an exact policy to those adversarial returns. Each shot branches at most three ways. Three shots give at most 27 leaves, while 81 distinguishable response functions are required. At four shots the table above attains the bound. This counts shots at fixed input and sign per shot. A controller that can resample under the same background has a different interface. Under uniform backgrounds one can instead use that the other two trits are independent of the rig given the sum.
* **Retained model.** If two codes coincide, every delayed answer coincides. The four training responses recover the rig, so all 81 codes must be different. Four trits suffice, or seven binary cells with ideal packing. If the question is known before compression, just the answer trit suffices. The query time changes the resource.
* **Scaling.** With $m\ge1$ independent trit entries the same argument gives $3^{m+1}$ codes and $m+1$ shots. Reverse once at the first entry and read the remaining entries once each. The three-setting version lets the controller make and test a straight-line forecast. With one setting it can still test the bias. No universal minimum number of particles follows.
* **Cost outside the code.** The training program has four phases and a ready state. It takes eight communication ticks plus two for transfer. Five shots require ten freely chosen background trits expanded into fifteen local tape entries in this realization. A setting trit, a sign bit, a target and an offset trit, ports, working arithmetic, preparation, timing, hidden bias and source table are separate resources. Old states can be overwritten. There is no reversible reset, energy or Hamiltonian bound here. A known switch law, fixed wiring, synchronized access, a supplied model family and a prepared controller are substantial inputs. Count their description and preparation before comparing entire universes.

## Shared reality as a testable claim

Put two instruments on a line with the same source between them. Each has its own outer background port, local bias and private background sequence. The source can return a separate masked reply to each side. Equal recovered tables tell the observers that their source responses agree. Two isolated copies of that table pass the same comparison.

Add a physical register at the source, initially zero. After training, A chooses a private trit $j$ and writes it to this register. B fixes a question before seeing the write. On the next read the source adds the register to its usual response. Subtracting B's **pre-write** forecast recovers $j$ for every bias, table and background. This requires one extra hop from A to the source followed by B's read, with no other path from the choice to B. The source remains changed until reset. The roles can be exchanged on a fresh preparation.

If B instead reads an isolated copy, with all its side information independent of the uniform write, its success is exactly $1/3$. Condition on that information and only one of the three equally likely writes matches its answer. The contrast tests causal access. A hidden relay or a simulator implementing the same coupling also passes. Correlated choice, advance leakage, simultaneous bias drift and an unreliable write invalidate the inference.

A separate single-instrument control commits a **source** value before a fresh uniform setting at fixed polarity. The best fixed value passes with probability $\max_w |\{u:W(u)=w\}|/3$. For constant worlds it always passes. For the other 72 rigs a challenge can reveal the recording. This is a different experiment from communicating a fresh write.

## Break the instrument

Suppose the switch is stuck at positive polarity, unbeknownst to the learner. It infers zero bias and the shifted world $W+s$. **Every available prediction still succeeds.** On 54 of 81 rigs both the world and self explanations are wrong. If the instrument is permitted to question the switch, these explanations should remain in the same observational equivalence class. The correct output is ambiguity, even after infinitely many repeats. The raw triples match a working unbiased instrument by adjusting the background slope from $d$ to $d+s$.

There is a smaller task the observer can still solve. Repeat one setting before and after the sender writes. The unknown fixed instrument response $b$ cancels along with the original world value $w$:

$$
             (w+j+b)-(w+b)=j.
$$

Two shots, one retained trit and no working switch suffice. One post-write shot with no baseline cannot distinguish $w+j$ from $(w+j-k)+k$ for any other write $k$. Some memory of the first sum is essential. At least three memory states are needed because the same final sum can follow any of three initial sums with different writes. This is an exact minimum for the stated uncalibrated task.

Now let the effective instrument bias change between shots. The entire post-write triple for a source shift $j$ can be copied with **no write**, bias $b+j$ and slope $d-j$. This leaves the first shot untouched. One receiver cannot assign the change to a cause. [T109](path-calibration.md) asks how many receivers restore that ability given a bound on drift.

## Evidence and limits

[InsideView.lean](../formal-proofs/ObserverGravity/InsideView.lean) proves finite replay, the two-choice contradiction and invariance under a matching step relation. [ThreeReadings.lean](../formal-proofs/ObserverGravity/ThreeReadings.lean) proves cancellation, pair compatibility, the positive-polarity twin, both prediction errors, exact decoding, transfer, code separation, table comparison, write recovery and the fixed-answer count, stable differencing, single-shot ambiguity and the raw drift twin. The counting lower bound, independence assumptions, physical layout, controller implementation and scaling argument are external.

Run `python3 check.py three_readings` for the [integer checks](../simulations/three_readings.py). The program merges identical controller states after exhausting all nine masks at each step. It checks all 81 rigs, 13,122 transfers, 6,561 pairs of instruments and 13,122 write trials. A false zero-bias assumption fails on 54 rigs, the line fails on 54 and both fail on 36. These are counts, with no prior on actual instruments.

The four-trit code can be used for the delayed readout question in [T107](gravity-access.md). The port model supplies no entropy or gravity law. The broken-switch control checks every rig. The two-shot control checks all 2,187 combinations of two backgrounds, response, bias and write. Next allow a shared fault in the readout path.
