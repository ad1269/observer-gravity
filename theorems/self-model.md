# T100 · What must a sensor learn about itself to change its reach?

**[A103](../assumptions/) · Stages V–IX.** An observer that knows every external response of its intact instrument can still be missing exactly two bits about the effect of a proposed modification. Here it obtains those bits by comparing two parts of its own instrument. This lets it distinguish previously identical data and use the distinction to select the next experiment. The result concerns an operational model of one component of the observer. Subjective experience is not measured.

## Task and falsifier

On the [T99](frontier-walk.md) line, let a head carry a five-position actuator. Two hidden affine permutations over the field of five elements specify the observer and environment,

$$
 B(u)=au+b,\qquad W(t)=mt+c,\qquad a,m\ne 0.
$$

The command is $u$, the public context is $t$, and the proposed attachment offsets the actuator by $d$ physical notches. An intact pilot answers just the equality $B(u)=W(t)$. The attachment fits if $B(u)+d=W(t)$. The observer must commit to one command before seeing a fresh sample, with no retry. The actual Hamiltonian has inverse transitions. No fit feedback is available before commitment. The hypothesis class, arithmetic, calibration contacts, offsets, spare sensor and finite control logic are supplied. The four latent parameters are unavailable to the planning circuit.

**Prediction.** One fixed controller must forecast the entire fit table before sampling, on every one of the 400 rigs and every $(t,d)$. Failure on one rig falsifies this within the specified class. Compare a policy with unlimited intact pilots and no internal calibration, even if it uses randomness. Both have the same one-shot constraint and no access to the raw actuator, spare channel or world parameters.

## Learning and transfer

| Stage | Operation | Record |
|---|---|---|
| V · Model the environment | Scan five commands at each of two contexts, 0 and 1 | Successful $x,y$ predict the intact command $r(t)=x+t(y-x)$ |
| VI · Include the observer | Compare $B(s)+1$ to $B(0)$ for the four nonzero settings | The unique match gives $s=-a^{-1}$ |
| VII · Predict an intervention | For a previously unknown mount $(t,d)$, forecast success or failure of each possible command | Exactly one success at $u=r(t)+sd$ |
| VIII · Change the hardware configuration | Latch that setting in the travelling head before any test data arrive | The setting controls the second port at later turns |
| IX · Use a new distinction | Choose between two fresh pairs at the next contact using the second output | Vary its source bit while fixing the entire training history |

The controller has a bounded phase counter. Its first fourteen sites are identical calibration opportunities. The first ten compare to external standards and the other four use a local differential reference. The next site supplies the mount specification. These are local finite tables inside the reversible T99 turn rule, with the old state saved. The hidden body register travels unchanged, or equivalently selects a sector of one block-diagonal Hamiltonian. The environment supplies a consistent generator $W$ at the relevant contacts. The archived controller transitions include the comparator results, predictions and sensed outputs, without the latent parameters. The table implements a controlled coupling to a pre-existing channel. No new microscopic law or unlimited sensor capacity is created.

**Why it works.** Affinity implies $B(r(t))=W(t)$ from the two matches. Since $as=-1$,

$$
 B(r(t)+sd)+d=W(t)+asd+d=W(t).
$$

Injectivity makes the forecast unique. Any wrong self estimate fails for every nonzero offset. In the example $B(u)=2u+1$, $W(t)=3t+4$, the pilots give $(x,y)=(4,3)$, and $s=2$. At $(t,d)=(3,2)$ the intact command is 1. Installing the attachment requires command 0. Both give the required position 3 in their respective modes.

## Why all passive evidence can be insufficient

With no attachment, every possible external pilot is a test of $u=r(t)$. Fix this affine permutation. For **each** of twenty choices of $B$, the unique compatible world is $W=B\circ r$. The same intact observations correspond to four equally frequent values of $s$ under the uniform rig prior. The four required commands after any nonzero shift are distinct. Even a randomized policy on the intact transcript has success at most $1/4$ averaged over this fiber. The uniform guess over these four commands also attains the minimax value. The prior matters for a Bayesian claim. At $d=0$ no self test is needed.

Even the complete intact table leaves this gap. The missing information is the response to a physical change in a frame that the intact table never compares. An external calibrated ruler conveying the same information would work too.

**Memory cost.** For a controller that has finished training before the task is given, with no further access to training or body data, the nine held-out questions already require 80 distinguishable classical policy states for perfect answers. Differences across $d=2,3$ recover $s$. Differences across $t=2,3$ recover $y-x$, and substitution recovers $x$. Conversely $(x,y,s)$ suffices. This costs seven binary memory cells with optimal encoding, excluding the program, action latch, phase and archive. Twenty intact maps require five. A common shift of both physical origins remains unidentifiable and irrelevant.

**Representation control.** A compiled table on the same calibration transcript produces identical commands. Thus the information about self response is necessary for this transfer test, while the internal use of explicit symbols for a self is not identifiable from success. A smaller training alphabet or a change of the apparatus can break the argument. For example, the identity and the nonlinear world permutation interchanging 2 and 3 agree on both training contexts and disagree at 2 even with the same body.

## New observable and causal control

A fresh site offers two pairs of independent classical bits. The current question selects one pair $(X,Y)$. Before successful assembly the port returns $(X,X)$, afterward $(X,Y)$. This port law is an engineering input. Its second coupling can be implemented by a fit-controlled selection, with recording by XOR into a blank. The second output is the next question. A change of $Y$ now changes which pair the head reads. For a fair independent pair, accessible information at a completed read grows from one to two bits. Across $n$ fresh contacts every newly sensed $Y$ can matter, although the deployed hardware menu stays finite. The refinement is local to the same chosen pair. Later queries can diverge, so the new transcript need not contain every answer the old policy would have obtained.

In the explicit control, the first pair changes from 00 to 01. At the next site the two choices yield 00 and 11. The intact learner changes its second answer from 00 to 11. Corrupting $s$ at installation makes the **entire** archives of the two challenges agree. Successful deployment and the new distinction are different tests.

Run **python3 check.py self_model**. [The script](../simulations/self_model.py) enumerates 10,000 five-command forecasts. On the 3,600 held-out tasks ($t,d$ each in 2,3,4), learned, fixed-$s$ and deliberately wrong estimates succeed 3,600, 900 and zero times. These are exact table counts conditional on reaching the decision. For a single late inspection of 17 records on the infinite unloaded line, $k_{17}=629$ and $P_{17}(2k_{17})\simeq0.993231$ in T99 units. A missing prefix is a failure. Timed inspection, calibration resource and blank tape remain inputs. [T102](edge-scan.md) uses the acquired channel for geometry and [T103](loaded-observer.md) puts an energy-sensitive field back on the walk.

[Lean](../formal-proofs/ObserverGravity/SelfModel.lean) checks the finite steering equations including recovery from equality tests, matched passive observations, a single-winner obstruction, and the two-output distinction. The prior, counting, physical controller compilation and propagation argument remain external. Compare [Bongard, Zykov and Lipson (2006)](https://pubmed.ncbi.nlm.nih.gov/17110570/) on learning robot body models. The present controller starts with the correct model class. Test next whether it detects a drifting body independently of a drifting world.
