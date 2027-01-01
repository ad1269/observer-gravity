# T104 · When is it worth using a contact to examine your own instrument?

**R6e.1 · [A107](../assumptions/).** Under the three-state prior below, after a successful [T100](self-model.md) installation, give the observer $n\ge4$ fresh contacts, two spare diagnostic charges and perfect comparators. Among all policies on the specified observations the maximum expected number of correctly routed second bits is

$$
                             n-\tfrac32.
$$

The first action must be a pilot. When it reports a change and at least four turns remain, the next action must be a self test. A policy exceeding the bound, or two different optimal first actions for these horizons, would falsify the claim. This is conditional on reaching the records. With a noisy comparator it can pay to start reading immediately.

## A distinction invisible to the intact instrument

Use the five ports of T100. Train with $B(u)=u$, $W(t)=t$ and keep a successful attachment at context $t=2$, offset $d=1$. An unobserved change can occur immediately afterward. The observer knows this opportunity and prior, with no notification of the event. Work modulo five.

| Hypothesis | Probability | Body $B$ | World $W$ | All intact matches | Required command with attachment |
|---|---:|---|---|---|---:|
| Unchanged | 1/2 | $u$ | $t$ | $u=t$ | 1 |
| Body slope changes | 1/4 | $2u$ | $t$ | $u=3t$ | 3 |
| World slope changes | 1/4 | $u$ | $3t$ | $u=3t$ | 0 |

Indeed $2^{-1}=3$. The changed cases agree on **every** intact equality query, even under adaptive selection, yet the correct repairs differ. A shared translation of origins preserves this obstruction. Two possible diagnostic contacts are a pilot at $u=t=1$, which tests for unchanged, and an internal comparison $B(2)+1=B(0)$, which tests for body drift. Each costs one opportunity. The self test requires a trusted differential reference. External pilots alone cannot disambiguate the two drifts.

**Counterexample to a stronger claim.** The mounted head already returns $(X,Y)$ on a fit and $(X,X)$ otherwise. Independent uniform fresh bits mean that unequal outputs **certify** a correct command. Even ordinary data gathering can update the observer's belief. Replacing a mistaken read by an announced failure or ignoring this evidence changes the decision problem.

A data action chooses one of the three candidate commands. The selected pair supplies a new $Y$ exactly on a fit. The payoff is the physical count of correctly routed second bits, scored by the experimenter. A correct routing counts even if $X=Y$. This count need not be known internally. It is neither a mutual information nor a count of subjective experiences. The observation is just the returned pair. Equal and unequal are sufficient for the posterior. Fresh data and comparator errors are independent of the hypothesis and the two-latch question selector.

## Why the bound is sharp

Let $(a,b,c)$ be unnormalized posterior weights in the row order above, $S=a+b+c$, and $L_n$ the minimum expected missed second bits multiplied by $S2^n$. Temporarily allow unlimited diagnostic charges. For one or more remaining contacts take the minimum of five action costs, with $L_0=0$.

* Reading the unchanged command costs $(b+c)2^n+L_{n-1}(a,2b,2c)$. On an unequal pair the hypothesis is known and future loss can vanish. On an equal pair its likelihood is half that of each alternative. Permute for the other two commands.
* A pilot costs $S2^n+2L_{n-1}(0,b,c)$. Its positive branch identifies the unchanged hypothesis. A self test costs $S2^n+2L_{n-1}(a,0,c)$.

Randomization cannot improve a minimum of conditional expected losses. For any fixed weights, each action's normalized expected loss cannot decrease with horizon. Truncating the last step yields a shorter policy with no larger loss. Equivalently $L_{n+1}\ge2L_n$ for every weight vector.

At horizon four the five initial losses in **ordinary expected misses**, in order of the three commands, pilot, self test, are

$$
                 (13/8,\;7/4,\;7/4,\;3/2,\;13/8).
$$

The unique best action costs $3/2$. A pilot followed by a self test only on the changed branch attains that loss at every horizon of at least four, since it identifies the correct command and uses on average $1+1/2$ contacts. This strategy uses at most two diagnostic charges, so the relaxed optimum is feasible under the actual budget. Conditional on a change with four turns left, either plausible data command incurs $9/8$ misses versus one for a self test. The same monotonicity argument extends strictness. At three turns the self test ties a data action on that branch.

## Exact finite controls

Let either calibration comparator independently flip with probability $e$. Data readouts retain the original T100 rule. The recursion now retains both diagnostic outcomes, decrements remaining spare charges on each test and updates by likelihoods without access to the hidden truth. The script uses integer weights and rational expectations. Ties favor data. Each row below compares the same prior, twelve contacts and initial battery, varying allowed operations.

| Policy menu | Clean | $e=0.1$ |
|---|---:|---:|
| Fixed replay of the old command | 6 | 6 |
| Data only, using pair evidence | 9.421875 | 9.421875 |
| Data and pilots | 10.265625 | 9.5315234375 |
| Data, pilots and self tests | 10.5 | 9.5466796875 |

The noisy optimum is $48879/5120$ with expected pilot count $69/64$ and self-test count $11/40$. For horizons 1 through 12 the first strictly preferred pilot moves from four contacts in the clean test to ten under this noise. This is a finite range comparison. Self-testing adds just $0.01515625$ expected successful reads over the pilot menu in the noisy twelve-contact run. An unconditional claim of large benefits fails.

**Unknown onset.** A second recursion starts from the old setting. Before each of six actions while unchanged, the apparatus stays unchanged with probability $3/4$ and either slope changes with probability $1/8$ each. Changes persist. This transition sends posterior weights to $(6a,8b+a,8c+a)$ before normalization. Without self tests the optimal yield is $959179/262144$ both with and without comparator noise. With self tests the clean yield is $966843/262144$. At 10% errors the gain vanishes. All first actions here are data. This control varies the actual change time, with the hazard law still supplied.

## Physical implementation and limits

The main trial compiles the reachable decision tree to a fixed transition table of 33 noiseless or 85 noisy decision states before counting the two question latches and original training. The table sees only the remaining budget and updated weights. A fresh symbol holds two candidate bit pairs and an independent error bit, frozen for inverse moves. The slope change is a fixed hidden sector selected by the installed phase in a time-independent rule. Only the comparator or data result can reach the record. [T99](frontier-walk.md) saves old and new states. A literal replay cannot follow the challenge below. Compiling the same evidence-dependent policy can, so these results do not require a particular symbolic representation of self.

For a data contact, selector $q$ picks a pair and the returned second bit $z(q)$ updates memory $m$ by $(q,m)\mapsto(m,z(q))$. A changed second bit can change a query two data contacts later. Diagnostic contacts preserve both latches. At fixed data symbols $z(q)=q$ this two-unit intervention kernel is SWAP, giving [T101](causal-pair.md)'s pair score of 2 ibits. For $z(q)=0$ cutting the selector-to-memory input changes no transition. The pair lacks strong connectivity. The result varies with the response table. These are stipulated classical intervention units at a data tick, excluding the scheduler, other registers, reset and environment. The full observer's IIT complex and any associated gravity remain undetermined.

**Charges and readout.** One charge has energy $\Delta>0$. A right turn transfers one charge each for control and sensing and one extra for a post-installation diagnostic. A left turn pays one for a blank record and one to copy it to a read port. With 15 setup contacts and 12 task contacts the head starts with $4(15+12)+2=110$ charges. Setup includes training and the first installation at the basic rate. Charges occupy local sink levels and return on inverse moves. The right sink is determined by the head's action, and the left by archive occupancy. The open prefix and archive in the compressed simulation suffice to reconstruct the total. Thus the charge Hamiltonian adds a constant $110\Delta$ on the valid path and the launch mean is $2J+110\Delta$. These are stipulated energy prices in a reversible model. Manufacturing the table, preparing the blank medium and a later experimenter's inspection remain external. No lower bound on dissipation follows.

The finite line has $k_{27}=1539$ steps to its final write and 1594 path states including the wall. At $Jt/\hbar=795$ direct diagonalization gives a complete archive probability about 0.317031, independent of data. Counting incomplete runs as zero multiplies each twelve-contact yield by that factor. The optimum concerns decisions under the contact budget, without solving the unscheduled capture problem.

**Checks.** Run **python3 check.py calibration_drift**. [Python](../simulations/calibration_drift.py) verifies pilot equivalence, all three commands, the exact policy values, selected reversible paths with charges and the feedback challenge. Only the propagation probability is floating point, tested against the interval $(0.31703,0.31704)$ without a certified error bound. [Lean](../formal-proofs/ObserverGravity/Drift.lean) checks port arithmetic, the unequal-pair criterion, charge accounting per test, short horizons, monotonicity and both noiseless all-horizon values for the displayed recursion. The reduction to this recursion, uniqueness comparison, noisy thresholds and physical realization remain outside Lean. Next vary the reliability of the observer's own differential reference while charging to check it against a second observer.
