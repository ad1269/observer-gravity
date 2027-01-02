# T109 · How many receivers can tell a shared change from a local error?

**U2 · [A112](../assumptions/) · Exact.** One wrong instrument can imitate a change in the world in [T108](three-readings.md). Suppose the same change reaches several receivers on a line. None is individually trusted. What must be trusted collectively?

With $n>0$ sites, a nontrivial group $G$ and at most $t$ changed calibrations, both of the following tasks are solvable for all inputs **if and only if** $n>2t$.

1. Recover a common write $a$ from reports $r_i=a x_i$, where $x_i$ is local drift from an agreed baseline and at most $t$ of the $x_i$ differ from the identity.
2. Recover all local drifts using only the $n-1$ comparisons $x_i^{-1}x_{i+1}$.

The second task alone cannot reveal $a$. A common left multiplication disappears from every comparison. Retain at least one report in addition to the relative data to recover the write. Products are ordered. No commutativity, topology or action on physical space is required.

## Smallest counterexample

Use bits with XOR. Two reports $(0,1)$ admit both explanations.

| Common write | Drifts | Reports |
|---|---|---|
| 0 | 0, 1 | 0, 1 |
| 1 | 1, 0 | 0, 1 |

More comparison of the same pair cannot decide. With three reports and at most one drift, the majority recovers the write. For relative readings only, the two edge discrepancies 00, 10, 11 and 01 locate respectively no drift, left, middle and right drift. If two sites can drift, 11 also fits both ends drifting. This is bounded sensor error with faithful edge reports. It is a different problem from consensus with participants who can send conflicting messages.

## Why the threshold is sharp for every group

Form the ordered prefix products of the edges, including the empty product. They are $x_0^{-1}x_i$. Thus equal edge records are equivalent to multiplication by one common element on the left. If $n>2t$, two admissible patterns share an unchanged site. At that site the multiplier must be identity. Constructively, the strict majority prefix value is $x_0^{-1}$. Multiply each prefix on the left by its inverse. For the first task the majority report is $a$.

Conversely let $0<n\le2t$ and choose $h\ne 1$. Put $h$ on the first $\min(t,n)$ sites and identity on the rest. Multiply everything on the left by $h^{-1}$. The second pattern has identity on the prefix and $h^{-1}$ on the suffix. Both obey the budget and their edges coincide. The first pattern with identity write and the second with write $h$ also give identical reports. A decoder succeeding on both would refute the lower bound.

The equivalence is useful beyond this example. An ambiguity of the path record yields a pair of indistinguishable writes by absorbing the common shift. Conversely, equal report arrays imply equal relative readings. Once drifts are fixed, cancellation at one site recovers the write. [Lean](../formal-proofs/ObserverGravity/PathCalibration.lean) proves both implications and thresholds for every nontrivial group.

## Which capability appears when?

| Receivers | Arbitrary changed sites tolerated | Additional fact |
|---:|---:|---|
| 1 | 0 | A stable receiver can see a change with a baseline. |
| 2 | 0 | A disagreement can expose a fault without locating it. |
| 3 | 1 | One drift can be located without a privileged receiver. |
| 4 | 1 | One known erasure and one hidden drift can coexist if the three reports reach the decoder. |
| 5 | 2 | Two hidden drifts can be corrected. |
| $n$ | $\lfloor(n-1)/2\rfloor$ | With $e$ known missing reports, replace $n$ by $n-e$ for the first task. |

For a finite group of size $q$ there are $q^n$ unconstrained arrays and $q^{n-1}$ relative records, each hiding exactly $q$ alternatives. At budget $t$ there are $\sum_{k=0}^{\min(n,t)}\binom nk(q-1)^k$ admissible arrays. A **common** code that later answers every site query exactly must separate all of them whenever identification is possible. The proof is by choosing a differing site after encoding. The number of latent labels, the information available and the causal ability to collect it are different resources.

The result holds for a two-element group and for nonabelian groups. It selects neither SU(2) nor a spatial dimension. Three receivers here and three ports within one receiver in T108 count different objects. Building three disjoint three-port instruments would use nine ports. The common write must reach them all before readout. A global disturbance identical to a write defeats any number of receivers. The strict majority assumption supplies the missing reference.

## Resources and checks

With finite $G$ and ready local values, simultaneous nearest-neighbor exchanges yield the edge list in one link tick with one group symbol along each edge. A simple serial decoder can walk left to right keeping a running prefix and storing $n$ group symbols, then select the majority and correct the stored values. Gathering all edge records at one end by pipelining takes at most $n-1$ additional link ticks with one record per tick per link and local buffers. Add baseline acquisition, propagation of the write, local operations and any output redistribution separately. The proof of uniqueness alone does not pay for these operations or provide decidable equality over an arbitrary infinite group.

Deleting edge $i$ splits the line into sizes $i,n-i$. Both components must have size greater than $2t$ for the relative task. Apply the theorem separately, or spend the full drift budget in the smaller component. This extension and the finite counts are arguments outside Lean.

Run `python3 check.py path_calibration` for the [exhaustive check](../simulations/path_calibration.py) on $S_2$ for $n=1$ through 9 and $S_3$ through 5. It checks 10,352 arrays, all budgets from zero through $n$, every single edge deletion, 777 strict identity-majority decodings with every possible write and complementary witnesses. Compare [Singer (2011)](https://arxiv.org/abs/0905.3174) on synchronization from angular offsets. The common-write part is ordinary repetition coding.

Next put the same fault on the link carrying several reports. Count independent paths to the decoder instead of assuming independent physical failure domains.
