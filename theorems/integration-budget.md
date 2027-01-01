# T105 · Fixed energy, growing system integration and growing structure

**R6f.1 · [A108](../assumptions/).** At a fixed binary intervention grain there is no size-independent upper bound from an operator-norm budget and update time alone. This holds separately for system integration and for the sum over distinctions and relations. The two witnesses have different wiring. Neither budgets the preparation of arbitrary intervention states, enforces a local Hamiltonian of bounded density or derives classical intervention units from quantum mechanics.

## What is bounded

Use the classical, conditionally independent update model of [Albantakis et al., IIT 4.0](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011465), Eqs. 14–23 and 45–59. Hold units, time step and background fixed. For $N\ge2$ binary units, partition the units into at least two parts, marking each as cutting inputs, outputs or both. Cut a cross-part link if its source cuts outputs or its target cuts inputs. Draw independent fair replacements at the receiving units. We count each severed directed pair once.

* $P=\varphi_s$ is the **raw** system loss at the minimum normalized partition. The raw loss is the smaller of the cause and effect losses. Divide by the number $m$ of potential severed directed links for comparison, with the largest raw loss winning a normalized tie.
* $\Phi$ sums the irreducibility of distinctions and relations in the selected complex. We assess exclusion among the specified physical units at this tick only. Selection over other possible grains remains open.

The known bound is $P\le N(N-1)$, see [Zaeemzadeh and Tononi, §2.1.1](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1012323). With $k_j$ severed inputs at target $j$, its original assignment has probability $2^{-k_j}$ under replacement. The cut likelihood of the intact output is at least $2^{-m}$ times the intact likelihood, by conditional independence. The same argument applies to the forward likelihood in the cause loss. The positive log ratio is at most $m$ bits and selectivity is at most one. The number of potential links is at most $N(N-1)$.

For a deliberately loose **structure** envelope, put $D=2^N-1$. At most one distinction per nonempty mechanism survives selection, with $\varphi_d\le N^2$ by Theorem 1 of the same paper. At most one relation per nonempty subset of distinctions, including self relations, contributes. The overlap size cannot exceed any constituent's union of cause and effect purviews, so its contribution cannot exceed the smallest constituent score. Hence

$$
 \Phi \le F(N)=N^2\left(D+2^D-1\right).
$$

This is a counting ceiling. Joint attainability is not assumed. Tighter structural bounds in the cited work depend on further constraints. A one-unit candidate needs separate treatment for system integration because there is no cross-part cut.

## A reversible saturator

Fix the all-zero and all-one words. Complement every other word. This is an involution $U$. At zero the unique predecessor and successor are zero, with unit selectivity. Each target retains its own zero. Any nonzero assignment on its severed inputs therefore makes its output one. Exactly one replacement assignment succeeds across all targets, giving likelihood $2^{-m}$ on both sides. Every normalized loss is 1. The two-way singleton partition severs all potential links, so $P=N(N-1)$.

Interpreting $U$ as a permutation matrix, use the time-independent generator

$$
 H=\frac{\pi\hbar}{2\tau}(I-U).
$$

On the $+1,-1$ eigenspaces the energies are $0,\pi\hbar/\tau$, respectively. Thus $\exp(-i H\tau/\hbar)=U$, $\|H\|=\pi\hbar/\tau$ independent of $N$, and the actual all-zero state has zero energy. Even over all basis preparations the mean is at most $\pi\hbar/(2\tau)$. At twice the tick the evolution is identity and the joint system score vanishes. This example permits an arbitrarily large state space and nonlocal interactions. An apparatus realizing the interventions could cost far more. This does not contradict any gravitational entropy law.

## A long line with a small system score

On an open line first swap disjoint adjacent pairs $(1,2),(3,4),\ldots$, then $(2,3),(4,5),\ldots$. Following a bit gives one cycle visiting odd labels in increasing order and even labels in decreasing order, then returning to 1. No bit moves more than two sites per tick. This is a two-layer local circuit with supplied timing. It is separate from the autonomous archive of [T99](frontier-walk.md).

**Claim.** At any word, the directed COPY cycle has $P=2$ for every $N\ge2$. If $r$ actual wires are cut, both selected transition likelihoods fall from 1 to $2^{-r}$. A counterexample would be a partition with winning normalized loss and raw value other than 2. Minimizing raw loss alone would give 1.

Write $b=\lfloor N^2/4\rfloor$. Two balanced contiguous pieces in cycle order, cut both ways, give $r=2$, $m=2b$. Any winner must satisfy $rb\le m$, and on equality must have $r\ge2$.

Collapse maximal circular runs of identical part labels. Each transition between runs is either cut or goes from an input-only part to an output-only part. Two such uncut changes cannot be consecutive. Thus $h$ uncut changes satisfy $h\le r$, there are $r+h$ runs, and $r\ge1$.

* If $r=1$, there must be two runs. Only one direction is severed, so $m\le b$. A normalized tie loses to raw value 2.
* If $r\ge4$, then $m\le N(N-1)<4b$.
* For $r=3$ and $N\ge4$ we show $m\le 7N^2/10<3b$. Of the $N^2$ ordered pairs, the within-run squares are excluded. In addition, every pair from the $h$ input-only source runs of uncut changes to the $h$ output-only destination runs is excluded. These two sets are disjoint. Call their total sizes $U,V$. The excluded count is at least the sum of squared run sizes plus $UV$.
  * For $h=0$ the three squares sum to at least $N^2/3$.
  * For $h=1$ with run sizes $a,b',c,d$ and the first two forming the uncut change, $a^2+b'^2+ab'+c^2+d^2\ge 3N^2/10$ by weighted Cauchy–Schwarz.
  * For $h\ge2$ the paired runs contribute at least $(U^2+V^2)/h+UV\ge(U+V)^2/h$. The $3-h$ remaining runs bring the total to at least $N^2/3$ by Cauchy–Schwarz.

For $N=3$ the three singleton orientations input, output, both in cyclic order yield $r=2,m=5$, beating $r=3,m\le6$ and $r=1,m\le2$. For $N=2$ this is [T101](causal-pair.md).

## Calculating the structure

The full cycle wins exclusion at this grain. Every proper subset decomposes into directed paths with exterior inputs fixed, and no singleton has self influence. Each single unit specifies its predecessor as cause and its successor as effect, both with its present bit. Cutting the one wire changes probability 1 to $1/2$, giving $\varphi_d=1$. Adding unconstrained units to a purview dilutes selectivity or permits a zero-loss split. Every mechanism with multiple units partitions into independent wires by grouping each unit with its copied purview site if present. Leftover unconstrained purview sites can be assigned arbitrarily. This disintegrating partition leaves its repertoire unchanged. All singleton specifications agree with the unique system past and future.

For $N\ge3$ the two purview sites of each distinction are different, precluding self relations. Each site occurs once as a cause and once as an effect. When the specified values match, it contributes $1/2$ to the pair relation by the per-unit irreducibility rule. For four sites the same pair can overlap twice. Contributions still add, and there are no higher overlaps. Thus for a uniform word,

$$
 P=2,\qquad \Phi=N+N/2=3N/2.
$$

For $N=2$ each of the two distinctions instead has a unit self relation, yielding $\Phi=4$. For $N=8$, repeat 0011 in cycle order. No cause and effect match at a shared site and $\Phi=8$, versus 12 for the uniform word, with identical $P$. Compare the noisy six-cycle of [IIT 4.0, Fig. 6C](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011465#pcbi-1011465-g006).

There is also a **bounded-norm** implementation of the same permutation. Write it as $\sum_j e^{-i\theta_j}\Pi_j$ with $0\le\theta_j<2\pi$. Take $H=(\hbar/\tau)\sum_j\theta_j\Pi_j$. Its norm is below $2\pi\hbar/\tau$ for every size. This logarithm need not be spatially local. Conversely the two local SWAP layers can cost energy growing with $N$. The constructions do not establish both properties simultaneously. [T106](integration-geometry.md) uses locality, and [T107](gravity-access.md) adds an independent physical information budget.

## Checks

Run **python3 check.py integration_budget**. [Python](../simulations/integration_budget.py) evaluates replacement likelihoods at zero and all directional partition descriptions for sizes 2–7, respectively 9, 54, 306, 1,863, 12,348 and 88,560, including equivalent masks. At size seven the winning raw loss and normalizer are $(42,42)$ and $(2,28)$. It checks the orbit, range and wire-overlap formula through size 128. This specializes to the two permutations and assumes the distinction reduction above.

[Lean](../formal-proofs/ObserverGravity/IntegrationBudget.lean) proves the involution and unique successful replacement, two run inequalities, the winning value conditional on run counts, and integer structure accounting. The partition reduction, causal interpretation, exclusion, spectral implementation and full IIT theory remain outside Lean. Next require a common local energy budget for generating the tick and preparing its intervention alphabet.
