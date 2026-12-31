# T71 · Two clocks, one bit and the distance between cuts

**R3i under [A74](../assumptions/).** Can two nested clocks force a unique separation when a travelling excitation can wait inside one cell? No, even with perfect transfer, a charged calibration pulse and all-time data at both cuts. One extra operation changes the answer. Mark each actual inter-cell hop with a static random switch, using the same switch in both directions. A single travelling bit read over repeated arrivals recovers tree distance without observing a trajectory. Below we derive its sample cost and extend the method to cycles at the price of disturbing the original transport.

The primitive here is the distinction between a contact and an internal transition. We **supply** that distinction, the interaction graph and its physically addressable edges. The receiver does not get a map. Distance means number of contacts. No light cone, spatial dimension or gravitational redshift is inferred.

## 1 · Two different laboratories with identical timing

In units $\hbar=1$ use a one-particle chain of $M+1$ states $j=0,\ldots,M$. As in [T68](flux-reader.md), set

$$
H=\sum_{j=0}^{M-1}\frac{J}{M}\sqrt{(j+1)(M-j)}
\bigl(|j+1\rangle\langle j|+\mathrm{h.c.}\bigr),\qquad
T=\frac{\pi M}{2J}.
$$

This is $2JS_x/M$ in spin $M/2$. Its norm is $J$. The carrier starts at 0, arrives at $M$ with certainty at $T$, and has binomial position probabilities with parameter $\sin^2(Jt/M)$. Use a fixed positive carrier gap greater than $J$ plus the maximum clock perturbation, suppressed as a constant in this sector. Free preparation at a single site has zero mean hopping energy and variance $J^2/M$. No external pulse drives the transfer. The prepared launch and chosen terminal readout time are inputs.

At $M=10$ give the eleven states either of these cell labels in order

$$
(0,1,2,3,4,5,6,7,8,9,10),\qquad
(0,1,2,3,3,3,3,3,4,5,6).
$$

The second wire has five internal levels in one cell. They produce a reversible delay. Use cuts just before states 1 and 9 and a pocket at 10 for detection. Between the receiving sides of these cuts lie respectively eight or four bonds. The two matrices, cut contacts and all three region projections coincide under the identification by $j$. Consequently all histories built from those operations and free evolution coincide, including any additional apparatus acting through them. This is an exact equivalence of restricted experiments. Access to arbitrary interior degrees of freedom or a census of cells would change it.

**Charge control.** For a neutral carrier give the state a positive gap and zero electric charge. For a unit charge place a fixed opposite charge at the source. Orient each line edge towards the source. Let $E_e$ equal $q$ on the path to the carrier and zero elsewhere for $q=0,1$. This solves outgoing Gauss law. A charged outward hop sets the local link from 0 to 1 and lowers a local two-state reserve from 1 to 0. The reverse hop is its adjoint. Internal transitions and neutral hops leave both untouched. These partial hopping operators preserve the constraint. On this invariant tree sector the energy $u\sum_e(E_e^2+n_e)$ equals $u$ times the number of edges at all times, with $n_e$ the reserve level. A longer wire uses more stored energy. Idle reserves in the short wire can equalize initial budgets. On deleting the reserves one introduces a linear potential and loses the timing equivalence in general.

This is a finite electric model without magnetic loops. The charged carrier leaves a string costing $u$ per crossed edge, paid locally. Cut flux records the side in the charged trial and vanishes identically in the neutral trial. Repeated preparations must restore the reserves. An apparatus can read both exposed links and the nearby reserves, but no other links in this comparison. Operations must preserve the identified invariant subspaces. A known field cost cannot be added to the imported energy while dropping these batteries.

## 2 · What the clocks actually measure

Carry a spin initialized in $|+\rangle$. In the region from state $c$ through $M-1$ let it precess via $g\Pi_c\otimes\operatorname{diag}(-1,1)/2$, where $\Pi_c$ projects onto that region. The interaction is off at launch and arrival. All couplings are static and local to the occupied cell. Use fresh runs for $c=1,9$ or directly use $\Pi_1-\Pi_9$ to time just the annulus. Clock resolution comes from repeated final measurements. The clock itself has only two states.

Measure minus Pauli $Y$ at the terminal site, scoring zero on failure to arrive. Write its mean as $S(g)$. For any projector $\Pi$ in the construction,

$$
\tau=\int_0^T\langle0|e^{iHt}\Pi e^{-iHt}|0\rangle\,dt,\qquad
|S(g)-g\tau|\le |gT|^3/6,\qquad
P_{\rm miss}\le (gT/2)^2.
$$

Indeed $S=-\mathrm{Im}(A_-^* A_+)$ with terminal amplitudes $A_\pm$ at perturbations $\pm g\Pi/2$. At $g=0$, perfect arrival changes the first Duhamel insertion into the ordinary occupation integral. The signal is odd under arm exchange. The $k$th derivative of either amplitude is bounded by $(T/2)^k$ by ordered integration, so the third derivative of their product is bounded by $T^3$. The miss bound follows by comparing each arm's vector to perfect transfer. The clock measures residence time. It does not establish sharp first crossings in a quantum superposition.

Integrating the binomial law gives each state weight $T{2j\choose j}{2(M-j)\choose M-j}/4^M$. At $J=1$ both wires give $\tau_1=10.17257$, $\tau_9=1.45668$ and interval $8.71589$. At $gT=.02$ the direct annulus clock gives $S/g=8.71570$ with arrival probability $.99999876$. Halving $J$ doubles the unperturbed times with no distance change. Smaller $g$ reduces bias but the standard error of $S/g$ is bounded by $1/(|g|\sqrt n)$ for $n$ independent trials. This bound assumes a calibrated clock strength and readout at $T$. A readout offset $\delta t$ can change the raw mean by up to $2(J+|g|/2)|\delta t|$ by the commutator bound after removing constants.

## 3 · Recovering contact distance without a resolved time

On a tree arm each edge independently with probability $p$ before launch. Its local switch remains fixed over the trial. Each hop on an armed edge flips the same travelling degenerate bit in **both** directions. Internal transitions leave it alone. For nested cuts on a line arm only the intervening bonds. Use a ready bit 0 and ignore the switch settings after preparation. In this experiment the observer receives the bit conditional on arrival.

For fixed switches define $f(v)$ as the XOR along the unique path from the launch vertex to $v$. Conjugate the entire unmarked Hamiltonian, tensored with bit identity, by the block unitary that applies $X^{f(v)}$ at vertex $v$. This gives exactly the marked hopping and unchanged internal terms. Thus conditional on being at $v$ the bit equals $f(v)$ even with arbitrary coherent backtracking, waiting, species-dependent rates or local internal states. Arrival probabilities do not change. Coherence between different positions can change upon tracing out the bit. Path independence in this construction requires zero XOR around every cycle. Necessity follows by traversing a cycle and sufficiency by defining $f$ along any path.

Let $d$ be the number of eligible bonds on the unique path to the receiver. Resampling independently between trials gives

$$
\mathbb E[(-1)^{\rm bit}\mid\mathrm{arrival}]=(1-2p)^d.
$$

Even an unknown distribution of observation times works if independent of the switches and arrival has positive probability. A reused switch pattern gives just one parity. At $p=.09$ the two wires have biases $.20441409$ and $.45212176$. Using marks on every bond gives the ordinary tree metric and distinguishes neighbors. If $p$ is unknown or varies by bond, the negative log bias instead yields a weighted length for $0<p_e<1/2$. This calibration issue survives perfect quantum control.

**Cost in this binary channel.** For $D\le d\le 2D$ and $D\ge 2$, exact integer decoding with worst-case error at most $1/4$ takes $\Theta(D^2)$ successful trials. Choose $1-2p=e^{-1/D}$. Neighboring means differ by at least $e^{-2}/(2D)$. Averaging and rounding to the nearest mean gives the upper bound by Hoeffding. A fixed relative precision only requires a constant number as $D$ grows.

For the lower bound compare $d=D$ and $d+2$. Put $u=(1-2p)^2$. The one-trial relative entropy is bounded by the chi-squared divergence

$$
\frac{u^d(1-u)^2}{1-u^{d+2}}
\le \frac{x^2}{d^2(e^x-1)}\le \frac2{d^2},\qquad x=-d\log u .
$$

At $u=0,1$ the laws coincide. The entropy chain rule allows adaptive $p$ and Pinsker's inequality requires total relative entropy at least $1/2$. This prices only successful one-bit samples with fresh **hidden** switch settings. One can use identical timing with internal waits in the lower-bound pair. A run consumes a prepared carrier and one random setting per eligible contact. A success probability $s$ costs $1/s$ launches on average. More memory or control can improve the bound. For example an independent bit on every bond toggled on each traversal leaves the exact path on a tree after one arrival, at the cost of collecting distributed records.

## 4 · Recovering distance when cycles cancel a signal

Independent switches can change interference on cycles. Take a square with unit hopping and one negative bond. Opposite sites have zero transition amplitude at **every** time because $H^2=2I$. A single switch can change this cancellation. We therefore give up undisturbed transport and ask which geometry a family of controlled experiments can recover.

Use any finite connected simple graph with scalar nonzero Hermitian edge hoppings and arbitrary real onsite energies. For a sign assignment $s_e=\pm1$, multiply both directions of each hop by $s_e$ and let $A(s,t)$ be the endpoint transition amplitude. Prepare a travelling qubit in $|+\rangle$. One arm sees independent fair signs $s_e$, the other sees $s_e z_e$ with independent extra signs of mean $\lambda$. Keep both settings fixed during each run. Measure Pauli $X$ at the destination, again assigning zero on no arrival. Write the Fourier expansion on the sign cube as $A(s,t)=\sum_S a_S(t)\prod_{e\in S}s_e$. Then

$$
F_t(\lambda)=\mathbb E\,\mathrm{Re}\,[A(s,t)^* A(sz,t)]
=\sum_S |a_S(t)|^2\lambda^{|S|}.
$$

The fair signs cancel all unequal subsets, including cross terms between different shortest paths. **The smallest nonzero degree of this polynomial is the graph distance** for almost every readout time, and also after averaging over any independent time distribution with density positive on an interval.

To see this, expand the finite matrix exponential in powers of $t$. Each walk contributes to the set of bonds traversed an odd number of times. That set has just the source and destination as odd vertices, hence contains a path between them. Thus $|S|\ge d$. For any shortest path with bond set $P$ the order-$d$ contribution to $a_P$ is $(-it)^d/d!$ times the product of its hoppings. No other length-$d$ walk from the same source has that set. This coefficient is analytic and not identically zero. Averaging its squared modulus preserves positivity even without knowledge of the time distribution. With internal levels, the lower degree bound persists but one needs a nonzero amplitude in at least one shortest-path subset. An inaccessible channel could make an apparent shortcut unusable.

This experiment uses two local settings per edge and coherent control of the hopping sign. Hopping magnitudes are unchanged. The Hamiltonian norm of either arm is bounded by the largest absolute row sum, independently of the signs. A detector that can only listen to the original endpoints lacks these resources. No finite cost guarantee follows from exact polynomial identification alone.

**One finite precision bound.** Suppose $d\le D$ and the leading coefficient of the averaged polynomial $F$ is at least a known $\kappa>0$. All coefficients are nonnegative with sum at most one. Set $\lambda=\kappa/16$. At $z=\lambda,\lambda/2$ the tail beyond the leading term is at most $z^{d+1}$. Estimate both means to absolute accuracy $\eta=\kappa(\lambda/2)^D/16$. The estimate divided by the respective leading term lies between $15/16$ and $18/16$. Therefore the base-two log of their ratio rounds to $d$. It suffices to use $2\eta^{-2}\log(4/\delta)$ trials per setting for confidence $1-\delta$ by Hoeffding, rounding up. This can be exponentially expensive. The leading weight need not be bounded away from zero, especially with weak links or a short deadline.

At $t=\pi/2$ the square gives $F_t=\lambda^2/2$. Half the sign configurations give perfect arrival, half retain a dark output. Add a direct bond of strength $.4$. The coefficient of $\lambda$ is now only $.00063148$ against $.38696903$ for $\lambda^2$. Using $\lambda=.1$ in the two-point log ratio still rounds to **two**, a false negative for the new contact. Using $\kappa=.0005$ gives $1.01362$ before rounding. These results use finite sums over the switches with floating-point matrix exponentials. They illustrate conditioning, not experimental precision.

## 5 · Reproduction, checks and limits

Run **python3 check.py nested_clock** with [nested_clock.py](../simulations/nested_clock.py). It checks the charged reserve and Gauss identities, exponentiates the reduced spin and hopping models, enumerates the random tags, calculates the binary testing error with binomial tails and reconstructs both cycle polynomials. No sampling seed or continuum approximation is used. [Transfer.lean](../formal-proofs/ObserverGravity/Transfer.lean) proves finite XOR telescoping, an odd-cycle obstruction and a potential criterion given reference walks. The quantum, statistical and analytic statements above require independent review.

The transfer rail follows [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131). The clocks use [Larmor precession](https://doi.org/10.1103/PhysRevB.27.6178). See also [tree Ising transmission](https://arxiv.org/abs/math/0509575), [gauge transformations on chains](https://arxiv.org/abs/2308.12516) and [short-time graph distances in quantum walks](https://arxiv.org/abs/1905.03914). The two-arm identity is the standard [noise stability formula, §2.4](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf) applied to an amplitude. The proposed contribution for review is the controlled readout of its lowest degree as a contact distance even under uncertain sampling times and destructive path interference. No priority claim.

**Remaining gap.** [T45](relational-echo.md) calibrates each logical step. Here a separately calibrated edge operation distinguishes a step from a wait. Neither argument forces observers to have such a calibration. A small next test is whether two different carriers can implement the same signs using only shared interface operations, including their interaction energy, while the microscopic split into cells is unknown.
