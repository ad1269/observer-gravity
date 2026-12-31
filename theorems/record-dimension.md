# T47 · How far can compact directions hide?

**Question.** Could the existence of the [T45](relational-echo.md) histories, or a bounded local transcript, pick precisely three large spatial dimensions? Under [A50](../assumptions/) the answer is negative. We fix the number of contacts, rule, blank environment and readout before varying the comparison universe. No dimension parameter is estimated by fitting a dispersion curve.

## 1 · A sharp indistinguishability interval

Use $G_{m,P}=\mathbb Z^m\times C_P^{4-m}$ with nearest contacts, $0\le m\le4$ and $P\ge3$. All have degree eight, even with identical oriented port names. Coordinates are for the comparison proof. Global growth dimension means the power of the graph ball volume at large radius. It is distinct from tangent dimension, number of carriers, spectral dimension and the number of clocks. Infinite graphs here specify local experiments. A large finite cycle of length greater than $2T+1$ can replace each line for radius $T$ tests. No uniform history vector on an infinite set of cuts is used.

**Claim.** For any deterministic one-hop rule common to the compared graphs, uniform along each compared direction, starting with only the root distinguished and a translation-invariant idle background, the entire logical root record through $T<P$ is identical for all five values of $m$. The rule may use local memory, an internal program and adaptive responses to messages. No size, global node names, external cut probabilities or random seeds that vary by site are supplied.

**Proof.** Group the transverse directions into one layer state. In the chosen direction the next layer value at $x$ depends only on the previous layers $x-1,x,x+1$. Lifting the cycle to the line repeats the initial marked layer every $P$ sites. The lifted history is periodic and implements the quotient. Through $T<P$ the backward dependencies of the root never encounter a different initial value. Equivalently, at time $s$ the histories agree for $|x|+s<P$. Induct and remove one identification at a time. This includes all information in a local tape. For a two-observer exchange the same proof holds if both marks are in layer zero of the compared direction. E.g. compare a fourth compact direction against an extended one with A and B along the first axis. If the other mark is displaced by at most $r$ in that coordinate, $T<P-r$ suffices. Arbitrarily pre-positioned, named observers change the inference problem.

**Sharpness.** A pulse translated one port per step returns at $P$ on the cycle. The unwrapped control stays blank. No preferred port is needed for the linear pulse $w(s+1)=A w(s)-w(s-1)$ with adjacency $A$, unit launch and zero past. At $P$ the excess return above the line product is $2(4-m)$, because exactly two straight paths per compact direction can reach the nearest images and all shorter terms cancel in the difference. For odd $P$ the unwrapped return is zero by parity. This is a count in a computational register, not a normalized quantum amplitude. The return is at logical index $P$, written into the next tape slot as in T45.

## 2 · What changes when the environment can send records?

There is a shorter bound with a broader operational scope. Suppose each round consists of a common on-site quantum channel followed by routing one message register per port one hop, retaining arbitrary local memory. Initial sites are products with identical local preparations in the two worlds under the lift, including a possible special root. At $2T<P$ the entire incoming circuit for the root transcript lifts without collisions. Indeed at depth $s$ back its sites satisfy $|x|\le s$, so two distinct such coordinates cannot differ by $P$. Each incoming wire at the next level has its unique lift. Tracing away unused outputs of trace-preserving local operations gives exactly the same reduced root state. Any local readout, including one with retained coherent memory, has identical statistics. This argument needs matching local wiring and initial reduced states on the lifted cone. It does not assume that different copies of one unknown quantum input can be produced.

For even $P$ this bound is sharp in this class. Let every site independently initialize a fair **classical** bit and send two copies in opposite directions, shifting them at each step. At $P/2$ the root sees equal bits with probability one on the cycle and $1/2$ on the line. Equivalently each site could start its two lanes in a Bell pair and compare in the Z basis. This violates the identical deterministic idle-input premise of §1. It costs two circulating bits per site and coordinated ports. Shared nonlocal initial states or a measurement of global energy are separate resources. Neither finite-depth bound applies directly to the continuous Hamiltonian tails in T45.

## 3 · Count what was hidden

For an unwrapped $m$-dimensional contact grid, choose $j$ nonzero coordinates, their signs and positive lengths summing to at most $r$. This gives

$$
V_m(r)=\sum_{j=0}^m 2^j {m\choose j}{r\choose j}.
$$

Set $V_m(r)=0$ for negative $r$. For each compact coordinate convolve with the shell counts of the cycle, the coefficients of $\sum_{x=0}^{P-1}z^{\min(x,P-x)}$. Thus for fixed $P$ the leading term is $P^{4-m}2^m r^m/m!$, with eventual saturation at $P^4$ for $m=0$. These are reference volumes computed from the graph. An observer would need to distinguish returned identities to count sites, or use a separately justified proxy. The echo of one pair does not perform this census.

| Large directions $m$ | $V(4)$ | $V(9)$ | Return at 9 | $\log_2[V(2000)/V(1000)]$ |
|---:|---:|---:|---:|---:|
| 0 | 321 | 3841 | 8 | 0 |
| 1 | 321 | 4291 | 6 | 1.004469 |
| 2 | 321 | 4741 | 4 | 2.005703 |
| 3 | 321 | 5191 | 2 | 3.003725 |
| 4 | 321 | 5641 | 0 | 3.998554 |

Here $P=9$. The ball already differs at radius 5 while the deterministic root histories agree through 8. A global count at a given radius and a local return record have different costs. The comparison of $m=3$ and $m=4$ is especially direct. The same local observer can inhabit either model. Any finite horizon can be defeated by increasing the period. Fixing $P$ independently and observing a return diagnoses a particular compactification within this family. Neither operation selects a preferred $m$. The experiment presupposes one logical update order along each clock and says nothing about the number of timelike directions.

## 4 · Evidence and selection criterion

[Lean](../formal-proofs/ObserverGravity/RecordDimension.lean) proves short vertex and edge lifting on the return diamond, bounded displacement, periodicity, the deterministic transcript theorem for one direction, failure of classification and sharpness by translation. The quantum circuit argument and volume calculation are analytic. [Python](../simulations/record_dimension.py), **python check.py record_dimension**, tests all 15 combinations of $m=0,\dots,4$ and $P=5,7,9$, exact integer volumes against explicit arrays, returns through $P$ and an exhaustive two-bit equality control at $P=8$. Array entries are bounded by $9^s$ over the tested range. Only the displayed logarithms are approximate.

Compare the wrapping construction in [Schumacher and Werner](https://arxiv.org/abs/quant-ph/0405174). Local propagation and indistinguishability under covers are established ideas. The two resource-dependent horizons and the degree-matched comparison here are diagnostics for this program. No general result about string compactification is claimed.

**Selection rule for future work.** Freeze update law, observer resources, coarse graining and admissibility tests before varying dimension. Require a stability or consistency failure in the alternative worlds under the same criteria, or present them as viable alternatives. Inferring a growth exponent in a supplied geometry and deriving why three dimensions persist are separate results.
