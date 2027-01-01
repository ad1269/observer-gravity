# T102 · Recovering a line from the distinctions a sensor can make

**[A105](../assumptions/).** Can the [T100](self-model.md) observer identify the labeled path metric in one outward sequence of five fresh link readings? A fixed symmetric binary predicate partitions the 36 paths into at most **23 distinguishable classes**. The proposed three-symbol predicate gives **36 distinct words** and hence exact recovery. The number of vertex colors is two in every case.

## What is inverted?

[OpenAI's Hadwiger–Nelson manuscript and formalization](https://github.com/openai/math/blob/main/lean/docs/158.md) ask how many colors suffice when points one unit apart require different colors. The inspiration here is the direction of inference. A coloring tells us that equal colors rule out a unit edge. Different colors alone do not establish an edge. The integer seven plays no role in this 1D calculation.

Take six distinguishable objects. The labels are partitioned into three red objects $R_0,R_1,R_2$ and three blue objects $C_0,C_1,C_2$. A hidden line has consecutive unit gaps and alternates colors. Orient it from the red endpoint to remove reversal. Every ordering is now

$$
 R_{p_0}, C_{q_0}, R_{p_1}, C_{q_1}, R_{p_2}, C_{q_2}
$$

for two permutations of three labels. These $3!^2=36$ orderings give distinct labeled distance matrices. The color partition, vertex count and equal spacing are given. The observer gets **no** direct label or coordinate readout. The five link reports arrive in order, each from a local interaction with the current vertex and its next neighbor. This sequential access is a strong assumption.

## A finite sensor design

A fixed memoryless contact sensor reports one symbol $L(i,j)$ whenever the encountered adjacent labels are $R_i,C_j$, in either order. Use

$$
 L=\begin{pmatrix}0&0&1\\0&1&2\\1&2&1\end{pmatrix},
 \qquad X=[L=1],\qquad Y=[L=2].
$$

The first channel alone is a binary test. Any such table has nine entries. Enumerating its $2^9$ possibilities gives a maximum of 23 distinct binary words. Even adaptive binary tests with just five outputs cannot distinguish all 36 possibilities since $2^5<36$. The bound of 23 is specific to the **fixed** table class. The first channel above attains it. Its 23 classes comprise 16 singletons, two pairs, four triples and one class of size four. With a uniform path prior, optimal full-metric guessing after this scan succeeds with probability $23/36$.

Here is a collision with no uncertainty about the calibrated unit.

| Path | Binary word | Full word | Distance from $R_0$ to $C_0$ |
|---|---|---|---:|
| $R_0,C_1,R_1,C_0,R_2,C_2$ | 01011 | 01011 | 3 |
| $R_0,C_1,R_1,C_2,R_2,C_0$ | 01011 | 01211 | 5 |

Changing which distinctions the apparatus can register reveals one different symbol on the middle link. All 36 full words differ. The decoder can invert the list and assign distance $|i-j|$ to the objects at positions $i,j$. Thus three symbols are necessary and sufficient for a fixed table with the stated scan budget. No general lower bound on the number of physical detectors follows.

**Physical implementation.** In T99, after training and the build turn, sites 16 through 21 carry the six labels. The right-turn guard already addresses the next site. At sites 16 through 20 that same two-site term uses the adjacent label pair to select the local sensor symbol without opening the next site. In the script a link tuple is a view of those neighbors. Site 21 dispatches the bounded five-symbol buffer to a 36-entry decoder and archives its output. No identity is copied except through the sensed word. The mount test uses $B(u)=2u+1,W(t)=3t+4,t=3,d=2$. The wrong estimate control gives just 23 archives. A single inspection after the 21st write has success probability about 0.993233 at $Jt_{\rm read}/\hbar=1890$ on the unloaded infinite line. This is a supplied time and one observation of the archive. Adding a channel, internal decoding space and local table complexity are resources.

## Does more integration buy more access?

Use [T101](causal-pair.md)'s two **specified** classical Markov registers as an intermediate buffer. Load the acquired pair $(X,Y)$, tap the first register, apply one HOLD or SWAP, and tap once more. Only the tapped word reaches the decoder. Reload on each edge. The score is evaluated for the intervened gate between taps, excluding the loader, selector and the rest of the walker. The controller can implement the two readings by a finite table. This diagnostic does not assign IIT values to the continuous-time quantum history.

| Buffer | Pair $\varphi_s$ in ibits | Read the first register again | Switch to the second register |
|---|---:|---:|---:|
| HOLD | 0 | 23 classes | 36 classes |
| SWAP | 2 | 36 classes | 23 classes |

For a fixed port, SWAP makes $Y$ available. Changing the output port reverses the ranking. A misaligned attachment gives 23 classes in all four cases. Thus the intervention structure matters, and the observer's interface independently matters. Neither the number of accessible geometries nor the pair score determines the other. Both scores are local to this specified pair and tick. The larger observer may have a different complex under IIT.

## Scope of geometry

This is recovery of an order and a calibrated discrete metric using supplied local access. Even the complete unit-distance relation on the real line admits the increasing bijection $f(x)=x+\sin(2\pi x)/(4\pi)$, which satisfies $f(x+1)=f(x)+1$ while changing shorter distances. Strict monotonicity gives preservation of the unit relation both ways. Compare [Beckman–Quarles in Euclidean dimensions at least two](https://publicatio.bibl.u-szeged.hu/23762/1/Beckman.pdf).

For distinct finite points on a line, if the measured graph of all distances 1 and 2 is connected, edge differences imply that all coordinates differ by integers. No consecutive gap exceeds 2, since no measured edge could cross a larger one. Every consecutive gap is therefore an edge. The sorted path attains the Euclidean length and the triangle inequality bounds every competing path. Weighted shortest paths recover the metric without an order oracle. Removing connectivity can hide arbitrary separations.

**Checks.** Run **python3 check.py edge_scan**. [Python](../simulations/edge_scan.py) checks all 512 binary tables, all path metrics, both mount conditions on the local walk, and the buffer variation. [Lean](../formal-proofs/ObserverGravity/EdgeScan.lean) checks the permutation list, the collision, the first table's 23 classes and injectivity of the full word. The global binary maximum remains a finite Python enumeration. [CausalPair](../formal-proofs/ObserverGravity/CausalPair.lean) verifies the tap rule. The smallest next test is to learn the contact predicate instead of installing a designed one.
