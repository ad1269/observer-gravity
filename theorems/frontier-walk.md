# T99 · A finite controller with a growing archive

**A102 · Stages I–IV.** Can an observer receive a bit, retain it, use it to choose another measurement and keep reaching new sites? In the line below, for every fixed deterministic finite controller, every fixed input tape, every finite $n$ and every $0<\epsilon<1$, one late inspection finds the first $n$ correct records with probability at least $1-\epsilon$ once

$$
   Jt/\hbar\ge (2n^2+3n)/\sqrt{2\epsilon}.
$$

A missing record counts as failure. This is uniform in the tape, even when the choices depend on all preceding answers through the controller state. The archive grows outside the controller. There is no claim that the controller can replay its archive on demand or that one observer witnesses an infinite sequence.

## One local Hamiltonian

Extend the two directions of [T95](return-clock.md) to a line with one mobile head. Drop its freeze bath, internal clock and the T97 field. Home at 0 is always open. Positive sites carry fixed symbols $x_i$ and a closed/open flag. Negative sites can be blank or store one triple. Written cells are open. Initially only home is open. Start there heading right with finite state $q_0$.

Fix a finite table $f(q,x)=(q',d)$. Use a right mover carrying $q$ or a left mover carrying $w=(q,q',d)$. Allow exactly the following local substitutions and their inverses.

1. A mover steps one site in its direction from an open cell. Its destination may be closed. On undo, check the original source.
2. At a closed positive site with a closed right neighbor, a right mover reads $x_i$, opens that site and turns left carrying $w$. Undo requires a closed right neighbor and the matching table entry.
3. At a blank negative site with a blank left neighbor, a left mover deposits $w$ there and turns right carrying $q'$. Undo requires the blank left neighbor and matching $q'$ in the deposited triple.

The outer neighbor tests prevent an old turn from being undone in the middle of a later trip. Saving $q$ avoids merging histories even if $f$ is many-to-one. All alphabets are finite and each term acts on at most two adjacent sites. In the one-head sector give each substitution matrix element $-J$ ($J>0$), include its Hermitian conjugate, and add $2J$ per head. Unlike a path Laplacian, this choice keeps the endpoint diagonal at $2J$.

For the basic test take $x_i=(x_i(0),x_i(1))$ and $q'=d=x_i(q)$. If $q_0=0$ and $x_2=(0,1)$, flipping $x_1(0)$ flips the second answer. A replay using a fixed second port cannot track this intervention. The two histories have identical propagation probabilities. The evidence for feedback lies in the records. The tape can be arbitrary classical data, so copying a response here makes no assertion about copying unknown quantum states.

## Path reduction and success bound

In a valid history the open cells form an interval. At each fresh turn the incoming movement can be undone, and onward movement is blocked until the turn. Immediately after the turn its inverse is the only backward edge because the outer neighbor is closed. In the interior both movement edges are available and turns are disabled. Home initially has only a forward edge. Induction gives a half-line of configurations with no branches. Successive trips differ in flags or records. The direction and position distinguish the intermediate steps within each leg.

Round $n$ from home takes $n$ steps right, a turn, $2n$ steps left, an archive turn and $n$ steps back to home. Thus the $n$th write occurs at

$$
   k_n=\sum_{m=1}^{n-1}(4m+2)+3n+2=2n^2+3n.
$$

At every history index $k\ge k_n$ the first $n$ triples equal the classical recursion. Summing squared amplitudes is legitimate since the prefix event is a diagonal projector in this basis. The Hamiltonian restricted to the path is $2JI-JA$, with $A$ its adjacency, spectrum in $[0,4J]$ and launch mean $2J$. Evolution preserves this mean.

Let $u=Jt/\hbar$ and let $J_m$ denote a Bessel function. Fourier expansion on the full line gives the kernel $i^kJ_k(2u)$ up to a common phase. Subtract the image source at $-2$ to enforce zero amplitude at $-1$. For $k\ge0$ the amplitude up to that phase is

$$
 i^k[J_k(2u)+J_{k+2}(2u)]
   =i^k (k+1)J_{k+1}(2u)/u.
$$

Parseval for $e^{2iu\cos\theta}$ gives $\sum_{m\ge1}J_m(2u)^2\le1/2$. Hence

$$
 1-P_n(t)=\sum_{m=1}^{k_n}m^2 J_m(2u)^2/u^2
 \le k_n^2/(2u^2).
$$

The bound is for a single inspection. It does not control repeated measurement backaction or establish monotonicity. Unitary evolution admits backward transitions.

## Costs, failure and checks

The controller has fixed size. It needs an unbounded medium, degenerate record levels, an initially blank half-line, and a common coupling strength independent of the table entry. Interpreting the prefix requires access to $n$ archive cells. The inspection time is a supplied parameter. This changes the apparatus of [R1p/R3p](../open-problems/Relational.md) and leaves local unscheduled capture open. If instead $H\ge\Delta N$ with $N$ counting occupied archive cells and $\Delta>0$, fixed mean $E$ gives $P(N\ge n)\le E/(n\Delta)$. Other forms of access need not have this cost.

A finite chain already fails as a permanent latch. With one positive site, one negative site and closed end guards the graph has eight vertices. The probability of a written record falls from $0.923292$ at $u=4.3$ to $0.056244$ at $u=11.5$.

Run **python3 check.py frontier_walk**. [The script](../simulations/frontier_walk.py) enumerates all 1,024 five-site tables for the binary test, including the inverse edge checks. At $u=2k_n$ it compares the Bessel formula with direct diagonalization of a $6k_n+80$ vertex truncation for $n=1,2,5,10$ to absolute tolerance $10^{-11}$. This numerical agreement does not establish a uniform truncation bound. For $n=100$ the formula alone gives $0.993240$ to six decimals. All checks are deterministic. The path and spectral arguments here are analytic, outside Lean.

For the underlying method see [Nagaj and Wocjan on autonomous Hamiltonian computation in one dimension](https://arxiv.org/abs/0802.0886). No novelty claim. The smallest stronger test is a second pass in which an internally chosen old record controls a new measurement.
