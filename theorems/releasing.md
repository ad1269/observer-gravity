# T78 · Releasing stored energy still permits opposite currents

**P09d.13 under [A81](../assumptions/).** Test the [T75](mobile-junction.md) junction with a second A split. Can removing its continuous count ambiguity, while protecting the binary record, force conservation of total asymptotic energy current in every collision? **No.** One physically closed channel still reverses the current at equal energy and momentum. Other channels populate higher particle sectors. We can classify all conserved diagonal labels there and bound the cost of truncation.

## 1 · Explicit collision after the repair

Keep [T75 §1](mobile-junction.md), including one mobile head, the common hopping amplitudes, hard cores within each species, $g=1.65$, $\Delta=1/4$ and unit spacing and $\hbar$. No external clock or timing probe. Write $i_h$ for a carrier at the head and its level $h$. Keep all three $i_0\leftrightarrow(jk)_1$ contacts and add
$$
 A_1\leftrightarrow(BC)_0
$$
with the same real matrix element. Call this **release**. A separate control replaces just the new term by $A_0\leftrightarrow(BC)_0$. All reactions at a site require the incoming occupation exactly there. Other sites can hold spectators. Energy includes the interaction at all times.

In release the old incident C channel can leak. But **one A with head 0 or one B and one C with head 1 is still an exact invariant block**. Neither endpoint of the added contact can occur there. The infinite-line scattering analysis of T75 applies unchanged in this block. At total momentum zero take
$$
 A(\pi/2)+D_0(-\pi/2)\longrightarrow
 B(\pm q)+C(\mp q)+D_1(0),\qquad \cos q=5/6,\quad 0<q<\pi.
$$
All total energies are $4=5/2+3/2=4/3+17/12+5/4$. There is no momentum wrap. The incoming current $\sum E E'$ is 3, while
$$
 J_\pm=\pm(2\cdot4/3-(5/2)\cdot17/12)\sin q
       =\mp 7\sqrt{11}/48.
$$
These are regular points. In fact at $P=0$ the pair band has no interior stationary point with nonzero sines, since $u(1/t_B+1/t_C)<1$ and stationarity requires $t_B\sin x=t_C\sin y=-u\sin(x+y)$. Its four sine-zero critical configurations have energies different from 4. The single band is also regular here. The on-shell contact amplitude is nonzero throughout neighborhoods of the two mirror outcomes. The total conversion probability for one incident direction is about 0.313055 by T75 quadrature. This probability integrates all outgoing directions, not individual points. The opposite currents survive a common change of spatial or energy units. They violate [T77](energy-current.md)'s extra center-of-energy condition.

## 2 · What charge survived?

Release preserves three independent binary labels
$$
 (N_A+N_B,\ N_A+N_C,\ N_A+N_B+N_C+h)\pmod 2 .
$$
[The reaction rows](mobile-junction.md) have determinant of magnitude 8 over the integers, so there is no nonzero real linear offset. Their reduction modulo two has rank one. The control has determinant magnitude 4 and preserves only the first two independent parity labels.

**Extension to local hopping corrections.** On a large periodic ring of $L$ sites, suppose a Hermitian conserved $Q$ has the form
$$
 Q=aH+B+F,\qquad B=\sum b_i N_i,\qquad
 F_{x+r,x}=L_{r,x},\qquad L_{r,x}=0\ \text{for}\ |r|>R.
$$
Here matrix indices are head positions. The operators $L_{r,x}$ act on the two internal levels and carriers within a fixed distance $s\ge R$ of $x$, with $L>4s+4$. No translation covariance of $F$ is assumed. Both repairs force $Q=aH+\mathrm{constant}$. This strengthens the diagonal-head restriction in T75, retaining its ansatz away from the head.

To prove it let $H_c$ be the free carrier Hamiltonian and $V_x$ the onsite interaction. With $h$ also denoting the level projector, the commutator at separation $r$ is
$$
 0=[H_c+\Delta h,L_{r,x}]+V_{x+r}L_{r,x}-L_{r,x}V_x
 +\delta_{r0}[V_x,B]
 -u(L_{r-1,x}-L_{r-1,x+1}+L_{r+1,x}-L_{r+1,x-1}).
$$
Suppose the largest nonzero positive separation is $R>0$, reducing the bound if needed. At $r=R+1$ the outer coefficient $L_{R,x}=M$ is independent of $x$ and hence acts only on head levels by disjoint supports. Summing the $r=R$ equation over $x$, its vacuum matrix element forces $[\Delta h,M]=0$. Taking a single conversion then makes the two diagonal entries equal, $M=mI$. The same equation before summing gives
$$
 L_{R-1,x}=C-\frac{m}{u}\sum_{j=0}^{R-1}V_{x+j}
$$
with $C$ again a head matrix by disjoint supports. Sum the $r=R-1$ equation over $x$ and take the matrix element from one A at 0 with level 0 to B at 1 and C at 0 with level 1. Terms with one bare contact cannot separate the daughters. Two contacts change particle number by an even amount. The surviving term is $-(m R/u)[H_c,\sum_x V_x]$ whose matrix element is $m R t_B g/u$. Thus $m=0$, a contradiction. Hermiticity kills negative separations too. At $R=0$ the head hop makes $L_{0,x}$ constant, the vacuum commutator makes it diagonal, and the four reaction rows kill its level difference and all $b_i$. This argument leaves general nonlocal or infinite-tail corrections open. It cannot force $a$ to be nonzero.

**All diagonal labels, even nonlocal ones.** A diagonal function of occupations and head data commutes with the Hamiltonian iff constant on each connected component of the nonzero off-diagonal matrix entries. Hopping connects all arrangements with given counts and level. Each species' binary string can be rearranged by nearest-neighbor swaps independently, and the head can move freely. Thus for release it suffices to use the count cube $(a,b,c,h)\in\{0,\ldots,L\}^3\times\{0,1\}$ with just the four reversible reaction moves, allowed whenever both endpoints fit. Every such edge is realizable by arranging the input at one site.

For every $L\ge3$ this graph has exactly **$4L+14$ components**.

* $4L+4$ singleton count vertices. At level 1 these have $a=0,bc=0$ or $a=b=c=L$. At level 0 take the complements $n_i\mapsto L-n_i$.
* Two doublets. One is $(1,0,0,0)\leftrightarrow(0,1,1,1)$, the A block above. The other is its simultaneous particle-hole and head-level complement.
* Eight remaining components, one per binary label.

Here is a finite certificate and a proof of its extension. [releasing.py](../simulations/releasing.py) enumerates the 54 and 128 count vertices for $L=2,3$, respectively. Each cube has exactly one component of size at least three for every parity triple. Tile the larger cube by **all** integer translates of the side-3 cube contained in it. Moves are the same within each translate and translation simply permutes the parity classes. Neighboring translates overlap in at least a side-2 cube, so their large components of each given label join. Every global component with at least three vertices contains a path of two distinct successive edges. Its coordinate spans are at most two, so such a path lies within a translate. This proves the large-component statement. To check remaining singletons and isolated edges it suffices to inspect the side-4 cube. Eligibility depends only on which counts are zero or full. Testing all neighbors one move later also distinguishes 1 and $L-1$. For $L\ge4$ replace each count in $[2,L-2]$ by 2, send the upper boundary pair to 3 and 4, and keep 0 and 1. This preserves the list of allowed moves and the degree after each move. None of the side-4 doublet endpoints uses an interior count. The singleton formulas pull back unchanged.

Thus hidden diagonal labels **do** exist beyond parity, even though no extensive real count survives the reaction equations. They distinguish exceptional sectors, not states within the component reached from a single B and ground head. Connectivity is a statement about matrix support. It is not a claim of thermalization, controllability or uniform mixing.

## 3 · Leakage and a one-launch record

Start with the head at 0 in level 0 and B at 1. Without release both the original and the unchanged-level control stay in the B block. With release the shortest path to three particles must move B or the head into contact, convert B to AC, move C off the contact (hard core), then convert A into BC while releasing the gap. There are four distinct final configurations from the two choices at each hopping step. The exact leading probability on rings $L\ge3$ is
$$
 \Pr(N\ge3)=\frac{2g^4t_C^2(t_B^2+u^2)}{(4!)^2}\,t^8+O(t^{10})
 =0.04272600174\ldots\,t^8+O(t^{10}).
$$
Reality of the Hamiltonian and initial basis vector makes the probability even. With B initially at the head one hop is saved and the leading term becomes $2g^4 t_C^2 t^6/(3!)^2$. These are finite-time unitary evolutions, not asymptotic creation probabilities.

For one binary record of a **supplied** region, choose site $L-1$ and toggle one degenerate memory on carrier hops across either link incident to it and on such head hops when excited. The final bit is the parity of the site's particles plus its excited head occupation, by [T76](junction-clock.md) with the side function of that region. Each initial term has zero mark. This uses a cut with two links on the ring. It certifies a parity change, not length or winding. The bit is reversible, the measurement epoch and final particle-number access are supplied, and tracing the memory dephases different final parities.

**Uniform finite-time error.** Let $P_n$ project onto $N\ge n$, and $Q_n$ onto $N>n$ or $N=n$ with exactly one species at the head site. In release the only coupling into $P_{n+1}$ from its complement is a split from $Q_n$, of norm at most $|g|$. A split landing at $N=n$ gives a pair at the head, never a single. A fusion from $N=n+1$ lands at a single. Thus the only matrix elements entering $Q_n$ from outside are hops at $N=n$ changing local readiness. Their norm is bounded by $K=2u+\sqrt2\sum_i t_i$. At fixed head each species contributes only the two incident bonds, whose three-site hard-core hopping norm is $\sqrt2 t_i$ (one-particle path or its hole). At $n=1$ use $K_1=\sqrt2(t_B+u)$ in this component, since projection into coincidence for either hop gives a row of two neighbors with disjoint supports across output positions.

Variation of constants gives $\|P_{n+1}\psi(t)\|\le |g|\int_0^t\|Q_n\psi(s)\|ds$ and $\|Q_n\psi(t)\|\le K_n\int_0^t\|P_n\psi(s)\|ds$ with $K_n=K$ for $n>1$. The separated initial state has $Q_1=0$ on it. These inequalities hold also for evolution cut at $N\le m$ up to the cutoff. Apply Duhamel once across that last boundary to the cut state $\psi_m$ to obtain
$$
 \|P_{m+1}\psi(t)\|\le\|\psi(t)-\psi_m(t)\|\le
 K_1K^{m-1}|g|^m |t|^{2m}/(2m)! .
$$
This controls accumulated state error, even when a particle could leave the truncated space and return. It is useful at fixed times and becomes weak at long times.

| Ring length | Full B component dimension | Probability of three or more | Probability of exactly three and mark 1 | State error at cutoff 2 | State error at cutoff 6 |
|---:|---:|---:|---:|---:|---:|
| 3 | 384 | .00577001 | .00294139 | .08163 | $1.13\times10^{-12}$ |
| 4 | 4,064 | .00457023 | .00164655 | .07280 | $1.32\times10^{-7}$ |
| 5 | 40,960 | .00484538 | .00201267 | .07491 | $1.18\times10^{-7}$ |

All rows at $t=1$. The uniform cutoff-6 bound is .00017869. Run **python3 check.py releasing**. Integer matrix actions check the leading paths. Sparse exponential propagation checks norm and energy residuals below $10^{-10}$ and $10^{-9}$ with no sampling. A full component uses every reachable occupation configuration, including high counts. These small rings do not establish convergence to infinite-volume scattering.

**Context.** [Moudgalya and Motrunich](https://arxiv.org/abs/2108.10324) study dynamical sectors and commutants. [Tong et al.](https://arxiv.org/abs/2110.06942) study dynamical truncation bounds. Our finite-range dressing calculation, glued count cubes and two-step leakage estimate concern this device. No general priority claim. The surviving mirror test falsifies sufficiency of the repair for relativistic transport. It still uses the microscopic site assignment and a prescribed generator.
