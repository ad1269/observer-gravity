# P01 · Local readers with finite energy storage

**Evidence.** Analytic finite models under [A01–03, A13–15](../assumptions/).
Use the [T07 experiment](../theorems/patch-energy.md) throughout.
[Exact algebra and numerical circuits](../simulations/patch_energy.py) ·
[weak perturbation](../theorems/weak-port.md) · [Lean scope](../formal-proofs/).
Take $\hbar=1$. All couplings, levels and gaps use a common energy unit.

## Smallest product control

Two binary sites $A,B$, one allowed port $A$, and
$H=w(n_A+n_B)+g n_A n_B$, with $n=|1\rangle\langle1|$, $w>0$, $g\ge0$.
All states are allowed. Already the four computational preparations suffice
to see the obstruction. Copy $a$ by a controlled NOT into one degenerate
blank, disconnect it and let it control a second blank. This is reversible
and conserves total energy. The two messages remain distinguishable.
On superpositions the copies are correlated with the source. They do
not clone a quantum state. A blank with a nonzero gap would require a
different transfer.

At $g=0$ varying the isolated $B$ hides exactly $w$. For $g>0$, any
matrix element of a permitted contact changing $a$ would have to balance
both $w$ and $w+g$ against the same battery transition. Hence no such
element exists, however many levels are available. Waiting and reading
the whole apparatus cannot distinguish $|10\rangle$ from $|11\rangle$.
The controls above give the $a$ marginal. Subtracting
$w n_A+(w+g n_A)/2$ leaves norm $(w+g)/2$. Thus $\Delta=w+g$ on
all states. This is minimal among product examples with distinct visible
and hidden nontrivial factors. It defeats unrestricted C01 even with
a nonzero interaction. The coupling is diagonal. There is no energy
exchange across this cut.

## T09 · Four qubits, four two-site ports

**One-premise test.** Keep the source, ports and one binary detector fixed.
Change only the battery available to all contacts. Which finite spectra
suffice? What happens if contact energy conservation is only approximate?

Use source sites $A,D,B,C$, ports $AB, AC, DB, DC$, $n=(I-Z)/2$ and

$$
R=Z_B Z_C,\quad S=X_B X_C,\quad P=Z_D R,\quad Q=Z_A S,
\qquad H=w n_A+v n_D+gP+hQ .
$$

Take $w,v,g,h>0$. This is a connected three-body commuting Hamiltonian.
Its inputs include all 16 basis states specified by $a,d$ and the two
Bell signs $R,S$. All four signs of $(P,Q)$ occur independently at each
$a,d$. We allow the full 16-dimensional density matrix set. There is
no constraint fixing a sign. The reference zero is conventional.
The four binary settings below depend on the exchange frequencies and
Pauli axes. The same settings work without knowing $g,h$ or fitting
them to the outcomes. Energy units and weights require independent
calibration. This implements a known operator, not system identification.

**Budget.** First take $w,v$ positive integers, one ladder $0,\ldots,L$
always prepared at $j$, one degenerate binary pointer per setting, and
a fresh identically prepared source per shot. The ladder is not measured
in the constructive protocol. Even granting final level readout and
arbitrary extra neutral memory in the lower bound gives

$$
\boxed{\Delta(L,j)=2g\,\mathbf 1_{\{m<w\}}+
                  2h\,\mathbf 1_{\{m<v\}},\qquad m=\min(j,L-j).}
$$

For $w=1,v=2,g=1/4,h=1/8$ the optimal middle of a five-level ladder
suffices. An empty ladder of any height leaves $3/4$ unresolved.

### Why the contact list is exhaustive

On $AB$, resolve the commutator with $H+K$ by the independent outside
matrices $I,Z_D Z_C,X_C$ (the untouched $n_D$ drops out). Each contact
commutes with $Z_B,Z_A X_B$ and $w n_A+K$ separately. In the $A$ basis
its diagonal entries on $B$ are scalars and its off-diagonal entries
are multiples of $Z_B$, with coefficients on the apparatus. Indeed the
former commute with both $Z_B,X_B$, and the latter commute with $Z_B$
and anticommute with $X_B$. The off-diagonal entries exchange $w$
with the ladder. On $AC$ use $Z_C$. On $DB,DC$ the tags are $X_B,X_C$
and the exchanged energy is $v$. These conditions are sufficient by
substitution. Thus **every** gate preserves $P,Q$ and
$w n_A+v n_D+K$. The algebra changes if either interaction vanishes.

### Explicit transfer and statistic

Read $a,d$ in two settings by degenerate copies. For the other two, let
$V_{A,B}$ interchange $|0,\ell+w\rangle$ and $|1,\ell\rangle$ on
$A$ and the ladder with tag $Z_B$ in both directions, for every matched
pair. As a Hermitian generator it is **zero** on unmatched endpoints.
Define $V_{A,C}$ similarly. The controlled pulses on one arm of a
degenerate interferometer implement

$$U_A(\theta)=e^{i\theta V_{A,C}}e^{-i\theta V_{A,B}}.$$

For $m\ge w$, at $\theta=\pi/2$ both possible initial $a$ values make
a round trip. The factors $-i$ and $i$ cancel. The action on every
input is $R$ with the battery restored to $|j\rangle$. A further
controlled $Z_D$ on that arm makes the pointer's $X$ outcome the sign
of $P$. The $D$ loop with $X$ tags and a controlled $Z_A$ reads $Q$
when $m\ge v$. Each setting uses at most three contacts. A pulse with
generator norm $\kappa$ takes $\theta/\kappa$ per exchange. Local
controls and pointer rotations are separate ideal gates. All controls
commute with the total free Hamiltonian and can be scheduled in its
interaction picture. No relative superposition of battery levels is
supplied initially.

At full angle the battery is again a product. The pointer may be
entangled with the source, and reading it dephases different sign
sectors. It retains the outcome after separation and can drive another
degenerate reversible copy. No irreversible reset is included. Taking
the measured bare terms and whichever sign terms fit gives operator-norm
residual at most half the claimed gap.

**Dual pair.** If $j\le L-j$ choose both bits zero. In that entire
accessible shell neither bit with cost greater than $j$ can ever be
one. If $L-j<j$ start both bits one and apply the same argument to
holes. For an inaccessible $A$ transition, all $A$ contacts then act
diagonally without a tag. Conjugation by $X_C$ flips $P$ and commutes
with the remaining gate actions. Likewise $Z_C$ flips $Q$ when $D$
cannot move. Waits can be removed as in T07. Flip exactly the missing
signs from positive to negative at this endpoint. The two preparations
give identical records for **all** histories and saturate the upper
bound. This proves the formula and certifies the T01 optimum. The same
proof works for real gaps with an irregular spectrum whenever the needed
direct transitions exist, using actual levels in the upper bound and
available room in the lower bound.

### Removal tests and gain

| Change from the working five-level example | Consequence |
|---|---|
| Delete either $A$ port | $\Delta=2g$. Flip $P$ at the omitted side by $X$. The other loop survives. |
| Delete either $D$ port | $\Delta=2h$ by the analogous $Z$ flip. |
| Use spacing $9/8$ instead of 1 | No difference equals 1 or 2. All gates are diagonal on the visible bits, so $\Delta=3/4$. |
| No neutral output bit and no battery readout | Only identity is read. $\Delta=\operatorname{diam}\operatorname{spec}H$. One bit per independent setting suffices in the original protocol. |
| Require a fresh, uncorrelated battery after the experiment | The full-angle construction already satisfies this. Forbid exchange even during the experiment and both signs disappear. |
| Vary the initial level between settings | Three levels $\{0,1,2\}$ now suffice. Conditional on $a=0$ use start 1 for the $A$ loop, and on $a=1$ use start 0. Use 2 and 0 for $D$. Run both settings unconditionally and retain the visible bit to sort the data. |
| Only final products must conserve energy | Controlled $Z_B$ then controlled $Z_C$ already read $R$ with no battery. Individual contacts have commutator norm $2h$. The $X$ pair costs $2g$ each. This rule requires a separate account of the transient energy. |

For partial pulses use separate fresh trials for each unsigned loop and
also retain the opposite
bit in a second neutral register. Direct multiplication gives
$\langle j|U_A(\theta)|j\rangle=(1-q)I+qR$,
$q=\sin^2\theta$. Thus the minus event $M$ has effect $q(I-R)/2$.
The opposite bit commutes with this protocol. A single-shot unbiased
estimator for $P$ is $(-1)^d(1-2M/q)$ for $q>0$. Its second moment is
at most $4/q-3$. The analogous statement holds for $Q$. At $q=0$
this restricted menu records only the bare bits. If a loop is inactive,
its term contributes twice its absolute weight to ambiguity.

The fixed binary menu has exact recovery for every $q>0$ with enough
ladder room. But two opposite parity eigenstates with the other labels
fixed give total variation $q$ in that setting. Hence a mean-energy
decoder needs gain at least $2g/q$ per unit TV for that pair. With
$N$ independent uses TV is $1-(1-q)^N$, so constant discrimination
requires order $1/q$ shots, matching the variance scale. At fixed pulse
duration $t$, $q\sim(\kappa t)^2$. For bounded gain take $t$ of order
$1/\kappa$. This is a cost for this readout, not a lower bound on all
coherent protocols. At fixed full angle the gain stays bounded for
$g,h\to0$ through positive values. Changing the source coupling and
weakening the probe are different limits. See [the noncommuting test](../theorems/weak-port.md).

### A limited generator check

Let $V\psi=\psi\otimes|j\rangle$ and use a centered sufficient battery.
Let $W_P=Z_D U_A(\pi/2)$ and define $W_Q$ analogously. Both are unitary,
$W_P V=VP$, $W_Q V=VQ$, and the same relations hold for their adjoints.
Thus $B=w n_A+v n_D+g\,\mathrm{Re}\,W_P+h\,\mathrm{Re}\,W_Q$
satisfies $BV=VH$ with zero final leakage, where
$\mathrm{Re}\,W=(W+W^\dagger)/2$. The intermediate exchange leaves the
ready code with norm-one leakage at full angle. $B$ is a sum of products
on the union of all ports and the battery. It supplies neither a
single-patch generator nor a battery-only charge. These support and
intermediate-time questions go to [P02](../open-problems/P02.md).

## T09 extensions · Level count and spectral width

**Arbitrary spectra.** For $w\ne v$ let $s$ count distinct battery
energies, with a single fixed start and arbitrary neutral degeneracy.
Optimizing placements yields

| $s$ | 1–2 | 3–4 | 5 or more |
|---|---:|---:|---:|
| Minimum $\Delta$ | $2(g+h)$ | $2\min(g,h)$ | 0 |

From initial $00$ every changed bit configuration requires a lower
level determined by the bare cost. From $11$ it requires a higher one.
With at most two levels one of these shells is frozen. With at most four
levels one direction has at most one available level, so at most one
other bit configuration occurs there. Each allowed transition flips a
single bit, so one sign is invisible throughout the accessible component.
Match $\pm w$ or $\pm v$ about the ready energy for the larger coefficient,
or both pairs for full recovery. Degeneracy cannot replace a missing level.

**Sharpness of T08.** Fix a source spectral diameter $D_0>0$ and a
battery width cap $2r$ with $0\le r<D_0$. Even optimizing the spectrum,
the supremal ambiguity among models with $\Delta_\infty=0$ is $D_0-r$.
T08 gives the upper bound. For the lower bound in this family take
$w=r+\eta,\ v=\eta,\ h=\eta$ and $2g=D_0-r-4\eta>0$, for small
$\eta>0$. The diameter is $w+v+2(g+h)=D_0$ by independent signs.
At least one side of any fixed start has room at most $r$, so $A$
cannot flip in one extremal shell. Hence $\Delta\ge 2g\to D_0-r$.
This is a supremum. Exact recovery for all ideally recoverable sources
therefore requires worst-case width $2D_0$ in the sense of a sharp
uniform cap. For variable starts the sharp uniform cap is $D_0$.
Indeed width below $w$ precludes every $A$ exchange for any start,
and the reflected spectrum of T08 gives the upper bound.

### More than one cell

There is a simple exact level law for independent copies sharing one
battery. Take $n/2$ copies of the four-site model with $n$ visible
bits. Keep the same two-site ports within each copy. Denote each bit's
flip cost by $w_i$ and the coefficient of the sign revealed by its loop
by $c_i>0$. Assume distinct subset sums of the $w_i$. Order the pairs
so $c_1\ge\cdots\ge c_n$. With at most $s$ distinct battery energies,
optimized over spectra, the exact minimum ambiguity is

$$
2\sum_{i>k} c_i,\qquad
k=\begin{cases}
\min(n,\lfloor(s-1)/2\rfloor) & \text{one fixed start},\\
\min(n,s-1)&\text{start selectable between settings}.
\end{cases}
$$

To see this, mark an edge between battery levels for each available
single-bit flip of cost $w_i$. Select one edge per distinct cost used.
These edges form a forest. A cycle would sum distinct signed costs
to zero, contradicting the subset-sum hypothesis. At most $s-1$
costs are usable even across settings. With one fixed start, choose
all visible bits zero or all one to force the entire history onto
the side with fewer levels. The same forest argument including the
start gives the smaller bound. Every cost absent there admits an
independent sign flip of the dual witness, as in T09. The missing
weight is at least the displayed tail. To attain it, include both
offsets $\pm w_i$ for the largest $k$ weights about a common ready
level, or just levels $0,w_1,\ldots,w_k$ with selectable starts.
Read all bare bits on fresh runs, then use the individual matched
loops. This proof uses independent cells and the specified ports.
Allowing a contact that flips two bits would require a new edge count.

Remove just the subset-sum assumption. With flip costs $(1,2,3,8)$,
unit coefficients and selectable starts, the spectrum $\{0,1,3\}$
has three distinct edge costs because $1+2=3$. The three corresponding
signs can each be read with separate preparations at the ends of
their matched edge. Only cost 8 is impossible. The resulting gap 2
beats the would-be bound 4. [Integer check](../simulations/level_budget.py).
