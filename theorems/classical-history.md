# T44 · One global clock for the records observers can exchange

**R2c, alternative A47.** Replace one assumption in [T43](classical-clock.md).
Prescribe the initial classical distributions on $ABC$ and $EBC$,
together with the actual experimental predictions on $BC$. Drop
the requirement that both entire reduced density matrices equal
the nominal triple state. Keep the same four physical qubits,
full rank, fixed global modular evolution and target chiral model.

**Yes for the records.** A family of faithful states reproduces
the entire shared history at unit rate, for arbitrary finite
sequences of classical writes and observations. It also reproduces
the full initial $BC$ density matrix. The nominal triple is now an
effective model of those records. Its logarithm need not be the
logarithm of either physical marginal. This distinction is essential.

## Construction

Write the target state of T43 as $\rho=\sum_{n=0}^3\rho_n$ on
logical bits $FBC$, taking its unnormalized blocks at total Hamming
weight $n$. The common diagonal of each block is $p_n$ with
$p_0=p_3=q$ and $p_1=p_2=p$, in the notation of T43.
Choose $0<\delta<\min_n p_n$. Introduce a flag bit $R$ and put

$$
\tau_n=\operatorname{diag}(1-\delta/p_n,\delta/p_n),\qquad
\widetilde\Omega=\sum_n\rho_n\otimes\tau_n .
$$

Relabel by the unitary permutation

$$
|f,b,c,r\rangle\longmapsto |a=f,b,c,e=f\oplus r\rangle
$$

to obtain $\Omega$ on physical qubits $ABCE$. The flag is encoded
within the four qubits. Each block is positive definite on its
sector. The trace is one, and reducing to $BC$ commutes with the
relabeling and discarding the flag.

For each fixed $b,c$, the classical entry with $a=e$ has weight
$p_{a+b+c}-\delta$ and each entry with $a\ne e$ has weight
$\delta$. Both row and column sums are the target weights. Taking
a common **absolute** amount from each diagonal entry matters.
A constant flip probability generally changes a marginal.

## Equality for arbitrary shared histories

In logical variables the flag is hidden from $BC$. In each sector
the modular action is
$\rho_n^{is}\otimes\tau_n^{is}$, with powers taken on the sector.
On any state block diagonal in $n$, tracing the flag after this
step gives exactly the evolution of the reduced state by $\rho^{is}$.
This remains true if the flag is correlated with the system and if
earlier writes imported the flag distribution from a different sector.

Each classical branch has a Kraus operator $|y\rangle\langle x|$
on the accessed ports, identity elsewhere. It shifts Hamming weight
by a fixed amount, so the subnormalized output remains block diagonal.
The branch commutes with discarding the flag. The same holds for
sums of such branch maps. Induction proves equality at every finite
history, including outcome probabilities and the remaining reduced
logical state on each branch. Thus retained results, adaptive choices
based on those results, and a final arbitrary $BC$ measurement all
agree. The induction also works for instruments with a fixed
number shift per Kraus operator. An operation coherently mixing
different shifts need not preserve the hypothesis.

## Where it fails

**Recompute local clocks.** The physical $ABC$ marginal is
dephased in $A$ since tracing out $E$ kills coherences between
distinct $f$ at fixed $r$. Likewise $EBC$ is dephased in $E$.
Each marginal commutes with the count on $BC$. A fresh 00 remains
00 with certainty under either actual marginal's modular flow.
The global model and the nominal triple instead predict 10 with
probability $1/2$ at $T$. Even the two local logarithms agreeing
on this event would give the wrong prediction.

**Bring the private bits together.** Reset only $C$ to zero.
At $T$ the nominal triple puts zero in its outer bit with certainty.
For any faithful four-qubit state of minimum eigenvalue $\eta$,
the reset state has rank eight, with nonzero eigenvalues at least
$2\eta$ since $\mathrm{Tr}_C\Omega\ge 2\eta I$. The space with
$A=E=0$ has dimension four. After any unitary at least four units
of projector trace lie outside that success space. Therefore

$$
\Pr(A\ne0\ \text{or}\ E\ne0)\ \ge\ 8\eta .
$$

The same bound holds for resetting to one by exchanging bit labels.
This only uses rank and a spectral floor. A ready blank register
or an extra initialized apparatus changes the support assumptions.
There is no prohibition on copying ordinary orthogonal states.

In the constructed model a reset to either value $c$ gives
$A=c,E=c\oplus R$ at $T$. The flag stays fixed and
$\Pr(R=1)=8\delta$. Thus the error is exactly $8\delta$, as small
as desired as full rank is lost in the limit. For
$\delta\le\min_n p_n/2$ the minimum eigenvalue is

$$
\eta=\frac{3e^{-h}}{1+2\cosh h}\delta .
$$

Indeed the flag-one sector gives the smaller weight in each block.
Its two one-dimensional blocks have eigenvalue $\delta$, while each
three-dimensional block has spectrum proportional to $e^h,1,e^{-h}$
with mean $\delta$. At $h=1$ this construction is within a factor
$3.703$ of the dimension bound at a fixed small floor. [T44b](delayed-records.md)
improves both bounds and exhibits a coherent flag that outperforms
this diagonal family at selected floors. The construction privileges $A$ at the later comparison.
No earlier external record of the private ports is included in
the shared histories. Measuring an outer port changes the experiment.

## Checks and interpretation

[Run](../simulations/modular_classical.py) **python check.py modular_classical**.
At $h=1$ and $\delta=0.0001,0.01,0.05$ the script checks the
marginals, the T43 witness, all 256 joint rules and all eight
single-port rules at eight times, eight two-step branches, the
failed local logarithms and a late outer comparison. Maximum
absolute discrepancy for the shared one-step tests was below
$3\times10^{-15}$ with tolerance $3\times10^{-11}$. These are
double-precision controls. The argument for all histories is analytic.
[Lean](../formal-proofs/ObserverGravity/ClassicalBits.lean) checks
the diagonal identities with common denominators, XOR decoding and
the abstract induction from one-step closure and intertwining.

The distinction between classical outcomes and an underlying
classical process is developed in [Milz et al.](https://arxiv.org/abs/1907.05807).
Our equality concerns a particular family of interventions. It does
not assert that measuring or omitting a record is immaterial.
The [no-broadcasting theorem](https://arxiv.org/abs/quant-ph/9511010)
concerns copying noncommuting state families. Here the difficulty
in the later comparison already occurs for a known basis bit because
the fresh destination space is restricted. No priority claim.

The input includes sectors, factorization and controls. The state
determines a mathematical flow, while the experiment still assumes
the ability to write, read and wait for a selected parameter value.
The construction supplies neither a self-running observer nor
independent space or gravitational dynamics. The [next test](../open-problems/Relational.md)
asks how costly it is to make the two delayed records agree.
