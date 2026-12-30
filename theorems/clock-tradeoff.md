# T16 · A finite autonomous reader on every transverse Ising tree

**O02b. Analytic result for review.** The input is either the ground
state or a top-energy state of a fixed finite transverse Ising tree.
At a suitable battery gap, the ground state absorbs the battery quantum
and the top state cannot. A single local time-independent coupling
writes the distinction to a neutral bit. Accurate clock return is
possible at increasing runtime. For this clock family the optimal
exponent in that tradeoff is one in amplitude, or one half in probability.

## What is held fixed?

Use [A01–03, A17–18](../assumptions/) and [T15](autonomous-reset.md).
Take any finite tree of at least two spins with all $h_i,J_{ij}\ne0$
and choose a leaf 1. In units $\hbar=1$, the whole machine is

$$
G=H+K+\Omega X_C+g\,|1\rangle\langle1|_C\otimes Q,\qquad
K=b|1\rangle\langle1|_B,\qquad Q=Z_1 X_B X_M.
$$

C, B and M are two-state clock, battery and neutral bit. They start
in $|0,1,0\rangle$. Tensor identities are implicit. The contact touches
one source spin. The bare clock has energy width $2\Omega$ and initial
energy standard deviation $\Omega$. Shifting its minimum to zero
makes the initial apparatus mean energy $b+\Omega$ in every run.
The interaction annihilates the input exactly. The battery and memory
flip together, so reading $M=1$ is equivalent to discharge at any time.

Pick the gap $b$ and clock rate $\Omega>0$ as below, then fix them.
Only $0<g\le g_{\max}$ and the observation time $T$ vary between
machines. Define $\delta$ as the norm of the component with clock 1
on the ground-state run. Its square is the probability of failing the
clock return test. A pure returned clock decouples from everything.

**Claim.** For any fixed $0<p_0<1$, requiring discharge probability
at least $p_0$ on the ground input costs

$$
\delta\ \ge c g,\qquad T\delta\ge c\sqrt{p_0}
$$

for some $c>0$ depending on the fixed system and hardware. Conversely
there are runs with $\delta=O(1/T)$ and both wrong-bit probabilities
$O(1/T^2)$. The same upper bound on clock error amplitude holds for
the top input. Thus the infimum runtime for both return amplitudes
bounded by $\eta$ and both conditional success probabilities at least
$p_0$ is $\Theta(1/\eta)$ as $\eta\downarrow0$. If desired impose
any fixed success threshold above one half. There is no assertion
of uniform constants in volume or optimality across clock designs.

## 1. A suitable absorption line always exists

The ground state $\psi$ of $H$ is simple. Conjugate by individual
$Z_i$ to make all spin-flip matrix elements negative in the $Z$ basis.
A scalar minus this Hamiltonian is nonnegative and irreducible for a
sufficiently large scalar, by connectivity of all bit strings under
flips. Apply Perron–Frobenius. Write $E_0$ for the ground energy.
Let $p_w=\|P_{E_0+w}Z_1\psi\|^2$, with whole eigenspace projections.
The two local identities

$$
[H,Z_1]=-2i h_1 Y_1,\qquad
[H,[H,Z_1]]=4h_1^2 Z_1-4h_1J_{12}X_1 Z_2
$$

give $\sum w^2 p_w=4h_1^2$ and
$\sum w^4p_w=16h_1^2(h_1^2+J_{12}^2)$ by taking squared vector norms.
The two Pauli terms anticommute. Thus at least one accessible gap
$b\ge 2\sqrt{h_1^2+J_{12}^2}>2|h_1|$ exists. Any accessible gap
strictly above $2|h_1|$ will work, including the stronger-intensity
line used in the numerical test. Put
$\alpha=\sqrt{p_b}>0$ and $\chi=P_{E_0+b}Z_1\psi/\alpha$.

## 2. Constructive upper bound

Let $F=H+K$. Choose $2\Omega$ different from every absolute nonzero
energy difference of $F$ coupled by $Q$. This avoids clock-assisted
resonances and removes only finitely many choices. Let
$G_0=F+\Omega X_C$ and $L=|1\rangle\langle1|_C\otimes Q$.
In the interaction picture $L(t)=e^{itG_0}Le^{-itG_0}$ has constant
part

$$
\bar L=\tfrac12 I_C\otimes\sum_E P^F_E Q P^F_E .
$$

Indeed the diagonal entries of the clock trigger in the $X$ basis are
$1/2$. Its other entries rotate at $\pm2\Omega$. In the resonant
subspace, let $r=\psi\otimes|1,0\rangle_{BM}$ and
$s=\chi\otimes|0,1\rangle_{BM}$. The pinched $Q$ carries $r$ to
$\alpha s$ and $s$ to $\alpha r$ by simplicity of the ground state.
On a top input with charged battery it vanishes. No other gaps need
be nondegenerate.

For positive integer $m$ choose

$$
T_m=m\pi/\Omega,\qquad g_m=\Omega/(\alpha m).
$$

Then the free clock returns up to phase and
$g_m T_m\alpha/2=\pi/2$. The averaged dynamics swaps the resonant
pair up to phase, leaves the top input unmarked and restores the
clock. The exact evolution includes all other frequencies.

**Controlled error.** For later use let $L(t)=\bar L+\sum_{\nu\ne0}
e^{i\nu t}L_\nu$ be any finite interaction-picture expansion and set
$D=2\sum_{\nu\ne0}\|L_\nu\|/|\nu|$. For $t\ge0$,

$$
\|e^{itG_0}e^{-it(G_0+gL)}-e^{-igt\bar L}\|
\le gD[1+gt(\|L\|+\|\bar L\|)] .
$$

To see this, integrate the derivative of the product of the inverse
averaged propagator and the exact interaction-picture propagator.
The middle insertion is $-ig(L(t)-\bar L)$. Integrate by parts
using its unscaled primitive, which vanishes at zero and has norm
at most $D$. Differentiating the other factors costs at most
$g(\|L\|+\|\bar L\|)$. At $T_m$ this gives $O(g_m)$ amplitude
and $O(g_m^2)$ probability for each forbidden output projection.
This is finite-dimensional averaging, not an uncontrolled replacement
of the Hamiltonian. Small $\alpha$ or detunings can make it slow.

## 3. Why the exponent cannot be improved here

On the ground run shift the total energy by $E_0+b$. Put
$D_0=F-(E_0+b)I$, so $D_0r=0$. In clock blocks write

$$
G'=\begin{pmatrix}D_0&\Omega I\\\Omega I&D_0+gQ\end{pmatrix},
\quad U=e^{-iTG'},\quad U( r,0)=(u,v),\quad
\delta=\|v\|,\quad x=\|D_0 u\|.
$$

Suppose $\delta/g$ could tend to zero with discharge bounded below.
The conserved squared norm of $G'(r,0)$ equals $\Omega^2$.
Expand the output norm, use $\|u\|^2+\|v\|^2=1$, and move $D_0$
across the inner product in both cross terms. This gives

$$
x^2+\|(D_0+gQ)v\|^2
\le 4\Omega x\delta+2\Omega g\delta .
$$

Hence $x/g\to0$. The vectors $U(0,r)$ and $U(0,Qr)$ can be tested
without dividing the entire propagator by a small energy spacing.
Use the two exact input identities

$$
G'(r,0)=\Omega(0,r),\qquad
(G'^2-\Omega^2 I)(r,0)=\Omega g(0,Qr).
$$

Commuting $U$ through the first gives $U(0,r)=(0,u)+o(1)$.
For the second, the upper output block of $(G'^2-\Omega^2 I)(u,v)$
is $D_0^2u+\Omega(2D_0+gQ)v=o(g)$. The lower is
$\Omega(2D_0+gQ)u+(D_0+gQ)^2 v=\Omega gQu+o(g)$.
All operator norms here are bounded because the system and $g_{\max}$
are fixed. Thus $U(0,Qr)=(0,Qu)+o(1)$.

Pass to a convergent subsequence of $u,g$ with limits $u_*,g_*$.
Then $u_*$ is a unit vector and $D_0u_*=0$. Overlap preservation
gives $\langle u_*,Qu_*\rangle=\langle r,Qr\rangle=0$. Conservation
of the $G'$ expectation on $(0,Qr)$ gives

$$
\langle Qu_*,D_0 Qu_*\rangle=\langle Qr,D_0 Qr\rangle
$$

because the $g_*Q$ terms vanish by that overlap and $Q^2=I$.
This is exactly the last compression in the single-input argument
of [T15](autonomous-reset.md). Simplicity of the charged source state
and $b>2|h_1|$ force zero discharge in the limit, a contradiction.
So $\inf\delta/g>0$ on the successful runs. This proof includes a
possible nonzero limiting $g_*$. Duhamel comparison with $G_0$
gives $\sqrt{p_0}\le gT$ because uncoupled evolution never discharges.
Combining the two bounds proves the claim. It gives no explicit
universal prefactor.

## 4. Accounting and observation window

On either input let $p$ be discharge probability and $\delta$ its
clock leakage amplitude. At any time energy balance is exact:

$$
\Delta\langle H\rangle=bp-\Delta\langle\Omega X_C\rangle-\langle V\rangle,
\qquad |\Delta\langle\Omega X_C\rangle|\le 2\Omega\delta,
\qquad |\langle V\rangle|\le g\delta^2,\qquad
\sqrt{\langle V^2\rangle}=g\delta .
$$

The clock's initial mean in the unshifted convention is zero.
The battery loss therefore reaches the source in the limit. A
vanishing mean interaction by itself would be insufficient evidence.
At fixed $g$ the clock cannot be sharpened indefinitely by waiting.

There is no external stopping pulse. For a time offset $s$, comparison
with free evolution starting at the ideal output changes the pointer
error amplitude by at most $g|s|$ in addition to the error at $T_m$.
This gives a finite tolerance window for the bit. Clock return is
stroboscopic and depends on the phase within its cycle. The two-state
clock alone cannot count $m$ cycles. To distinguish the starting and
ending instants internally one may append an **additional** free hand
with Hamiltonian $\pi X/(2T_m)$ starting in 0. It reaches 1 at $T_m$
and costs initial energy $\pi/(2T_m)$ above its ground. It is neither
reset there nor a halt mechanism. The run has no dissipative latch,
automatic reset of the battery or indefinitely stable record.
A finite analytic propagator cannot change a signal that is exactly
constant on an open time interval. Freezing the trigger in the off
state also eliminates all transfer.

## 5. Independent dense test and prior work

Run **python check.py clock_tradeoff**. The [128-dimensional test](../simulations/clock_tradeoff.py)
uses a four-site star with unit fields and bonds, trigger on a leaf,
$\Omega=1/4$, $b=2.5386528490\ldots$, $\alpha=0.6666297355\ldots$.
Spectral grouping uses $10^{-9}$, with minimum retained nonzero
detuning $0.03865\ldots$. The script verifies both resonant columns,
the dark column, and the energy and second-moment inequalities against
the full evolution for powers of two from 8 to 1024 cycles.

| Cycles | Miss on ground | False mark on top | Clock failure on ground | $\delta/g$ |
|---:|---:|---:|---:|---:|
| 8 | 1.93e-4 | 2.65e-7 | 2.08e-3 | 0.973 |
| 64 | 2.88e-6 | 3.60e-8 | 3.27e-5 | 0.976 |
| 1024 | 1.12e-8 | 1.44e-10 | 1.28e-7 | 0.976 |

At the final point $T=12867.96\ldots$, $gT=4.71265\ldots$, the mean
source gain is 2.53865282. Clock and interaction contributions are
about $1.28\times10^{-10}$ and $-3.08\times10^{-14}$, respectively.
Tiny residuals are floating-point diagnostics. The proof, not a fit
to these numbers, determines the exponent.

[Wang, Ashhab and Nori](https://arxiv.org/abs/1108.5902) use a
resonant probe for spectroscopy. [Burgarth et al.](https://arxiv.org/abs/2111.08961)
give integral-action bounds for averaging. [Malabarba et al.](https://arxiv.org/abs/1412.1338),
[Woods, Silva and Oppenheim](https://arxiv.org/abs/1607.04591)
and [Woods and Horodecki](https://arxiv.org/abs/1912.05562) develop
autonomous control, clock errors and thermodynamic accounting.
Our comparison fixes the clock rate and dimension, varies the coupling,
and demands a specified source-dependent record and return at an
instant. The leaf gap argument and matching lower bound are candidates
for independent review. No claim of priority. [The three-state
example](clock-reader.md) instead uses one slow clock period and
arbitrary path inputs.
