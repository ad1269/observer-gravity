# O02 · A three-state clock reads an extended mode through one spin

**Worked construction for [T15](autonomous-reset.md) and
[T16](clock-tradeoff.md).** A single clock period sets the measurement
time. The clock, charged battery and blank pointer have dimensions
3, 2 and 2. There is no pulse schedule. Under [A17–18](../assumptions/)
the Hamiltonian is static and the terminal bit can be compared with
a known source preparation. First solve the clock algebra exactly,
then distinguish an exact sector swap from a readout that works
approximately on the entire source.

## 1. Conditional clock phases

In the numbered basis start at $c=|0\rangle$ and set

$$
C=\begin{pmatrix}0&a&0\\a&0&d\\0&d&0\end{pmatrix},
\quad A=\mathrm{diag}(0,u,v),\quad
u=\frac{3-3\sqrt{21}}8,\quad v=\frac{3+3\sqrt{21}}8,\quad
a=\sqrt{\frac{63}{64v}},\qquad d=\sqrt{1-a^2}.
$$

Both the clock speed and the trigger below can be scaled. At unit
scale $C$ has spectrum $-1,0,1$. The characteristic polynomial of
$C+A$ is $x((x-u)(x-v)-d^2)-a^2(x-v)$ with roots
$-7/4,1/4,9/4$. Conjugating $-(C+A)$ by $\mathrm{diag}(1,-1,1)$
gives $C-A$. Thus for any Hermitian $W$ with spectrum contained in
$\{0,\pm1\}$,

$$
e^{-2\pi i(C\otimes I + A\otimes W)}=I\otimes e^{-i\pi W/2}.
$$

The clock ticks since $Cc=a|1\rangle$. The trigger vanishes on the
initial and returned clock and $\langle Cc,ACc\rangle=a^2u\ne0$.
The pure clock has a coherence cost. The scale $\epsilon C$ has
energy width $2\epsilon$, standard deviation $a\epsilon$ in the
ready state, and mean $\epsilon$ above the ground.

**Why three states here?** Consider only the above conditional
architecture, demanding exact revival of $c$ for all three branches
and opposite phases on the two bright signs. For a qubit choose
$C_{00}=0$ by shifting energy and make $C_{01}=r>0$ by rephasing.
Zero $r$ never activates. Write $C_{11}=d$ and
$A=\lambda|1\rangle\langle1|$. Vanishing transition amplitude at time
$T$ requires integers $n_s$ with
$n_s^2=(T/\pi)^2(r^2+(d+s\lambda)^2/4)$ for $s=0,\pm1$.
The phase ratio between the bright branches is
$(-1)^{n_+-n_-}e^{-i\lambda T}$. For it to equal $-1$ requires
$k=\lambda T/\pi$ integral with $n_+-n_--k$ odd. But

$$
k^2=2(n_+^2+n_-^2-2n_0^2)
$$

forces $k$ even, then $n_+$ and $n_-$ have the same parity.
This excludes that exact three-branch design only. A qubit works for
the approximate [T16 experiment](clock-tradeoff.md).

## 2. Exact sector swap on a two-spin tree

Take $H=X_1+X_2+Z_1Z_2$, $K=2|1\rangle\langle1|_B$,
$Q=X_1 X_B X_M$, $G=H+K+C+A\otimes Q$.
The coupling uses **X** on site one. In the odd $X_1X_2$ sector,
$\ell=(|01\rangle-|10\rangle)/\sqrt2$ and $u'=X_1\ell$ have
energies $-1,+1$. The joint vectors
$|\ell,1,0\rangle$ and $|u',0,1\rangle$ form an invariant pair.
On it $F=H+K=I$ and $Q$ is Pauli X. At $2\pi$ the exact propagator
on the pair is $-i X$ tensored with clock identity. The source gains
two from the charged preparation. The clock returns on its free
orbit, and $V$ kills both endpoint vectors. During the run the
interaction need not annihilate the state. The expectation balance
is $\Delta H+\Delta K+\Delta C+\Delta V=0$ in mean energy.

This is an exact counterexample to extending T14 from local gates to
local Hamiltonian terms with endpoint balance. It is **not** a
universal reader. It uses a resonant pair and a different coupling
axis from the leaf no-go. We next require the same device to give a
source-dependent bit on arbitrary source states.

## 3. Full source, single-site coupling, approximate return

Take an open path $H=\sum X_j+\sum Z_jZ_{j+1}$ of length
$n=3k+1$, $k\ge1$, $N=2n+1$. Use the [T14 Majoranas](orbit-channel.md)
in order $\gamma_{2j-1}=X_1\cdots X_{j-1}Z_j$,
$\gamma_{2j}=X_1\cdots X_{j-1}Y_j$. Define
$e_j=(-i)^{j-1}\gamma_j$. Direct Pauli multiplication gives
$[H,e_j]=2(e_{j-1}+e_{j+1})$ with exterior entries zero.
The sine vectors $v_{jm}=\sqrt{2/N}\sin(jm\pi/N)$ diagonalize
this recurrence. For $1\le m\le n$ set

$$
d_m^\dagger=\frac{1}{\sqrt2}\sum_{j=1}^{2n}v_{jm}e_j,\quad
\omega_m=4\cos(m\pi/N),\qquad \alpha_m=\frac2{\sqrt N}\sin(m\pi/N).
$$

The Majorana anticommutators are $2\delta_{jk}I$ and
$(-1)^{j-1}v_{jm}=v_{j,N-m}$. Orthogonality then gives
$\{d_m,d_l^\dagger\}=\delta_{ml}I$, $\{d_m,d_l\}=0$ and
$Z_1=\sum_m\alpha_m(d_m^\dagger+d_m)$.
Exactly one mode $m=N/3$ has frequency two. Drop its index and
write $\alpha=\sqrt{3/N}$.

With $K=2|1\rangle\langle1|_B$, $Q=Z_1 X_B X_M$, take

$$
G_\epsilon=F+\epsilon L,\qquad F=H+K,\qquad
L=C\otimes I+\alpha^{-1} A\otimes Q,\qquad T=2\pi/\epsilon .
$$

The **only source contact is $Z_1$**, and its strength is
$\epsilon\|A\|/\alpha$. Removing the clock hopping freezes the
reader on the ready state. In the interaction picture of $F$, the
constant component of $Q$ is $\alpha W$ where

$$
W=d^\dagger\otimes|0\rangle\langle1|_B\otimes X_M+
  d\otimes|1\rangle\langle0|_B\otimes X_M .
$$

$W^3=W$. At $T$ the averaged evolution in this picture is exactly the
conditional clock gate of section 1. In particular, on a charged
blank input the effective output is

$$
|\psi,1,0\rangle\ \mapsto\
|d^\dagger d\psi,1,0\rangle-i|d^\dagger\psi,0,1\rangle .
$$

The probability of a mark is $\langle d d^\dagger\rangle$, the
vacancy of an **extended** mode. This is a destructive measurement.
It fills a vacancy and leaves occupied inputs alone. It is not a
decoder of the entire energy. For a maximally mixed input the
ideal discharge probability is $1/2$ and source gain is one.

By the integral bound in [T16](clock-tradeoff.md) with $G_0=F$,
$g=\epsilon$, the error in full propagator norm at $T$ is at most
$\epsilon D[1+2\pi(\|L\|+\|\bar L\|)]$. For fixed $n$ it is
$O(\epsilon)$. For clarity the only nonconstant frequencies are
$\pm\omega_m\pm2$. A conservative primitive bound is

$$
D\le \frac{4\|A\|}{\alpha}\sum_m\alpha_m
\left(\frac{1}{\omega_m+2}
+\frac{\mathbf 1_{m\ne N/3}}{|\omega_m-2|}\right)
$$

with the resonant reciprocal omitted. Since $\alpha_m/\alpha$ is
bounded and $|\omega_m-2|\ge c_0|m-N/3|/N$ for a universal
$c_0>0$ by the cosine difference formula, this is $O(N\log N)$.
Thus $\epsilon N^{3/2}\log N\to0$ suffices for simultaneous
large-size convergence. This is only a sufficient runtime estimate.
The source-plus-battery bandwidth and the growing observation time
cannot be suppressed in a comparison of resources.

## 4. Energy, time and failure controls

Let $e$ be the propagator error and $\delta$ the amplitude outside
clock state 0. Then $\delta\le e$. On an eigeninput of the measured
occupation the wrong-bit probability is at most $e^2$. On an arbitrary
superposition the change of any probability is at most $2e$ by a
norm comparison. Clock energy drift is at most $2\epsilon e$.
Because $Ac=0$, the absolute final interaction mean is at most
$\epsilon\|A\|\delta^2/\alpha$ and its RMS at most
$\epsilon\|A\|\delta/\alpha$. The exact source gain is twice the
discharge probability minus both energy drifts. In the limit neither
the clock nor the contact covertly supplies the excitation.

The outputs recur. At timing error $s$ the additional error amplitude
in the bit, compared to free continuation of the ideal endpoint, is
bounded by $\epsilon^2\|A\|a s^2/(2\alpha)$. Apply Duhamel over
the extra interval with free clock and use
$\|A e^{-i\epsilon Ct}c\|\le\|A\|\epsilon |t|\,\|Cc\|$.
A terminal measurement is still needed. No clock reading can by itself
distinguish the ends of a complete cycle. This is not a steady source
of observer records.

Run **python check.py autonomous_clock**. The [script](../simulations/autonomous_clock.py)
checks the clock polynomials symbolically and evolves the full 48-state
dimer and 192-state path, with no time discretization. Absolute test
tolerance $3\times10^{-10}$, equal-energy grouping $10^{-9}$.
The four-spin test uses $1/\epsilon$ from 8 through 1024 in powers of two.

| $1/\epsilon$ | Worst wrong bit on definite occupations | Worst clock failure | Mixed discharge | Mean source gain |
|---:|---:|---:|---:|---:|
| 8 | 0.06555 | 0.08860 | 0.48623304 | 0.97224115 |
| 64 | 7.151e-4 | 1.108e-3 | 0.49981570 | 0.99963142 |
| 1024 | 2.766e-6 | 4.308e-6 | 0.49999928 | 0.99999857 |

The last full isometry error is 0.017415. A phase-sensitive gate can
have appreciably larger error than a classical bit. Final interaction
RMS is $3.02\times10^{-6}$ even though its mean is approximately
$3.09\times10^{-12}$. At that same scale detuning the battery to 2.25
or stopping the clock gives discharge below $10^{-9}$. Calibration
matters. The formal [clock certificates](../formal-proofs/ObserverGravity/ClockBounds.lean)
cover only the integer parity obstruction and nine polynomial roots
in scaled quadratic coordinates. The remaining steps are analytic
or numerical. See [T16](clock-tradeoff.md) for the literature comparison.
