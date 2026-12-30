# T32 · Can a finite observer see the difference?

**Yes with programmed interactions and generous resources.**
[The slot reader](slot-reference.md) admits a terminal qubit
measurement with a time-independent finite Hamiltonian for each
setting. On growing chains a repeated loop can distinguish a moving
from a frozen reference with a limiting pointer contrast of
$1/\sqrt2$. The construction prices the controller, initial clock,
precision and drift. Its resource upper bounds make it impractical.
It does not demonstrate a naturally occurring symmetry.

## 1 · A readout Hamiltonian

Use [A34](../assumptions/). Pick two real commands $A,B$ from the
clock and shift menu. For pulse area $\delta$ define
$a_0=e^{-i\delta A}$, $b_0=e^{-i\delta B}$. In the active arm of a
pointer initially in $|+\rangle$ apply the gates in temporal order
$a_0,b_0,a_0^\dagger,b_0^\dagger$. Use identity on the other arm.

$$
 W=b_0^\dagger a_0^\dagger b_0 a_0
   =I+\delta^2[A,B]+O((M\delta)^3).
$$

Here $M$ bounds the sums of norms of the local terms of either
command, and $M\delta\le1$. Taylor expansion of the product gives a
remainder bounded by $e^{4M\delta}(4M\delta)^3/6$.
The mean terminal Pauli $Y$ is
$\langle(W-W^\dagger)/(2i)\rangle$. Thus division by $\delta^2$
measures $[A,B]/i$ with bias $O(M^3\delta)$. Complex Fourier
profiles require their real cosine and sine components. Off-diagonal
matrix elements can be recovered by polarization. For $O=[A,B]/i$
and $z_j=\phi+i^j\psi$, sum
$i^{-j}\|z_j\|^2\langle O\rangle_{z_j/\|z_j\|}/4$ over $j=0,1,2,3$
to get $\langle\phi|O|\psi\rangle$, skipping zeros. The shifted
packet need not be orthogonal to the initial one.

Let $U_s$ denote the successive controlled gates including any routing.
A single mobile clock excitation has path states $0,\ldots,b$. It
carries the two-state pointer. With $H=H(C)$ the physical drift of
the source and reference, take the entire closed-system Hamiltonian

$$
 H_{\rm tot}=I\otimes H+
 \frac{\mathcal J}{b}\sum_{s=0}^{b-1}\sqrt{(s+1)(b-s)}
 (|s+1\rangle\langle s|\otimes U_s+\mathrm{h.c.}).
$$

Identities on unused factors are implicit. The second term includes
the clock, pointer control and its interactions. No time-dependent
gate scheduling occurs after launch. With drift omitted, conjugating
by the block diagonal prefixes $I,U_0,U_1U_0,\ldots$ maps the bare
path to this gated path. Its matrix is $2\mathcal J J_x/b$ for spin
$b/2$, giving perfect transfer with phase $(-i)^b$ at
$T=\pi b/(2\mathcal J)$. The gate product is deposited in the last
block. This combines standard computation by Hamiltonian evolution
and [engineered perfect transfer](https://arxiv.org/abs/quant-ph/0309131).

With drift on, Duhamel's bound on the terminal state error is
$T\|H\|$ including unfinished paths. The pointer mean changes by at
most twice this. No postselection. The path term has norm
$\mathcal J$, initial mean zero and adds $\mathcal J^2/b$ to the
energy variance for a ready path state. The full mean energy equals
the initial drift mean and is conserved. The total spectral width
is at most $2(\mathcal J+\|H\|)$. A constant shift can make the
finite Hamiltonian positive. The detector clock is consumed. No
battery or free restoration is assumed. Preparing the initial
coherence, choosing the setting, triggering, reading at a prescribed
time, erasure and storage remain operational inputs.

For a different autonomous 1D architecture see [Nagaj and Wocjan](https://arxiv.org/abs/0802.0886).

### Small independent experiment

[reader_history.py](../simulations/reader_history.py) uses three
open cells, $a=m=1$, $n=4$, two link qubits, a five-level clock
and a pointer. Dimension $3\cdot2\cdot4\cdot5\cdot2=240$ in the
invariant one-walker bright sector. The site profile is $f=(-1,0,1)$,
with midpoint averages on links, and the other profile is uniform.
Use the two wave superpositions $(u_0\pm i u_+)/\sqrt2$ with positive
internal energy, where $S$ has eigenvalues $0,1/\sqrt2$.
The former cell wave is proportional to $(1,0,1)$, the latter to
$(1,i\sqrt2,-1)$. References start in $\Omega$.
These are dense gates on the three cells. At $\delta=1/128$,
$\mathcal J=2^{28}$ the first probe gives

| Ordered bracket $[A,B]/i$ | Direct | Measured $Y/\delta^2$ with drift |
|---|---:|---:|
| $Q[1],Q[f]$ | 0.191825 | 0.192350 |
| $d[1],Q[f]$ | 0.533495 | 0.531907 |
| $D[1],Q[f]$ | 0.586623 | 0.585368 |
| $d[f],Q[1]$ | −0.056985 | −0.056879 |
| $D[f],Q[1]$ | −0.122734 | −0.123013 |

Largest error on either probe across all settings is below 0.002.
For $\mathcal J=2^8,2^{18},2^{28}$ the worst initialized isometry
errors relative to perfect transfer are $0.03293$, $3.216\times10^{-5}$
and $3.141\times10^{-8}$. The final drift-only scaled pointer bound
is below $0.001030$. The second probe's dressed reverse raw mean is only
about $-5.35\times10^{-7}$. The test computes means, not a finite
sample estimate. The three-cell reverse test **does not cancel**.
The experiment checks the meter. It lacks the interior and long
wavelengths of T31.

## 2 · Single-loop scaling on the long chain

Use $a=K,\ n=K^{-4}$, $J=O(K^{-2})$ from T31. In the encoded basis
$\|H\|=O(K^{-1})$ and $M=O(Jn/a)=O(K^{-7})$. Use one symmetric
forward and backward sweep of local terms at half area per pulse,
with adjoints for the inverse pulses. The symmetric sweep matches
the exponential through degree two by multiplying the Taylor series.
The sum of absolute norm bounds controls the remaining terms by
$O((M\delta)^3)$ with a length-independent constant. Each term
has bounded cell range. Use a path excitation carrying the pointer
along these cells, with identity hops for travel and distinct clock
modes on revisits. A sweep and return visits $O(J)$ positions.
The presence of the clock at a gate controls that gate. This
description assumes calibrated local unitaries including the
reference-controlled change of bright basis. Local dimensions grow.
Counting arbitrary rotations on a cell as elementary does not give
a bounded-local-dimension hardware implementation.

A sufficient conservative choice in fixed units is

$$
 \delta=K^{23},\quad b=O(K^{-2}),\qquad
 \mathcal J=K^{-51}.
$$

The scaled finite-pulse error and the drift error are then both
$O(K^2)$. Total gate implementation error in norm should be
$O(K^2\delta^2)$ or smaller. Terminal timing error $O(K^{99})$
suffices by the Hamiltonian norm bound. Independent pointer trials
numbering $O(K^{-96}\log(1/\rho))$ suffice for additive $O(K^2)$
accuracy after scaling at failure probability $\rho$ by Hoeffding's
inequality. These are sufficient budgets, no optimality assertion.
Controller preparation and resetting must be repeated.

## 3 · A constant pointer signal by coherent repetition

A weak pointer on each trial is not essential. Consider the *reverse*
test with $A=D[\sin(Kx)]$ or $d[\sin(Kx)]$, $B=Q[1]$ and
$C_K=[A,B]/K$. This operator is anti-Hermitian. Use $p=m=1$, a
normalized rescaled $\cos^4$ envelope as in T31 of radius $4/\sqrt K$ centered at zero, and
the positive continuum spinor of $\sigma_z+\sigma_x$. Choose
$\tau=\pi/2$. For the isometry $V$ inserting this spatial packet
and ready reference but leaving the spinor arbitrary,

$$
 \|C_K V - V G\|\to0,\qquad
 G=\begin{cases}
 i\sigma_x &\text{frozen reference},\\
 0 &\text{moving reference}.
 \end{cases}
$$

Indeed the continuum bare operator is
$i\sigma_x\{\cos(Kx),-i\partial_x\}/2$. Over the packet
$\cos(Kx)=1+O(K)$ and differentiating the envelope costs
$O(\sqrt K)$ in norm. The moving reference cancels that operator.
The T31 stencil bounds still apply since all normalized derivatives
through fourth order remain bounded. These statements hold on
both spin components, essential for following the ideal evolution.
Duhamel now gives
$\|e^{\tau C_K} V - V e^{\tau G}\|\le\tau\|C_K V-VG\|$
without a large exponential factor. The ideal active arm therefore
approaches $i\sigma_x$ or identity on this input. The $Y$ means
approach $1/\sqrt2$ or zero.

**Finite implementation.** Repeat the controlled loop coherently
$R=\lfloor\tau/(K\delta^2)\rfloor$ times on one history path.
Telescoping against $e^{\delta^2[A,B]}$ costs
$O(R(M\delta)^3)=O(K)$. The leftover fractional step costs at most
$2\delta^2 M^2$. The path length now scales as $O(K^{-49})$.
With the same $\mathcal J=K^{-51}$ the physical drift contributes
$O(K)$ and timing error $O(K^{52})$ suffices for $O(K)$ accuracy.
Budget total calibrated gate error $O(K)$ across the path. Thus
a constant-contrast experiment exists in this controller model,
at enormous clock and precision cost. It establishes no thermodynamic
stability or microscopic origin of the program.

[loop_signal.py](../simulations/loop_signal.py) compares 65,536
ideal loops to an exact exponential for both three-cell reverse
settings. Operator norm errors are below 0.003. Separately it
evaluates $\|C_K V-VG\|$ on both spin components over all reference
assignments in the bulk stencil. At $K=1/64$ the frozen and moving
errors are 0.074255 and 0.001489. The resulting numerical lower
estimate on the **effective exponential** pointer separation is
$1/\sqrt2-(\pi/2)(0.074255+0.001489)\simeq0.5881$.
This is a floating-point evaluation of a bound, not a simulation
of the long history path or a rigorous interval enclosure.

Run **python check.py reader_history loop_signal**.
The finite checks and the analytic scaling argument are separate.
There is no claim of novelty for the path clock, commutator loop or
spin transfer. The observable tests the specific reference contribution
of [T31](slot-reference.md), not a force on an independent observer.
