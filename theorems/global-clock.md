# T42 · Can one global modular clock reproduce two local clocks?

**R2b · No under A44–45.** Take the equal-sign triples of
[T41](modular-gluing.md) on $ABC$ and $EBC$, with distinct outer
qubits $A,E$. At $h=1$ the triples have a faithful joint state and
make identical predictions on $BC$ after any write there. **No**
faithful joint state realizes these predictions by its own modular
flow at any one positive rate. This holds for every $h>0$ for which
the marginals are feasible, even with extra finite spectator systems.

Two experiments distinguish the models. Write a bit at $B$ and
read $C$. Then, on separate copies, turn $C$ one quarter turn in
either sense and read $C$. The bit transfer and response together
fix the clock rate. At that rate the response determines more than
a probability. It forces the entire evolving readout to lie inside
each observer's algebra. After two transfers those algebras assign
it to different outer qubits.

Sections 1–3 give an exact proof for one axis. Sections 4–5 give
a uniform error bound for three axes without a spectral floor or a
symmetry assumption on the extension. All times are dimensionless.

## 1. Experiment and two spectral identities

For $O=A,E$ use $R=\mathrm{SWAP}_{OB}\mathrm{SWAP}_{BC}$,
$D=i(R-R^\dagger)/\sqrt3$, $\rho=e^{-hD}/[4(1+\cosh h)]$ in order
$OBC$. Let $\Omega>0$ on $ABCE$ and optional finite factors have
both marginals $\rho$. For a state $\sigma$ use $U(s)=\sigma^{i\lambda s}$
and $W(s)=U(s)^\dagger W U(s)$. Set $\lambda=1$ locally. Use the
same global $\lambda>0$ in all comparisons. Apply a trace-preserving
quantum channel on $BC$ to the initial state, **keep $U$ fixed**,
apply $U$, then read $BC$. R2b asks for equality of the reduced
outputs on an interval about zero. In finite dimension the functions
are finite exponential sums, so exact agreement extends to all real $s$.

Set $W=Z_C$. Let $E_\pm(s)$ be its expectations after the respective
writes $\exp(\mp i\pi W/4)$. Define

$$
g(s)=(E_-(s)-E_+(s))/2
=\tfrac i2\mathrm{Tr}\,\sigma[W(s),W],
\qquad
d(s)=1-\mathrm{Re}\,\mathrm{Tr}\,\sigma W(s)W .
$$

Only $g$ is directly a kick response. In an eigenbasis of $\sigma$
with probabilities $p_i$ define the positive measure

$$
\mu=\sum_{p_i>p_j}(p_i-p_j)|W_{ij}|^2
 \delta_{\lambda\log(p_i/p_j)}.
$$

Its mass is at most $\mathrm{Tr}\,\sigma W^2=1$. Pairing $ij$ with
$ji$ gives

$$
g(s)=\int\sin(\omega s)\,d\mu,\qquad
d(s)=\int (1-\cos(\omega s))\coth(\omega/(2\lambda))\,d\mu.
$$

The second expression uses $(p_i+p_j)/(p_i-p_j)$. Degenerate levels
drop out of both expressions. Write $t=\tanh(h/2)$ and $u=\tanh h$.
For the triple, the projectors of $D$ are $(D^2\mp D)/2$ at $\mp1$
and $I-D^2$ at zero. For any distinct labels $i,j$,
$\mathrm{Tr}(P_i W P_j W)=8/9$ by swap multiplication. Hence

$$
\mu_0=\tfrac{4t}{9}(\delta_h+\delta_{2h}).
$$

The same calculation works for $X_C,Y_C$. Exact equality of $g$
implies $\mu_G=\mu_0$ by linear independence of distinct positive
sine frequencies. In fact the first five odd derivatives at zero
suffice. They determine the integral of
$\omega(\omega^2-h^2)^2(\omega^2-4h^2)^2$, which vanishes for the
triple. Positivity restricts the support, then orders one and three
fix both masses.

## 2. A reset pins the rate

At $T=2\pi/(3h)$, $U(T)$ locally equals $R$ up to phase and
$R|a,b,c\rangle=|c,a,b\rangle$. A reset of $B$ to the $+1$
eigenstate of $Z_B$ must give $+1$ on $C$ with certainty.
The global reset state has full support on the entire $B=+1$
subspace since $\mathrm{Tr}_B\Omega$ is faithful. The unitary must
send this subspace into the $C=+1$ subspace. Their dimensions
agree, so the complementary subspaces match too. Thus
$W_G(T)=Z_B$ as operators. This step uses a sharp output after a
fresh preparation. Stationary expectations would give no such identity.

The common pair has $\langle Z_B Z_C\rangle=-t^2/3$ by T41, so
$d_G(T)=d_0(T)=1+t^2/3$. For the already determined measure
$\mu_0$, both cosine factors in $d(T)$ equal $-1/2$ and each
$\coth(\omega/(2\lambda))$ increases strictly with $\lambda$.
This forces $\lambda=1$. An arbitrary speed adjustment cannot help.

## 3. Lifting one readout from scalar response to operator equality

Use the operator inner product $\langle X,Y\rangle_\sigma=
\mathrm{Tr}\,\sigma X^\dagger Y$ and the positive self-adjoint map
$\Delta_\sigma X=\sigma X\sigma^{-1}$. The matrix units have
eigenvalues $p_i/p_j$ and squared norms $p_j$. At rate one,
$\mu$ and the unit norm of $W$ determine its full spectral measure
for $\Delta_\sigma$. An atom of mass $m$ at $\omega$ supplies
$m/(e^\omega-1)$ at $e^\omega$ and $me^\omega/(e^\omega-1)$
at $e^{-\omega}$. Remaining mass lies at one.

Let $V$ include a triple operator into the global algebra by identity
on the rest. It is an isometry in these inner products and

$$
V^*\Delta_\Omega V=\Delta_\rho .
$$

Indeed the global matrix element between $VX,VY$ is
$\mathrm{Tr}(VX)^\dagger\Omega(VY)=\mathrm{Tr} X^\dagger\rho Y$.
The spectral identity above gives equal norms of
$\Delta_\Omega^n W$ and $V\Delta_\rho^n W$ for every $n\ge0$.
They are the **same vector** by induction. At zero this is the
common readout. Given the identity at $n$, orthogonal projection
of the next global power onto the triple is $V\Delta_\rho^{n+1}W$
by compression. The norms agree, leaving zero orthogonal residual.
Faithfulness turns vector equality into operator equality.

Interpolate $x^{-is}$ by one polynomial on the finite union of the
positive spectra. The power identities then give
$W_G(s)=V W_O(s)$ for each outer choice. At $2T$ this requires

$$
Z_A=W_G(2T)=Z_E ,
$$

contradicted on any basis vector with opposite outer bits. We never
assumed equality of the generators or access to the outer bits.

**General consequence at equal rates.** For arbitrary faithful
finite states with tensor regions $AS,ES$, if the same self-kick
response agrees globally and in both marginals for every Hermitian
unitary $W$ on $S$, then $\Omega=\Omega_S\otimes\Omega_{\rm rest}$.
The lift works separately for every such $W$. These span the matrix
algebra since projections are linear combinations of reflections and
identity. The global flow therefore keeps the whole algebra inside
the intersection $S$. Differentiate at zero and expand $\log\Omega$
in an identity plus traceless basis on the rest. Every coefficient of
a traceless term must commute with all of $S$, hence is scalar.
Exponentiation gives the product. Conversely that product suffices
for every channel on $S$ at unit rate. This general statement does
not establish calibration for arbitrary states.

**Controls.** At $h=0$ the maximally mixed extension works. Keep
$h>0$ and drop only the second prescribed triple. Then
$\rho_{ABC}\otimes\tau_E$ works exactly at rate one for any faithful
$\tau_E$. Alternatively, retaining both triples while testing only
the unwritten stationary state always succeeds. These comparisons
locate the obstruction in overlapping dynamical predictions.

## 4. A uniform information gap

For approximate agreement, average $g,\mu,d$ over the three choices
$W=C_k$ of Pauli axis. Here $A_k,B_k,C_k,E_k$ denote Pauli matrices
at the indicated sites. Write

$$
F=\int\tanh(\omega/(2\lambda))\,d\mu,\qquad
F_0=\tfrac{4t}{9}(t+u).
$$

**Claim.** Every extension obeys $F_G\ge F_0+\gamma$ with
$\gamma=(t+u)^2/81$. This quantity is independent of the clock rate.

For each axis form the Hermitian symmetric logarithmic derivative
$L$ for a rotation generated by $W$,
$\{\sigma,L\}/2=-i[W,\sigma]$. Its entries are
$2i(p_i-p_j)W_{ij}/(p_i+p_j)$. Thus $\mathrm{Tr}\,\sigma L^2$
is four times the single-axis $F$. Embed the two local derivatives
$L_A,L_E$ by identity. Partial trace of the defining equation for
$L_G$ gives the local derivative equation with the same right-hand
side as that for $L_O$. Pairing against $L_O$ yields
$\mathrm{Tr}\,\Omega\{L_G,L_O\}/2=\mathrm{Tr}\,\rho L_O^2$.
Consequently, per axis,

$$
4(F_{G,k}-F_{0,k})=\mathrm{Tr}\,\Omega(L_G-L_O)^2 .
$$

Sum over the two choices and use the parallelogram identity. Averaging
over axes gives $F_G-F_0\ge\sum_k\mathrm{Tr}\,\Omega(L_A^k-L_E^k)^2/48$.
The triple projectors of §1 give

$$
L_O^k=a(O_k-B_k)+b(O_k\,B\cdot C-B_k\,O\cdot C),
\quad a=\frac{2(2t-u)}{3\sqrt3},\quad b=\frac{2(t+u)}{3\sqrt3}.
$$

Here the dot sums the three Pauli products. Put $M_k=A_k-E_k$,
$V_k=M_k B\cdot C-B_k M\cdot C$, $r=a/b=2t^2/(3+t^2)\in[0,1/2]$.
A finite matrix certificate is

$$
H(r)=\sum_k (rM_k+V_k)^2-4I\succeq0.
$$

To reproduce it, form $H_0=H(0)$, $H_2=H(1/2)$ and
$H_1=2H(1/4)-(H_0+H_2)/2$. For each of the three Hermitian matrices
the coefficients of $\det(xI+H_i)$ are nonnegative rationals with
leading coefficient one, excluding negative eigenvalues. The
[exact calculation](../simulations/modular_global.py) checks these
coefficients and the expansion of $L$. The quadratic $H(r)$ is the
convex combination with weights $(1-2r)^2,4r(1-2r),4r^2$. This gives
$4b^2/48=\gamma$ as claimed. Extra tensor factors leave the operator
inequality unchanged.

## 5. Finite time test at $h=1$

Let $\epsilon$ be the mean probability of reading the wrong sign
on $C_k$ at $T$ after resetting $B_k$ to the selected sign, uniform
over three axes and two signs. Use the axis-averaged response
$g$ above. **For four qubits, at least one holds**

$$
\epsilon>1/25000,\qquad
\sup_{0\le s\le T+3}|g_G(s)-g_0(s)|>10^{-5}.
$$

With arbitrary extra finite systems the second threshold can instead
be $10^{-3}$ provided $g'_G(0)\le1$. Neither version assumes an
eigenvalue floor. These are conservative bounds on a continuous
window. A finite grid requires additional control of missed peaks.

**Reset estimate.** In one axis, let $X=W_G(T)-B_k$. Pinching into
the two $B_k$ blocks gives $\Omega\le2I_B\otimes\mathrm{Tr}_B\Omega$
since each diagonal block is bounded by their sum. In the reset
state of sign $b$, $\langle X^2\rangle=4\Pr(\text{wrong}\mid b)$.
Thus $\mathrm{Tr}\,\Omega X^2\le16\epsilon_k$. Cauchy–Schwarz against
$W$ and averaging yield $|d_G(T)-d_0(T)|\le4\sqrt\epsilon$.

**Split by the unknown rate.** Evaluate two filters at the fixed
comparison rate $q=19/20$. For any positive response measure define

$$
\mathcal F_q=\int \tanh(\omega/(2q))\,d\mu,\qquad
\mathcal D_q=\int(1-\cos(\omega T))\coth(\omega/(2q))\,d\mu .
$$

If $\lambda\ge q$ then $\mathcal F_q(G)\ge F_G$. If $\lambda\le q$
then $\mathcal D_q(G)\ge d_G(T)$. The local two-line formula gives

$$
F_0+\gamma-\mathcal F_q(0)>0.0099,\qquad
d_0(T)-\mathcal D_q(0)>0.0392.
$$

Here $(0)$ denotes the local model. It remains to bound the filter
errors from actual kick data. Oddly extend $g$ to negative arguments.
The integral formulas are

$$
\mathcal F_q=2q\int_0^\infty\frac{g(s)}{\sinh(\pi qs)}\,ds,
$$

$$
\mathcal D_q=2q\int_0^T g(s)\,ds+
2q\int_0^\infty(\coth(\pi qs)-1)
\left[g(s)-\tfrac12(g(s+T)+g(s-T))\right]ds .
$$

For a sine of frequency $\omega$ the square brackets multiply it
by $1-\cos(\omega T)$. Expand the kernels into twice the sum
of $e^{-n\pi qs}$ over positive odd and positive even $n$ respectively.
Termwise integration gives the partial fractions for $\tanh$ and
$\coth$ (the separate first term supplies $2q/\omega$ times the
cosine factor). Equivalently differentiate the Euler products for
$\cosh$ and $\sinh$. Absolute integrability follows from the linear
zero of each sine at the origin and the finite spectrum.

**Control near zero.** Suppose the response error on the window is
at most $\delta$. For a cut $c>0$, let $J(x)=\log\coth(\pi qx/2)$,
$K(x)=-\log(1-e^{-2\pi qx})$. Suppose the global spectrum below a
chosen cutoff has first moment at most $M-1$ and the remaining mass
is at most $z$. The local first moment is $3(4t/9)<1$. For the
difference of the two filters between global and local models,

$$
|\Delta\mathcal F_q|\le 2z+\tfrac2\pi
 [Mc+\delta J(c)+2J(3)],
$$

$$
|\Delta\mathcal D_q|\le4z+2qT\delta+\tfrac4\pi
 [Mc+\delta K(c)+2K(3)].
$$

On $(0,c)$ each kernel including $2q$ is bounded by $2/(\pi s)$.
Use $|\sin\omega s|\le\omega s$ on the low part and the local
spectrum. For each remaining line, the absolute value of its
**integral** against either decreasing positive kernel up to $c$
is bounded by the first positive half-wave integral by alternating
lobes. That is at most $2$ by the same sine bound up to $\pi/\omega$.
The shifted bracket costs at most another factor two. On $[c,3]$
apply the window error, including the shifted arguments. After 3
use $|g_G-g_0|\le2$. Integration gives $J,K$ above.

* With the slope bound, $M=2,z=0,c=1/2000,\delta=10^{-3}$ give
  errors below $0.0056,0.0127$.
* In dimension 16, use $N=10^6$, $M=N+1$, $c=10^{-10}$,
  $\delta=10^{-5}$. There are at most 120 positive lines even
  after averaging, since all axes use the same state and rate.
  For a line of mass $m$ at $\omega>N$, integrate $g_G$ from
  zero to $\pi/\omega$. Every line contributes nonnegatively,
  so $2m/\omega\le\delta\pi/\omega+\pi^2/(2\omega^2)$ using
  $|g_0(s)|\le s$. Thus $z=120(\pi\delta/2+\pi^2/(4N))<0.00219$
  suffices. The errors are below $0.00491,0.00917$.

In both cases the first error is below the fast-rate gap and the
second plus $4/\sqrt{25000}$ is below the slow-rate gap. This
excludes simultaneous agreement to the stated tolerances. The
[interval checks](../simulations/modular_global.py) enclose these
elementary estimates with 30 decimal digits of working precision.

## 6. Evidence, interpretation and next test

Run **python check.py modular_global**. Alongside the symbolic and
interval checks, deterministic double-precision controls use the
T41 same-sign construction mixed with $0.05 I/16$ after adjusting
the other component to keep both target marginals. Add either zero
or $0.002 Z_AZ_BZ_CZ_E$. Both cases have minimum eigenvalue above
$0.001$. At rates $0.6,0.95,1,1.4$ the script compares responses,
quadrature, derivative norms and exact filter sums within $2\times
10^{-10}$ absolute tolerance. Quadrature stops at 12, with omitted
tails bounded by $2J(12)/\pi$ and $4K(12)/\pi$. At rate one the
respective mean bit errors are $0.4190303$ and $0.3063174$. These
are examples, with no claim of optimality.

[Lean](../formal-proofs/ObserverGravity/GlobalClock.lean) proves
the power induction from compression, norm splitting and moments,
the common readout implication and the distinct-bit contradiction.
The operator, analytic and error arguments are outside that proof.

Related ingredients include [Takesaki's invariant-subalgebra
criterion](https://www.sciencedirect.com/science/article/pii/0022123672900043),
[Hauke et al. on susceptibility and Fisher information](https://arxiv.org/abs/1509.01739)
and [Gao et al. on the limits of SLD recoverability](https://arxiv.org/abs/2302.02341).
We use the full spectral response for the exact lift and a specific
derivative inequality for the error bound. We infer no general
recovery theorem from a single Fisher information equality. The
calibration experiment and finite constants are claims for review.
No priority claim.

The comparison asks whether a marginal clock can be treated as
dynamically closed after an intervention. Reversible turns require
coherent control and a phase convention. A reset needs a fresh pure
qubit and a place for the displaced information, for instance a
swap with an ancilla. Repeated trials also require new preparations,
readout and a way to implement the specified modular actions.
These are external protocol resources here. No cost in joules,
internal order of events, spatial direction or gravitational response
has been derived. [R2c](../open-problems/Relational.md) asks what
survives with a restricted record algebra.
