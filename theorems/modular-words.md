# T40b · How much modular action can a small conditional mutual information support?

Companion to [T40](modular-defect.md), [A43](../assumptions/).
All results here are analytic. The sharp powers concern **signaling**
between ports, a weaker demand than perfect quantum state transfer.

## Claim and protocol

Take a fixed faithful finite reference state $\rho_{ABC}\ge\delta I$.
Write $h=I(A:C\mid B)_\rho$ in nats. Calibrate
$U_X(t)=\rho_X^{it}=\exp(-it K_X)$ **once** on that reference.
Allow a fixed finite word of signed $AB$ and $BC$ pulses with total
absolute modular parameters $L_A,L_C$ respectively and $L=L_A+L_C$.
No other intermediate controls, measurements or changes of reference.
These are supplied actions. No physical clock duration is assumed.

Let $D$ be the supremum of final trace distances on $C$ (optionally
including an untouched spectator) for any two input states having
the same marginal on $BC$ and the spectator jointly. Trace distance
includes the factor $1/2$. This tests the channel on arbitrary
preparations, including preparations different from $\rho$.

**Theorem.** For $n=d_B\ge2$ there is a finite constant depending only
on the dimensions and $\delta$ such that

$$
D\le C L_A L_C (1+L)^{2n-3}\sqrt h .
$$

If either pair marginal commutes with the embedded $\rho_B$, drop
the factor $(1+L)^{2n-3}$. For $d_B=1$ there is no signal.
The estimate is independent of the number of pulses. In particular
an exactly Markov reference gives no signal for any finite word.

For a qubit overlap, obtaining any fixed positive contrast requires
$L=\Omega(h^{-1/6})$ as $h\to0$. With the commutation condition
this strengthens to $\Omega(h^{-1/4})$. Both powers are attained for
a perfect classical bit. The second can even implement a perfect
quantum channel. At fixed positive budget the $\sqrt h$ power is sharp.
The constant is not asserted to be useful at a small spectral floor.

## 1 · A local estimate from relative entropy

We first prove that, on each fixed bounded interval, the difference

$$
U_{ABC}(t)U_{BC}(-t)-U_{AB}(t)U_B(-t)
$$

and each fixed finite number of its derivatives have operator norm
$O(\sqrt h)$ uniformly under the hypotheses. Identity extensions
are implicit. This step needs neither a large-time estimate nor a
lower bound on the separation of eigenvalues.

Put $\sigma=I_A/d_A\otimes\rho_{BC}$, with primes denoting trace
over $C$. On the full and reduced Hilbert-Schmidt spaces use
$\Delta X=\sigma X\rho^{-1}$ and its primed version. The map

$$
V(X)=(X(\rho')^{-1/2}\otimes I_C)\sqrt\rho
$$

is isometric and $V^\dagger\Delta V=\Delta'$ by cyclicity and
partial trace. Put $w=\sqrt{\rho'}$. The relative entropy loss
$D_{\rm rel}(\rho\|\sigma)-D_{\rm rel}(\rho'\|\sigma')=h$
equals the difference of expectations of $-\log\Delta$ on $Vw$
and $-\log\Delta'$ on $w$. Integrate the resolvent formula for
the logarithm. Completing the square gives

$$
h=\int_0^\infty \|(\Delta+r)^{1/2}d(r)\|_2^2\,dr,\quad
d(r)=[(\Delta+r)^{-1}V-V(\Delta'+r)^{-1}]w .
$$

Indeed the cross terms each subtract the primed resolvent
expectation and the last square adds it once. This is the compression
identity used by [Carlen and Vershynina, Lemma 2.1](https://arxiv.org/abs/1710.02409).

Both spectra lie in some $[a,b]\subset(0,\infty)$ fixed by dimensions
and floor. On $1\le r\le2$, $d$ has squared integral at most $h$.
Multiply by $\det(\Delta+r)\det(\Delta'+r)$. The resulting vector
polynomial has bounded degree and squared integral $O(h)$ there,
so all its coefficients are $O(\sqrt h)$ by the positive definite
Gram matrix of the monomials on $[1,2]$. On a fixed contour enclosing
$[a,b]$ inside the right half-plane, $d(-z)$ is consequently
$O(\sqrt h)$ since both determinants are bounded away from zero.
Cauchy's formula with $z^{it}(i\log z)^k$ gives the same estimate for
the $k$th derivative of $(\Delta^{it}V-V(\Delta')^{it})w$ on any
fixed time interval.

The latter undifferentiated vector is

$$
[\sigma^{it}\rho^{-it}-(\sigma')^{it}(\rho')^{-it}]\sqrt\rho .
$$

Multiply on the right by $\rho^{-1/2}$, take adjoints and remove
the common phase from $d_A$. This proves the claimed local estimate,
also for derivatives. The change from a state-weighted estimate to
operator norm is where the spectral floor matters.

## 2 · From one cocycle to two independently shifted pulses

Let $\alpha_s=\operatorname{Ad}_{U_B(s)}$, with
$\operatorname{Ad}_U(X)=UXU^\dagger$. Set $W_X(t)=U_X(t)U_B(-t)$
for $X=ABC,AB,BC$ and abbreviate these as $W,F,G$. Each satisfies
$W(s+t)=W(s)\alpha_s(W(t))$. Section 1 implies $W(t)=F(t)G(t)+O(\sqrt h)$,
including bounded-interval derivatives of any fixed order.

Expand the cocycle identity for $W$ with this substitution. The two
products are $F(s)\alpha_s(F(t))G(s)\alpha_s(G(t))$ and
$F(s)G(s)\alpha_s(F(t))\alpha_s(G(t))$. Cancel the outer factors
and apply $\alpha_{-s}$ to obtain

$$
[F(t),G(-s)^\dagger]=O(\sqrt h).
$$

The estimate holds for all fixed mixed derivatives on a fixed box.
All exact unitaries involved have uniformly bounded derivatives
because their generators have bounded logarithms. Multiplying by
$G(-s)$ on both sides gives the corresponding commutator with
$G(-s)$. Define

$$
X=K_{AB}-K_B,\qquad Y=K_{BC}-K_B .
$$

By the cocycle identity $iF(r)^\dagger F'(r)=\alpha_r(X)$, and
$iG'(0)=Y$. The product rule therefore bounds
$H(r)=[\alpha_r(X),Y]$ and its fixed-order derivatives at zero by
$O(\sqrt h)$. If $X$ or $Y$ commutes with $K_B$, the norm of $H(r)$
equals that of $H(0)$ for every $r$.

For general $B$ let $\beta_i$ be the eigenvalues of $\log\rho_B$,
with repetitions and a fixed eigenbasis. In $B$ blocks,

$$
H_{ik}(r)=\sum_j e^{ir(\beta_i-\beta_j)} X_{ij}Y_{jk}
                 -e^{ir(\beta_j-\beta_k)} Y_{ij}X_{jk},
$$

where both terms are summed. For $i=k$ the $j=i$ terms cancel
since $X_{ii}$ acts on $A$ and $Y_{ii}$ on $C$. For $i\ne k$ the
two lists of frequencies share the endpoints $0,\beta_i-\beta_k$.
If these coincide, each list already has a repeated zero. Thus
there are at most $2n-2$ distinct frequencies in either case.

Write one block as $\sum_\lambda e^{ir\lambda}M_\lambda$.
The moments $\sum_\lambda\lambda^k M_\lambda$ through degree
$2n-3$ are $O(\sqrt h)$ by the derivative estimate. Interpolate
$e^{irx}$ at the distinct frequencies with the Newton polynomial.
Its order-$k$ divided differences have magnitude at most $|r|^k/k!$
by integrating the derivative on the standard simplex. The nodes
are bounded, so expanding the Newton products gives monomial
coefficients $O((1+|r|)^{2n-3})$, even for nearly coinciding nodes.
Substituting the polynomial into the block and using the moment
bounds proves

$$
\|H(r)\|\le C(1+|r|)^{2n-3}\sqrt h .
$$

## 3 · Sorting the word

Move all $B$ rotations to the right using $U_{AB}(t)=F(t)U_B(t)$
and likewise for $BC$. Each remaining factor is $\alpha_r(F(t))$
or $\alpha_r(G(t))$ with shift given by the signed pulse sum to
its left in the original product. Its path from the identity has
right generator $\alpha_{r+u}(X)$ or $\alpha_{r+u}(Y)$ for $u$
between 0 and $t$. All shifted parameters have magnitude at most $L$.
Any cross commutator of these generators is a unitary conjugate
of $H$ at a difference of shifts of magnitude at most $2L$.

If two unitary paths starting at identity have right generators
whose cross commutators have norm at most $b$, interchanging the
endpoints costs at most $b|st|$ in operator norm. Indeed conjugating
a fixed generator of one path by the second and differentiating
bounds its change by $b|t|$. Repeat for the first path with the
second endpoint fixed. This proof also covers signed parameters.

Sort the $AB$ factors to the left of the $BC$ factors, retaining
the original shifts. Each cross pair passes at most once. The
operator error is bounded by $C L_A L_C(1+L)^{2n-3}\sqrt h$.
In the sorted product the $BC$ actions and rightmost $B$ rotation
occur first. The subsequent $AB$ operations leave the receiver
marginal unchanged. For each input, trace distance from the sorted
output is at most the unitary norm error, by purification and
contraction under partial trace. Apply the triangle inequality
to the two inputs and absorb a factor two into $C$.

## 4 · Sharpness and a failure under one changed assumption

**Central overlap.** On three qubits put $P=\mathrm{SWAP}_{AB}$,
$Q=\mathrm{SWAP}_{BC}$, $S=\mathrm{SWAP}_{AC}$ and take small $u>0$,

$$
8\rho=I+u(P+Q-I)+v(S-I/2),\qquad v=u^2/2 .
$$

These states approach $I/8$. The $B$ marginal is $I/2$. The $AB$
marginal times four is $(1-u/2)I+uP$, and likewise for $BC$.
Up to phases the pulses are $\exp(i\gamma sP),\exp(i\gamma tQ)$
with $\gamma=\operatorname{atanh}(u/(1-u/2))$.

The eigenvalues of $8\rho$ are $x=1+u+v/2$, $y=1-2u+v/2$,
$z=1-3v/2$ with multiplicities $4,2,2$. On the symmetric subspace
all swaps equal identity. On its complement $P+Q+S=0$ by the
vanishing three-qubit antisymmetrizer and the symmetric projector
formula. Split there by $S=\pm1$. For $f(x)=x\log x$ this gives

$$
h=\frac{4f(x)+2f(y)+2f(z)}8-
\frac{3f(1+u/2)+f(1-3u/2)}2
=\frac{u^4}{16}+O(u^5).
$$

Use $A=|0\rangle$ versus $|1\rangle$, $B=|+\rangle$ and
$C=|0\rangle$. Apply $AB$ then $BC$. With $\alpha=\gamma s$ and
$\beta=\gamma t$, the output trace distance is

$$
|\sin\alpha\sin\beta|\sqrt{1-\sin^2\alpha\cos^2\beta}.
$$

Indeed the second marginal after a partial swap of angle $\alpha$
on inputs $a,b$ is $\cos^2\alpha\, b+\sin^2\alpha\,a+
i\cos\alpha\sin\alpha[a,b]$. Apply this twice and take the
positive eigenvalue of the traceless output difference.
At fixed nonzero $s,t$ this achieves $(4|st|+o(1))\sqrt h$.
At $\alpha=\beta=\pi/2$ two swaps transfer any input from $A$
to $C$ at $L=\pi/\gamma=\Theta(h^{-1/4})$.

**Remove centrality.** Use Pauli matrices on the indicated qubits,

$$
8\rho=I+u(X_B+Z_AZ_B+Z_BZ_C)+u^2 Z_A Z_C .
$$

Again the spectral floor can be fixed near $u=0$. Conditioning on
the two outer $Z$ signs gives the eigenvalues of $8\rho$ as
$1+u^2\pm\sqrt5 u$ and $1-u^2\pm u$, each twice. Both pair spectra
times four are $1\pm\sqrt2u$, each twice, and the $B$ spectrum times
two is $1\pm u$. For $g(a,b)=[f(1+a+b)+f(1+a-b)]/2$,

$$
h=\frac{g(u^2,\sqrt5u)+g(-u^2,u)}2
-2g(0,\sqrt2u)+g(0,u)=u^6/10+O(u^8).
$$

The pair operations rotate $B$ conditional on the neighboring
$Z$ sign by $V_\pm(\theta)=\exp(i\theta(X\pm Z)/\sqrt2)$ up to
a common phase, with angle equal to pulse parameter times
$\operatorname{atanh}(\sqrt2u)$. Take the same two $A$ inputs
and start $B,C$ both in $|+\rangle$. An $AB$ pulse at angle $\pi/2$
sets $B$ to the corresponding $Z$ eigenstate up to phase.
A $BC$ pulse at $\theta=\pi/4$ leaves equal diagonal probabilities
on $C$ and off-diagonal entry
$\langle V_-^\dagger V_+\rangle_B/2$. Since the $Z$ coefficient
of $V_-^\dagger V_+$ is $i\sqrt2\sin\theta\cos\theta$, the two
outputs have trace distance $1/\sqrt2$ at $L=\Theta(h^{-1/6})$.

**Perfect classical signal at the same power.** Use six signed
pulses. On the $(+,-)$ sector of the outer $Z$ signs, put
$M=(X+Z)/\sqrt2$, $N=(X-Z)/\sqrt2$ on $B$. A rotation generated
by $M$ denotes an $AB$ pulse and one by $N$ a $BC$ pulse. Choose

$$
T=e^{i\pi M/4}e^{-i\pi N/8},\quad
G=e^{i\pi M/2}e^{-i\pi N/2},\quad
U=TGT^\dagger .
$$

Here $G=MN=iY$. Conjugating $Y$ by the second factor of $T$ gives
$(Y+M)/\sqrt2$, and the first maps this to $(N+M)/\sqrt2=X$.
Thus $U=iX$. On $(-,+)$ both axes are conjugated by $X$, leaving
the same answer. On equal signs the two axes coincide and $G=I$.
Up to the common pulse phase this implements
$\operatorname{diag}(1,i,i,1)$ on $AC$ for $B=|+\rangle$ and
restores that $B$ state. The same two inputs now yield orthogonal
$C$ states at total length $7\pi/(4\operatorname{atanh}(\sqrt2u))$.
The entire word commutes with both outer $Z$ operators, precluding
arbitrary qubit transfer.

Hence even a uniformly faithful qubit family can violate the
central-overlap exponent. Both examples disprove a vanishing
signal guarantee based on $h$ alone without a length budget.

## Limits, literature and next experiment

[Reproduction](../simulations/modular_route.py) covers the two
finite controls. No simulation or Lean check proves the all-word
estimate. The exact Markov case also follows from the block
decomposition of [Hayden et al.](https://arxiv.org/abs/quant-ph/0304007).
[Recovery fidelity](https://arxiv.org/abs/1410.0664) addresses
reconstruction of the reference. The modular commutator in
[Kim et al.](https://arxiv.org/abs/2110.06932) is an expectation,
while the present test concerns the action of pulses on independent
messages. [Yang](https://arxiv.org/abs/2609.09019) also links
approximate Markov structure to modular dynamics in a topological
setting (abstract comparison). The signed-word bound and sharp
qubit contrast exponents are candidates for independent review.
No priority claim.

Next test a growing overlap or a vanishing spectral floor, and
charge the clock that chooses or realizes a long word. A fixed
modular parameter budget has no automatic conversion to laboratory
energy, elapsed time or distance. These experiments select no
translation group or spatial dimension.
