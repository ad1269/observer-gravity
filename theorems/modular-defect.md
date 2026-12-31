# T40 · When does conditional independence limit modular transport?

**R1/R3 · [A43](../assumptions/).** Fix a faithful finite state $\rho$ on three factors $A,B,C$. Supply access to its marginal modular unitaries and inverses, with the reference state held fixed under probing. The letters label subsystems. No physical time, spatial length or Hamiltonian is given. Natural logs give nats and the pulse parameter $t$ is dimensionless.

**Question.** Must small conditional mutual information $I=I(A:C\mid B)$ make $A$ unable to signal to $C$ through the two overlapping modular operations with the inverse overlap pulse of §1? For fixed dimension and fixed pulse parameter the answer is yes on probes dominated by the reference state with a uniform constant. It fails for general probes, even with three qubits. Infinitesimal response also needs bandwidth control. The powers of the information and bandwidth in the bound below are separately sharp at fixed dimension.

## 1 · A test on a receiver

Write $K_X=-\log\rho_X$, with identities on absent factors. Compare two orders, acting from the right,

$$
U(t)=\rho_{AB}^{it}\rho_B^{-it}\rho_{BC}^{it},\qquad
V(t)=\rho_{BC}^{it}\rho_B^{-it}\rho_{AB}^{it},\qquad D(t)=U(t)-V(t).
$$

The inverse middle operation compensates for counting the overlap twice. This is a specified control protocol. It reduces to the bare order comparison up to a phase for maximally mixed $B$. Define

$$
F=[K_{AB}-K_B,K_{BC}-K_B],\qquad D(t)=-t^2 F+O(t^3).
$$

The difference between $F$ and $[K_{AB},K_{BC}]$ consists of terms supported on $AB$ or $BC$ alone. For any operators $X_A,Z_C$, the double commutator $[[F,X_A],Z_C]$ is unchanged by those terms. This is an infinitesimal statement. The two finite protocols with and without compensation can differ.

The raw commutator can be nonzero at exact conditional independence. Take $\rho=(1+0.4X_AX_B+0.3Z_B)/4\otimes 1_C/2$ with Pauli matrices. Then $K_{BC}=K_B+\mathrm{const}$ and the $X_AX_B$ term in $K_{AB}$ fails to commute with $K_B$. Here $F=0$.

Let $\|T\|_\rho=\|T\sqrt\rho\|_2$ with the Hilbert–Schmidt norm. For a probe $\tau\le\kappa\rho$, the trace distance between its two outputs, even with an untouched purifying reference, is at most $\sqrt\kappa\|D(t)\|_\rho$. Indeed the distance between normalized pure states is at most their vector separation and discarding subsystems cannot increase trace distance. The operator inequality bounds the squared vector separation.

Take two message probes with the same $BC$ marginal, each satisfying that domination. Their outputs on $C$ under $U$ are identical, since $BC$ acts first and all later actions miss $C$. Therefore their **bit contrast** under $V$, measured by trace distance on $C$, obeys

$$
\delta_C\le 2\sqrt\kappa\,\|D(t)\|_\rho.
$$

This compares interventions, with the same three gates on both messages. The gate order and parameter are supplied, so this test cannot establish autonomous clock evolution.

## 2 · An integrated bound from data processing

Use the modular-flow part of [Yang's conditional mutual information decomposition](https://arxiv.org/abs/2609.33815), Eq. (V.2), also developed in [arXiv:2609.09019](https://arxiv.org/abs/2609.09019). In our conventions, for $W=U$ or $V$,

$$
\int_{\mathbb R} w(t)\|\rho^{it}-W(t)\|_\rho^2\,dt\le I,\qquad
w(t)=\frac{\pi}{2\sinh^2(\pi t)}.
$$

The singularity cancels in the integrand. Subtract the two comparisons and square to get $\int w\|D\|_\rho^2\le 4I$.

**Independent verification of the normalization.** Put $\sigma=1_A\otimes\rho_{BC}$, $\rho_0=\rho_{AB}$, $\sigma_0=1_A\otimes\rho_B$. On matrix Hilbert spaces let $\Delta X=\sigma X\rho^{-1}$ and similarly $\Delta_0$. Set $\xi=\sqrt{\rho_0}$ and $J(X\xi)=(X\otimes1_C)\sqrt\rho$. Direct partial traces give $J^*J=1$ and $J^*\Delta J=\Delta_0$. Write

$$
r(s)=(\Delta+s)^{-1}J\xi-J(\Delta_0+s)^{-1}\xi.
$$

The expectation of $-\log\Delta$ in $J\xi$ minus that of $-\log\Delta_0$ in $\xi$ equals $I=S(AB)+S(BC)-S(B)-S(ABC)$. The log integral and completion of the square give

$$
I=\int_0^\infty\langle r(s),(\Delta+s)r(s)\rangle ds
\ge\int_0^\infty s\|r(s)\|_2^2 ds.
$$

See [Carlen and Vershynina](https://arxiv.org/abs/1710.02409), Lemma 2.1 and Eqs. (2.8–2.9). Substitute $s=e^x$ and Fourier transform $e^x r(e^x)$. For $t\ne0$,

$$
\int_0^\infty s^{it}r(s)\,ds=
\frac{i\pi}{\sinh\pi t}(\Delta^{it}J-J\Delta_0^{it})\xi .
$$

This follows from the scalar beta integral for differences of resolvents by continuation from $-1<\operatorname{Re}z<0$ to $z=it$. The leading $1/s$ cancels, giving absolute convergence there. Multiplication on the left by $\sigma^{-it}$ turns the vector in parentheses acting on $\xi$ into $(\rho^{-it}-V(-t))\sqrt\rho$. Plancherel with factor $1/(2\pi)$ proves the displayed weight. Exchange $A,C$ for $U$.

## 3 · From an average to one pulse and its second derivative

Let $E$ be the span of the distinct exponentials in the marginal products, allowing all sums of marginal log eigenvalues with signs $+,-,+$. Its dimension $N$ is at most $d_{AB}d_Bd_{BC}$ for factor dimensions $d_X$. Let $\Omega$ bound the absolute values of their frequencies. Scalar phases common to the two paths may be removed as long as the same frequencies are adjusted accordingly. Use the full set for the examples below.

**Pointwise bound.** For every $h>0$,

$$
\boxed{\|D(t)\|_\rho^2\le\frac{4NI}{h\,w(|t|+h)}}.
$$

For an orthonormal basis $\phi_j$ of $E$ on $[0,h]$, some $x_*\in[0,h]$ has $\sum_j|\phi_j(x_*)|^2\le N/h$ by averaging. Expand $f(t+x-x_*)$ in this basis, where $f(s)=D(s)\sqrt\rho$. Translations preserve $E$ componentwise. Evaluation at $x_*$ and Cauchy–Schwarz bound the squared norm by $N/h$ times the integral of $\|f\|_2^2$ on $[t-h,t+h]$. Apply §2. This gives a finite-pulse estimate independent of spectral floors. It deteriorates for large $|t|$ or many frequencies.

**Bandwidth bound.** Let $u=\max(1,\Omega)$ and $\beta=2\pi+u$. Then

$$
\boxed{\|F\|_\rho^2\le\frac{8\pi N\beta}{e u^2}
\big(\Omega+\beta\sqrt{N/2}\big)^4 I .}
$$

Equip $E$ with the measure $\mu(s)ds=e^{-\beta|s|}ds$. Triangularize differentiation $T$ by orthonormalizing the exponentials in sequence. Each initial span is invariant, and the diagonal entries are the imaginary frequencies. By integration by parts, $(T+T^*)/2$ is the compression of multiplication by $(\beta/2)\operatorname{sign}s$. The squared Frobenius norm of the strict upper part of $T$ is twice that of this Hermitian part, hence at most $N\beta^2/2$. Thus $\|T\|\le\Omega+\beta\sqrt{N/2}$.

Now $w(s)\ge e^{-2\pi|s|}/(2\pi s^2)\ge e^2u^2\mu(s)/(8\pi)$ by minimizing $e^{u|s|}/s^2$. Apply the evaluation argument to $f''$ at zero with $h=1/\beta$. The unweighted integral there costs at most $e$ times the weighted norm squared. Hence

$$
4\|F\|_\rho^2=\|f''(0)\|_2^2\le e N\beta\|T\|^4\int\mu(s)\|f(s)\|_2^2ds .
$$

Substitution yields the claim. At fixed $N$ this is $\|F\|_\rho=O_N(u^{3/2}\sqrt I)$. A joint floor $\rho\ge\lambda 1$ gives $\Omega\le3\log(1/\lambda)$ and $\|F\|_\infty\le\|F\|_\rho/\sqrt\lambda$. Double commutation with endpoint contractions then costs at most $4\|F\|_\infty$.

**Fixed-floor sharpness.** Take $\rho=(1+aX_AX_B+qZ_B Z_C)/8$ at fixed $0<a<1$ and small $q$. The strings anticommute. Write $H(x)$ for binary entropy at $(1+x)/2$. Direct diagonalization gives

$$
I=H(a)+H(q)-H(\sqrt{a^2+q^2})-\log 2
=\tfrac12(\operatorname{atanh}(a)/a-1)q^2+O(q^4).
$$

The norm $\|F\|_\rho=2\operatorname{atanh}(a)|\operatorname{atanh}(q)|$ is linear to leading order. Also $\|D(t)\|_\rho=2|\sin(t\operatorname{atanh}a)\sin(t\operatorname{atanh}q)|$. A generic fixed nonzero pulse therefore attains the square-root power as well.

## 4 · Three-qubit counterexamples and the sharp bandwidth cost

For $0<p,a,b<1$ use a classical flag $A$ and two qubits $B,C$,

$$
\rho=(1-p)P_0^A\otimes\frac{1+aX_B X_C}{4}
+pP_1^A\otimes\frac{1+bZ_B}{4}.
$$

Identities on $C$ are implicit. Set $r^2=(1-p)^2a^2+p^2 b^2$, $z=\operatorname{atanh} b$, $y=\operatorname{atanh}(pb)$ and $g=(1-p)a\operatorname{atanh}(r)/r$. Computing the spectra and removing terms in $K_{AB}$ acting only on the flag gives

$$
I=H(r)-H(pb)+(1-p)(\log2-H(a)),\quad
F=2i g(zP_1^A-y)Y_B X_C,\quad
\|F\|_\rho=2g\sqrt{(1-p)y^2+p(z-y)^2}.
$$

This commutator can have zero expectation and large action simultaneously. Three limits as $p\downarrow0$ separate the issues.

* **Rare message.** Take $a=1/2$, $b=4/5$ and $t=\pi/(4\operatorname{atanh}a)$. Here $I\sim-p\log(1-a^2)/2$. Prepare $|j,+,0\rangle$, $j=0,1$, with $X|+\rangle=|+\rangle$. In $V$ the first two factors applied to the probe act on $B$ as $\exp[it(jz-y)Z_B]$ up to a phase. Since $z=2\operatorname{atanh}a$, this leaves $B$ approaching opposite $X$ eigenstates. The final gate tends up to phase to $\exp(i\pi X_BX_C/4)$, giving orthogonal receiver states. Thus $\delta_C\to1$. Under $U$ the receiver cannot distinguish the messages. The rare preparation has probability $p/4$ by projecting all three factors, requiring $4/p$ independent trials on average. Its domination constant must be at least $4/p$ by testing the same projector. An active writer could instead set the flag directly but would still probe an atypical sector. No assertion of a universal preparation cost is made.
* **Unbounded derivative.** Keep $a=1/2$ and set $b=\tanh(1/p)$. The same information asymptotic holds while $\|F\|_\rho\sim2\operatorname{atanh}(a)/\sqrt p$. The corrected commutator can diverge even on the reference state as the integrated finite-pulse discrepancy tends to zero.
* **Sharp bandwidth power.** Take $a=b=1-p$, $L=\log(1/p)$. Then $1-r=2p+O(p^2)$ and the binary entropy formula gives $I\sim pL/2$. Both $g,z\sim L/2$, so $\|F\|_\rho\sim L^2\sqrt p/2$. The log eigenvalues have size $O(L)$ and the frequency span is at least $2z$ by varying the $AB$ eigenvalue alone in the full set. Thus the ratio $\|F\|_\rho/\sqrt I$ grows as $L^{3/2}/\sqrt2$. No smaller uniform power of bandwidth works, even at fixed dimension.

## 5 · Checks and limitations

Run **python check.py modular_defect**. [Source](../simulations/modular_defect.py) uses three complex Gaussian matrix samples with seed 1977 and a positive identity shift. For the first sample the modular integral for $V$ and the independent resolvent integral both gave 0.0562797977 versus total $I=0.1916729337$. The quadratures truncate to $|t|\le10$ and $|\log s|\le50$, with comparison tolerance $3\times10^{-9}$. They are numerical checks. The proofs use full integrals.

At $p=1/2048$ the rare example gives $I=0.000070188$, weighted order integral 0.000017180 and receiver bit contrast 0.99999951. The diverging example evaluates $z=1/p$ directly to avoid a rounded log of zero. The bandwidth check uses 100 decimal digits down to $p=e^{-128}$. At that point the normalized ratio $\|F\|_\rho/(L^{3/2}\sqrt I)$ is 0.71395. All figures concern calibrated, ideal pulses. The probe comparison uses three modular gates per path and a binary receiver. Realizing these gates, measuring the marginal spectra, preparing fresh copies and enforcing the order are additional inputs.

[Kim, Shi, Kato and Albert](https://arxiv.org/abs/2110.10400) study the expectation of the modular commutator. The Yang bounds on modular-flow mismatch and on the additive Markov defect have direct bearing here. The second derivative of the difference of orders is a different operator from that additive defect. The finite-frequency estimates, their sharp powers and the explicit signaling family are results for review. No priority claim. No part of the operator or Fourier analysis here is formalized in Lean. No spatial topology, metric or law of time evolution follows from these inequalities.
