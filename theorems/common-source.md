# T88 · Two heads from one local parent

**R1m under [A91](../assumptions/).** Can a local source reproduce the sign coherence of the specially prepared incoming pair of [T84](local-clock.md) just by moving the launch farther from the contact? **No.** We construct a static launcher. Its conversion probabilities approach the propagating prediction for its own broad spectrum, yet at fixed angular acceptance the two signs become equiprobable. A narrower acceptance restores contrast at a cost in detections. A single outgoing mode admits an explicit finite-time error bound.

## 1 · The resource at launch

Use the entire T84 loaded block, including breakup, two distinguishable heads and its local Hadamard contact with $\lambda=.14$. Identify a **physical crossover** of the two guides, first address 0 and second address $d>0$. The two guides still have the usual T84 meeting interaction at equal addresses. No further source junctions are needed. Thus there is one extra adjacency in the apparatus graph. A site-local source on the original unmodified graph is a stronger problem.

Write $s_L$ for the configuration with the two heads at these launch slots and A on the first, $s_R$ for A on the second. Define $s=(s_L+s_R)/\sqrt2$. Extend the Hamiltonian by a decoupled parent $p$ at the junction. Swap $p$ and $s$ by the reflection $U=I-|p-s\rangle\langle p-s|$ and **build the static Hamiltonian** $\widetilde H=U(H\oplus H_p)U^\dagger$. Start in just $p$. The entire future is $Ue^{-iHt}s$, so the tagged signal is unchanged from launching $s$ directly. There is no conversion pulse or mirror schedule. Relabeling by $U$ changes couplings near the source, including returns. Its restriction to the incident subspace is essential. It acts identically on tagged exits. This construction consumes one preloaded parent and **engineers** its coherent branching.

One can specify the exchange on the finite source patch with both heads present (or a parent in their place) and no other excitations there, extended by identity on orthogonal local configurations. In the one-load sector an allowed source configuration accounts for the entire load, so extra particles cannot hide outside the patch when it fires. The parent replaces the requisite particles and any conserved internal charges. Conjugating changes only terms touching the patch. This is a bounded-range many-body interaction on the augmented graph. Neither its synthesis by two-body couplings nor the source readiness follows from T84.

For a timing test use **one** device and two calibrated preparations. In the separate incident dynamics let $H_1$ be the generator of the first copy, including its dressing when loaded. The targets are $s$ and $s_\tau=e^{-iH_1\tau}s$, $\tau=\pi/.93$. For the latter first restrict $H_1$ to the 64 slots on either side of 0 with hard walls. The change of vector norm is at most $(5\tau)^{65}/65!<8\times10^{-12}$. Indeed onsite reactions do not increase the maximum displacement, hopping increases it by at most one and has norm at most $2(t_B+t_C+u)=5$. Iterating the Duhamel estimate on successive exterior shells bounds the amplitude reaching shell 64 by $(5t)^{64}/64!$, and one further integration bounds the omitted edge. Swap a two-level parent subspace isometrically with the span of the two truncated targets. Use two parent states with **the targets' own Gram matrix**. This is an ordinary block swap after orthonormalization and preserves the same Hamiltonian across trials. The patch size is fixed as $d$ grows.

This compares two **encoded** relative ages. The calibrated source already contains their distinguishability. It does not generate the delay from an unknown waiting time, nor explain why time advances. The zero-delay launch alone needs just the crossover. Equal priors and a fresh parent each trial are assumed.

## 2 · Finite launch versus incoming scattering

Use total guide label $P$ and loaded label $q$. Momentum is used in the calculation after undoing the fixed source dressing. A point launch has broad $P$. In T84 notation set
$$
 F(q)=D(q,E-a(P-q)),\quad R_n=\int_{-\pi}^{\pi}\frac{dq}{2\pi}
 \frac{e^{inq}}{F(q;E+i0)},\quad G=R_0,\quad \rho=-\operatorname{Im}J/\pi.
$$
The outgoing amplitudes in the normalized contact direction of the two sign channels, with measure $dP\,dE/(2\pi)$, are
$$
 A_\pm=\frac{\lambda\sqrt{\rho}}{2(1-\lambda^2 GJ)}
 (e^{-iPd} R_d \ \pm R_{-d}).
$$
To see this, apply the adjoint outgoing wave operator to a vector with no tagged component. The first resolvent from the source to the meeting point gives $R_{\pm d}$, including all virtual channels. The contact series is the same as in T84 since the Hadamard times its adjoint is identity. The incident and contact factors each give $1/\sqrt2$. The remaining projection of the outgoing contact vector gives $\sqrt\rho$. The same stationary formula follows from the outgoing Duhamel integral with an Abel regulator. Unused continuum, persistent bound components, other energies and wrong-way incidence are all included in $1-p_+-p_-$. Counting only the bound spectral weight as the launch would overstate performance.

For simple shell roots $r$ the smooth remainder is
$$
 B(q)=1/F(q)-\sum_r\frac{\cot((q-r)/2)}{2 F'(r)} .
$$
For $n\ne0$ the exact integral is
$$
 R_n=\int B(q)e^{inq}\frac{dq}{2\pi}
       -i\sum_{nF'(r)<0} \frac{e^{inr}}{|F'(r)|} .
$$
This uses the principal-value cotangent coefficient $i\,\mathrm{sgn}(n)/2$ and the outgoing delta function. For $n=0$ subtract half the imaginary weight at every root. For an analytic multiplier in the numerator subtract each pole with the multiplier evaluated at its root. Each smooth Fourier remainder tends to zero faster than every inverse power of $d$ on a compact regular window, by repeated integration by parts. Retaining just the residues reproduces the T84 incoming calculation **with the point source spectrum**. In particular for either arm $|b'-a'|/|F'|^2=Z/|F'|$, giving precisely its incident weight after changing from $E$ to $q$.

For $s_\tau$ multiply the $R_{-d}$ integrand by $e^{-ia(P-q)\tau}$ exactly. Multiply the $R_d$ integrand by $e^{-i[E-a(P-q)]\tau}$ up to a tiny additive error. For the loaded Hamiltonian $K$ in that arm, subtract the phase at $w=E-a(P-q)$ inside $(w-K+i0)^{-1}e^{-iK\tau}$. The remainder is $i\int_0^\tau e^{-iw(\tau-u)}e^{-iKu}du$. After Fourier projection the relative position has to cross $d$ in a combined time $\tau$. Only head hops change that position. Each generator has cross-shell hopping norm at most $.5$ and the two propagate for complementary times. The same shell bound gives $\tau(.5\tau)^d/d!<3\times10^{-128}$ at $d=96$, before the contact prefactor.

## 3 · Why moving the source away can erase the reading

Restrict $|P|\le .1$, $2.95\le E\le2.975$. The output band is open throughout. There are two simple roots $r_+>.1$ and $r_-<-.1$ within $|q|<.6$. Here are details to check regularity. Below breakup the loaded inverse resolvent is
$$
 D(q,e)=-r+g^2\langle R^{-1}\rangle_y,\quad
 r^2=(4-e)^2-2.5-1.5\cos q,\quad
 R^2=(8.25-e-2\cos y)^2-6.5-2.5\cos(q-y).
$$
It increases with $e$ and decreases with $|q|$ for $0<|q|<\pi$. The latter sign follows by pairing positive and negative $q-y$ in the derivative of the average. For $|q|\le .1$, $F\ge D(.1,2.95-a(.2))>.03$. For $|q|\ge .6$, $F\le D(.6,1.975)<-.06$. Between those intervals the signs of the two derivatives reinforce. Also $D(.1,1.90)<-.11$. These loose bounds can be checked by 8,192 equal angular samples as in the code. At the three endpoints the derivative of $1/R$ in $y$ has magnitude below one, so an angular cell error of $g^2 2\pi/8192<.0021$ suffices.

At zero delay the interference term contains the phase $d\Phi$ where
$$
 \Phi(P,E)=r_++r_- -P,\qquad
 \partial_P\Phi(0,E)=\frac{a'(r_+)-b'(r_+)}{a'(r_+)+b'(r_+)}>0 .
$$
Indeed for the positive root at $P=0$, $1.90<b<1.975$, $r/(4-b)<.4$ and $R>3$. Pairing $y$ and $-y$ gives $\langle\sin(q-y)/R^3\rangle\le\sin q/27$ for $.1<q<.6$. Implicit differentiation gives $0<b'(q)\le[.75/(4-b)+1.25g^2(.4)/27]\sin q < .43\sin q < a'(q)$. Thus at every fixed $E$ the phase is real analytic and nonconstant in $P$. Cut out arbitrarily small neighborhoods of its finitely many stationary points and integrate by parts elsewhere. The signed difference vanishes for any fixed aperture here as $d\to\infty$. The total tends to a positive constant. Smooth finite delays do not restore the contrast.

If instead $|P|\le c/d$, rescaling $P$ gives a limiting fringe factor $\mathrm{sinc}(c\,\partial_P\Phi(0,E))$ at each energy, with $\mathrm{sinc}(x)=\sin(x)/x$. At zero delay it tends uniformly to one for small $c$. The accepted probability now scales as $1/d$. The fixed-aperture loss comes from averaging distinguishable recoil phases, not decoherence of an individual momentum mode. A calibrated momentum-dependent correction would be an additional operation.

## 4 · Finite readout with a supplied analyzer

As an alternative to the full aperture, take one normalized outgoing packet per sign. In the narrower window let $E_c=2.9625,\ \delta=.0125$ and specify the wave function along the unit contact direction by
$$
 f(P,E)=C e^{id[-P/2+4.3(E-E_c)]}
 \frac{B_0((E-E_c)/\delta)}{\sqrt{\rho(P,E)}},
 \qquad B_0(x)=(1-x^2)^2\mathbf{1}_{|x|<1}.
$$
Use $|P|\le 1/d$ and $d=96$. The delay $4.3d$ approximately matches the flight time. Use the same two modes on both inputs. The minus overlap vanishes exactly at zero input delay by $P\mapsto-P$, since the two arms exchange and the common $e^{-iPd/2}$ cancels against the detector. A mode projection is stronger than a local sign readout. The full apparatus must supply this reference and coherent access to both outgoing heads.

At a finite deadline $T>4.3d$ compare the actual state to the freely propagated exit mode $e^{-iH_{\rm out}T}f$. The error of this amplitude from its asymptotic value is at most
$$
 \int_T^\infty\|V e^{-iH_{\rm out}t} f\|dt
 \le \frac{\lambda\|B_0''\|_1}
 {\delta\sqrt{\delta\min(1/\rho)\int B_0^2}}\frac{1}{T-4.3d}
 <\frac{2111}{T-4.3d}.
$$
The first inequality follows by differentiating the outgoing wave-operator approximant, since the launch exchange is identity on the output. In the free packet the contact projection multiplies by $\sqrt\rho$ before integrating over energy. It cancels the denominator of the envelope. Integrate twice by parts, using $\|B_0''\|_1=32/(3\sqrt3)$, $\int B_0^2=256/315$ and $\min(1/\rho)\ge\pi\sqrt{(.045\cos .05)^2-.03^2}$. Thus even a conservative deadline $10^9$ gives amplitude error below $2.12\times10^{-6}$ per sign. If the amplitude estimate is $a$ and the norm allowance is $\epsilon$, the probability error is at most $2|a|\epsilon+\epsilon^2$. Sum over both signs to bound the missed probability. These bounds do not include numerical quadrature error. No clock drives the reunion. A deadline and a traveling detector mode still cost resources, and silence without a deadline cannot declare a failure.

## 5 · Reproduction

Run **python3 check.py common_source**. The [calculation](../simulations/common_source.py) imports the T84 resolvents. These are numerical rates per **million** parents in the wider aperture for zero delay.

| Guide separation | Plus | Minus | Propagating plus | Propagating minus |
|---:|---:|---:|---:|---:|
| 1 | 58.968 | .0016 | 62.132 | .0016 |
| 4 | 60.281 | .0230 | 62.110 | .0236 |
| 12 | 61.936 | .211 | 61.923 | .211 |
| 48 | 58.866 | 3.268 | 58.866 | 3.268 |
| 96 | 50.280 | 11.854 | 50.280 | 11.854 |
| 192 | 30.168 | 31.966 | 30.168 | 31.966 |

For $d=96$ and $|P|\le1/96$ the figures per million are

| Analyzer | Delay | Plus | Minus | Miss |
|---|---:|---:|---:|---:|
| Window | 0 | 6.40551 | .01501 | 999993.57948 |
| Window | $\pi/.93$ | .01547 | 6.40505 | 999993.57948 |
| Mode | 0 | 4.35419 | 0 | 999995.64581 |
| Mode | $\pi/.93$ | .00031 | 4.35561 | 999995.64408 |

The first two rows give **99.76% conditional accuracy**, but only **50.00032% total accuracy** with optimal guessing on misses and equal priors. The coherent mode gives 99.996% conditional accuracy at a mean yield of $4.3551\times10^{-6}$. The small windows cost most of the signal. These numbers do not bound the best possible analyzer. A sign gate on a degenerate label can accompany the conversion if the reverse transition applies its adjoint. Projection onto these modes still requires matching that label and retaining no unmodeled which-path mark.

Energy, momentum, internal angle and Fourier grids were changed from $(10,20,32,311)$ to $(16,32,56,503)$ for the wide window and from $(10,20,36,233)$ to $(16,32,48,307)$ for the narrow case. The largest probability change was below $2\times10^{-12}$. These are convergence checks. A separate six-site direct exponential on the **bare** model tests the static parent swap and vanishing minus probability. There is no claim of a certified quadrature or detector construction. Related precedent includes [Childs, Gosset and Webb](https://arxiv.org/abs/1205.3782) on time-independent walk scattering and [Gong and Brumer](https://arxiv.org/abs/1002.1438) on pathway distinguishability. The specific test is the finite-distance sign loss and detector tradeoff on the T84 composite.

**Next falsifier.** Remove the extra launch adjacency. Test whether a bounded local emitter, separated paths and a passive redistribution of the recoil phase restore contrast at nonvanishing yield. Require a local receiver with a finite memory and a certified failure flag. Keep the independent sum setting of T79 open.
