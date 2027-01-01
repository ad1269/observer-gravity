# T98 · Read both home slots to separate range from internal exchange

**R1o × R3o × P09d.17 under [A101](../assumptions/).** In the [T97](moving-exchange.md) model the same excitation carries a timing record and affects the field. At a single fixed sampling rate the two-level return alone can be ambiguous [even without the field](return-clock.md). Change the accessible record. Read the outgoing home slot as well as the returning one, on separate outcomes of the same inspection. The limiting ratio of the two clock probabilities gives disjoint bands for distances one and two. It also separates two couplings of motion left free by T97. The price is a rapidly vanishing yield.

## A clock that participates in the interaction

Use the complete T97 internal coupling $V=\gamma h$, $U=I$, $0\le\gamma\le .12$. In the example $\gamma=.1195633066$. Include the kinetic factor $1+\xi(Z_x+Z_y)/2,\ 0\le\xi<1$ per rail edge, positive exchange weights, arbitrary bounded scalar slot potentials diagonal in storage, and the transverse quantum field. Launch in internal $A$, slot 0, all four field spins in $X=+1$. The single independent inspection time has density $\lambda e^{-\lambda t}$ as in T95. No scheduled pulses occur. Record incoming-home slot 4, outgoing-home slot 0, or elsewhere. At home read $A,B,AB$. Define

$$
 R_\lambda=\frac{\Pr(B\mid p=4)}{\Pr(B\mid p=0)}.
$$

The denominator is a physical early home observation. It includes paths that leave and return on the outgoing rail. It is not an external timestamp. The numerator counts the singly occupied reference configuration only. Both joint probabilities, every other sector and all missed returns participate in normalization.

Let the target be $d$ contacts away, $r=2d+1$ the minimum rail steps to the receiving slot. For each field string $z$, let $w_\pi(z)$ be the product of the positive kinetic weights on a shortest path $\pi$ from 0 to 4. Set
$$
 A(z)=\sum_\pi w_\pi(z),\qquad
 B(z)=\sum_\pi w_\pi(z)\frac{1}{r+1}
            \sum_{p\ {\rm along}\ \pi}(1+\gamma z_{x(p)}).
$$
Count each successive slot including both sides of the turn. Use $\mathbb E$ for the uniform average over strings.

**Limit theorem.**
$$
 \boxed{\lim_{\lambda\to\infty} R_\lambda
 = (r+1)(2r+1)\frac{\mathbb E B^2}{(1+\gamma^2)\mathbb E A^2}.}
$$

**Proof.** Expand $e^{-itH}$ on the launch state. In the first nonzero amplitude at slot 4, every factor must move the carrier. No field flip fits. At order $r+1$ a final $B$ requires precisely one $j$ exchange, insertable at each of the $r+1$ slots along each shortest path. This precludes field flips and the extra reaction at this order. Thus the magnitudes of the leading coefficients are $A(z)/r!$ and $|j| B(z)/r!$ respectively, before multiplying by the input field amplitude. Measuring only the slot and occupation sums **squares** over the distinct field strings. All the matrices and this preparation are real, so no odd powers occur in these probabilities. The exponential sampling moment of $t^n$ is $n!/\lambda^n$. Hence

$$
\begin{aligned}
 \Pr(4)&=\binom{2r}{r}\mathbb E A^2\,\lambda^{-2r}+O(\lambda^{-2r-2}),\\
 \Pr(4,B)&=\frac{(2r+2)!}{(r!)^2}j^2\mathbb E B^2\,\lambda^{-2r-2}
                +O(\lambda^{-2r-4}),\\
 \Pr(0,B)&=2j^2(1+\gamma^2)\lambda^{-2}+O(\lambda^{-4}),\qquad
 \Pr(0)=1+O(\lambda^{-2}).
\end{aligned}
$$

This proves the formula and an $O(\lambda^{-2})$ correction for fixed parameters. No approximation to field evolution was made in the underlying Hamiltonian. In particular only the first coefficients behave as a frozen-field average.

By positivity, $(1-\gamma)A\le B\le(1+\gamma)A$ pointwise. The two limiting bands at the example gain are

| Distance | Rail steps | Lower | Upper |
|---|---:|---:|---:|
| One | 3 | 21.399 | 34.601 |
| Two | 5 | 50.440 | 81.560 |

The near band stays below 35 and the far band above 50 throughout the stated gain range. [Lean](../formal-proofs/ObserverGravity/MovingExchange.lean) checks this scalar separation after rescaling. The detector and exchange rates cancel from the limit. Reaching that regime requires changing or bounding the inspection rate relative to the other rates. A single arbitrary unknown setting does not certify it. Negative hopping phases, new shortcuts, direct clock flips on a hop, storage-dependent transport, a vanishing exchange, or uncontrolled duration laws can invalidate the inference.

## The kinetic coupling is measurable

For a neighbor the only shortest path visits contacts $0,1,1,0$ up to reversal of orientation. Ordinary scalar weights factor out. Define $a=(1+\xi)^6$, $b=(1-\xi)^6$, $m=2(1+\xi^2)$. The four equally likely local field signs give
$$
 R_\infty=28\frac{a(1+\gamma)^2+b(1-\gamma)^2+m}
                  {(1+\gamma^2)(a+b+m)} .
$$
For $0<\gamma\le .12$ this is strictly increasing on $[0,1)$. Indeed $a/m$ strictly increases and $b/m$ strictly decreases by logarithmic differentiation. The former weight multiplies the highest reading and the latter the lowest. Thus one known nonzero $\gamma$ and an ideal limiting measurement on a near turn identify $\xi$ in this family. The dynamics permits both zero and equal kinetic gain. **Measurability alone selects neither.**

## Finite trial costs

Using T97 at unit rail weights and zero additional load, the [simulation](../simulations/clock_ratio.py) gives

| Turn | $\xi$ | $R_1$ | $R_{10}$ | $R_{40}$ | Limit | $\Pr_{10}(4,B)$ |
|---|---:|---:|---:|---:|---:|---:|
| Near | 0 | 6.168 | 24.819 | 27.590 | 27.803 | $1.60\,10^{-7}$ |
| Near | $\gamma$ | 6.129 | 25.890 | 29.759 | 30.044 | $1.78\,10^{-7}$ |
| Near | .35 | 7.090 | 24.984 | 31.962 | 32.607 | $2.50\,10^{-7}$ |
| Far | 0 | 11.924 | 63.189 | 65.225 | 65.328 | $7.58\,10^{-9}$ |
| Far | $\gamma$ | 11.747 | 66.837 | 70.640 | 70.366 | $9.46\,10^{-9}$ |
| Far | .35 | 12.224 | 64.844 | 76.568 | 76.458 | $1.86\,10^{-8}$ |

Even monotonicity in $\xi$ fails at some finite rates. The far equal-gain trial needs about $1.06\times10^8$ launches **per** joint success at rate 10. Relative statistical precision of order 10% in that rare count alone costs about 100 successes. At rate 40 its probability falls to $1.19\times10^{-15}$. The limit is primarily an identifiability result. Two output channels suffice for the ratio, but a detector bath, a controlled family of rates, a phase-coherent launch, the loaded graph architecture and a comparison across trials remain resources. The interaction count leaves proper length and propagation velocity undetermined.

**Verification.** Run **python3 check.py clock_ratio**. The code uses full 384-state spectral sums at rates 1 and 10, Gauss–Laguerre integration at rates 10 and above, and direct powers of $H$ for the leading coefficients. At 40, 100 and 1000, the independent series through order 64 projects each amplitude before squaring to resolve tiny probabilities. For spectral width $W<\lambda$ the absolute tail per probability is bounded by $(W/\lambda)^{65}/(1-W/\lambda)$ via the Hilbert–Schmidt commutator norm with a pure input and rank-one output, or the operator norm on any unit projection after centering $H$. Numerical width and roundoff are separate from the analytic tail. At rate 10 the ratios agree with quadrature within $10^{-4}$. At 1000 the series matches the limiting ratios to relative error below $10^{-4}$. Small ratios of rare events should not be estimated by cancellation of order-one spectral terms.

For precedents see the [short-time walk expansion](https://arxiv.org/abs/1905.03914) and [T95](return-clock.md). The specific loaded two-slot ratio and kinetic inverse are proposed for review. The next test is to constrain the kinetic coupling by an actual exchange with an internal store at the same spatial support, while replacing the rapid sampling law with a finite physical capture mechanism.
