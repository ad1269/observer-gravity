# T55 · Who can distinguish two distant sources?

**Question under [A58](../assumptions/).** [T53](harmonic-binding.md) traced out the whole medium. Does one distant observer see the same distinction? In the three-dimensional harmonic model a fixed detector loses even the monopole. An array with the area of one face can retain a finite contrast in one classical output. Equality of that bit's limiting law at equal energy selects the same binding coefficient. This is a proposed operational criterion. The existence of observers alone does not require it.

## 1 · Access determines the answer

Use a single copy of each T53 coherent ground state, with contacts on a fixed finite support in the stable branch. Take infinite volume and then zero gap on each finite detector set. Finally increase distance $R$. At fixed positive gap the field decays exponentially and these results change. With $G=(J\Delta)^{-1}$ in the bulk,

$$
\alpha_x=b(Gq)_x=\frac{bQ}{4\pi J|x|}+O(|x|^{-2}).
$$

This is the standard simple cubic Green asymptotic, with the random-walk kernel divided by $6J$ ([Lawler and Limic, theorem 4.3.1](https://www.math.uchicago.edu/~lawler/srwbook.pdf)). At a set $M_R$ of $N_R$ sites with distances between $R$ and $2R$, site factorization gives the exact negative log overlap and trace distance

$$
D_R=\tfrac12\sum_{x\in M_R}|\alpha_x-\alpha'_x|^2,\qquad
\mathcal T_R=\sqrt{1-e^{-2D_R}} .
$$

For different $Q$, $D_R=\Theta(N_R/R^2)$ uniformly in the mask. For equal $Q$, $D_R=O(N_R/R^4)$, tending to zero even for a full thick shell. A fixed number of sites loses both distinctions. A full shell $R\le |x|<2R$ has
$D_R=b^2(Q-Q')^2R/(8\pi J^2)+O(1)$ for unequal charges by a radial integral. Thus perfect distinguishing in the limit for unequal charges requires and suffices that $N_R/R^2\to\infty$ in this family. One face retains finite contrast. No claim about a single apparatus accessing an infinite shell follows.

## 2 · One classical bit

Take $M_R=\{(R,i,j): -R\le i,j\le R\}$, unit lattice spacing. Define $I_m=\int_{[-1,1]^2}(1+u^2+v^2)^{-m/2}\,du\,dv$. A local yes/no measurement asks whether the oscillator is in the site vacuum. Combine the answers by OR of the clicks. The probability of no clicks is

$$
p_R=\exp[-\textstyle\sum_{M_R}|\alpha_x|^2]\longrightarrow
\exp[-C Q^2],\qquad C=\frac{b^2 I_2}{16\pi^2J^2}.
$$

The limit is a Riemann sum. It separates nonnegative $Q$ but loses its sign. On the weak nonnegative contact menu require every equal-energy pair to give the same limiting bit distribution. By injectivity this implies equal charge, so the one-versus-two witness of T53 forces $ad=b^2$. Conversely $E=aQ$ implies equality. This criterion uses classical output statistics and no coherent source superposition. It replaces the T53 visibility premise by an equally consequential condition on external records. The probability contrast may be very small. A fixed false-positive rate $f\in(0,1)$ independent across sites destroys even the full click transcript in the limit. Indeed the click parameters are $p_x=1-(1-f)e^{-|\alpha_x|^2}$ and differ by $O(R^{-2})$. For the two product laws,

$$
1+\chi^2(P\Vert P')=\prod_x\left(1+\frac{(p_x-p'_x)^2}{p'_x(1-p'_x)}\right)=1+O(R^{-2}).
$$

Total variation is at most $\sqrt{\chi^2}/2=O(R^{-1})$. This control concerns fixed per-site noise. A dark rate scaling as $R^{-2}$ gives only a finite penalty to the no-click probability.

**Change one resource.** Supply a two-level reference $(|0\rangle+|1\rangle)/\sqrt2$ at every site, aligned to the real displacement. Measure the exchange observable $|10\rangle\langle01|+|01\rangle\langle10|$ on oscillator and reference, assigning a fair random sign on its kernel. It preserves their total occupation. On each coherent state the mean sign is $\alpha_x e^{-|\alpha_x|^2}$ by its first two Fock amplitudes. Flip signs independently with probability $f<1/2$. The sum of signs divided by $2R+1$ has variance tending to one and mean tending to $(1-2f)b I_1 Q/(8\pi J)$. The bounded independent array obeys the central limit theorem. The probability of a positive majority therefore tends to

$$
\Phi_{\rm normal}\big((1-2f)b I_1 Q/(8\pi J)\big).
$$

This is injective even for signed $Q$. A one-bit statistic recovers the same selection test with fixed flip noise. It costs $(2R+1)^2$ aligned references with mean total occupation $(2R+1)^2/2$, controls, blank readouts and gathering the votes. Under finite-speed local communication gathering across a face costs at least order $R$ time. We assume readout and alignment. A single shot gives a probability advantage, not a precise charge measurement. Neither number of sites nor the one-bit statistic bounds the entropy of all accessible states. Compare [on/off detection](https://arxiv.org/abs/quant-ph/0601175).

## 3 · Finite masks and inaccessible records

A stronger exact example follows by choosing any compact $v$ with $\sum v=0$ and $q_1-q_2=Lv$, $L=\Omega I+J\Delta$. Then $Q_1=Q_2$ and $h_1-h_2=v$. Realize each weak effective charge by $k=q/(1-dGq)$ componentwise, using a common positive baseline over the union of supports to keep both charges positive if desired. At tuning the energies agree. All exterior **medium** sites beyond this region are identical even for joint measurements, although the interior displacement changes. This statement uses site coherent products. [T58](paired-wave.md) has different covariances.

A causal horizon changes the experiment. For a branch qubit and two conditional environmental states $|e_0\rangle,|e_1\rangle$, the visibility after discarding the environment is $|\langle e_0|e_1\rangle|$. A bit copied into an outgoing, unreachable channel can erase visibility even if neither observer can ever return the bit to the experimenter. A channel carrying the same state in both arms preserves it. Both channels have the same lack of return access. Thus inaccessibility alone selects no coupling. Distinguish the receiver's output, the inaccessible field and the source's later interference. [Danielson, Satishchandran and Wald](https://arxiv.org/abs/2301.00026) analyze actual stationary horizon decoherence in specified spacetimes. Their long holding time limit is distinct from our static spatial limit.

## 4 · Checks

[Simulation](../simulations/surface_reader.py), **python check.py surface_reader**. Compare $(s,0)$ with $(1,1)$ at exactly matched energy to numerical tolerance $10^{-12}$, $J=1,a=.75,b=.25$. Flip rate or dark rate .1. Entries are absolute differences in probabilities, not success rates.

| $d$ | $R$ | Ideal click gap | Noisy click TV ceiling | Noisy majority gap |
|---|---:|---:|---:|---:|
| 0 | 128 | .00010236 | $6.12\cdot10^{-7}$ | .00025408 |
| 0 | limit | .00012335 | 0 | .00030541 |
| 1/12 | 128 | .00002048 | $1.35\cdot10^{-7}$ | .00005070 |
| 1/12 | limit | 0 | 0 | 0 |

The finite curves can cross. Heat integrals for $R=4,8,\ldots,128$ use scaled Bessel functions, log time in $[-32,64]$ and a three-term large-argument expansion above $10^7$. Changing the switch to $4\cdot10^7$ changes tested entries at 4 and 128 by less than $10^{-12}$. Quadrature errors are estimates. Exact Bernoulli convolution in floating point replaces Monte Carlo. [Lean](../formal-proofs/ObserverGravity/SurfaceReader.lean) checks cleared weights, sign and selection, a finite squared-error bound and the exterior identity. The limits and measurement models are analytic.

**Next.** Replace independent references by a finite distributed reference and a finite deadline. Test the fraction of sites whose votes can reach one observer, and measure local interference separately from escaped records. The present calculation has no causal horizon, no holographic entropy bound and no cosmological expansion.
