# T37 · A reliable velocity cone from quantum contacts

**P09d.3 · Bottom-up test.** A finite classical routing menu in dimension $d\ge2$ cannot pass every triangle in [T36](echo-geometry.md). Change one premise. Instead of concatenating selectable displacements, let coherent amplitudes propagate under one local, time-independent Hamiltonian. Ask how far a bit can be recovered from the vacuum with error tending to zero. This is a threshold for reliable influence. Continuous-time hopping can have nonzero tails arbitrarily far away.

**Result under [A40](../assumptions/).** A balanced incidence Hamiltonian gives exactly the ellipsoidal velocity body

$$
K=\{v:v^T A^{-1}v\le1\},\qquad
A=\sum_a g_a^2 r_a r_a^T.
$$

Repulsive density interactions are allowed in the upper bound. The matching packets use one excitation. Two different contact graphs can give the same cone. The two-tag echo test selects equality of $A$ and a detuned one-particle control loses the ellipsoid even on the same graph. This supplies a mechanism for one shape, with substantial physical assumptions. It gives neither Einstein dynamics nor a reason that all carriers must pass both return tests.

## 1 · Microscopic inputs

Start with a repeated incidence list. Each cell $x$ has a hard-core mode and each oriented link $(x,a)$ a separate hard-core mode. The two contacts of that link are with $x$ and $x+r_a$. Translations are labeled by $\mathbb Z^d$ with a finite spanning list of integer steps containing the axes. This is an input symmetry and dimension. The pairing of a character $k$ with a step $r$ needs no physical length assignment. Let $g_a>0$ be measured hopping rates in inverse time units and $\hbar=1$. Use lowering operators $c_x,b_{xa}$ and number operators $n_i$.

$$
H=M N+\sum_{x,a}g_a b_{xa}^\dagger(c_{x+r_a}-c_x)+{\rm h.c.}_{\rm hop}
+V,\qquad N=\sum_i n_i .
$$

Here the conjugate applies only to the hopping. $V$ is a finite-range sum of nonnegative products of two or more distinct number operators. The Hamiltonian conserves $N$. The opposite, equal link amplitudes annihilate a uniform cell amplitude at every link. This cancellation, or equivalently a difference coupling, is a decisive assumption. Conservation alone permits other amplitudes.

Each mode is one qubit. Use large open boxes, then take the bulk limit. Removing boundary links restricts the hopping matrix. Its single-particle norm is at most $2\sqrt{\sum g_a^2}$ by the triangle inequality on each difference. A positive one-body form remains positive after replacing matrix units by $c_i^\dagger c_j$ on the full hard-core space (factor the matrix into squares, with $c_i$ denoting either kind of mode). Thus

$$
H\ge (M-2\sqrt{\sum g_a^2})N .
$$

Take the parenthesis positive. The empty vacuum is stable with a uniform gap. $M$ is a real energy per particle. The linear dispersion below is measured **relative to $M$** in a fixed charge sector. There are lower as well as upper bands and flat modes. This is no claim of a massless vacuum field.

**Protocol.** A sender and receiver can act on patches of radius $o(T)$ near 0 and $Tv$ respectively. Work with a polynomial particle budget and a vacuum outside the sender. No intermediate drive, preloaded medium or postselection. A velocity is attainable if by time $T+o(T)$ the receiver can distinguish two preparations with vanishing error. Choose one readout time in advance, independent of the message. No receiver operation occurs before that readout. A detector can keep the result if the chosen time precedes the deadline. The witness uses vacuum versus one excitation, with a supplied charge, or a payload on two parallel copies. We allow programmed packet preparation and collection with sublinear latency. The bulk propagation is autonomous. T36 additionally assumes moving relay hardware and a shared affine chart. Those observers have not been built here.

## 2 · No reliable vacuum signal outside the ellipsoid

Use a covector $p$, and assign the auxiliary coordinate $X=x$ to each cell and $X=x+r_a/2$ to each link. A bounded offset changes no ballistic rate. Let $W_i=\exp(2s p\cdot X_i)$, $s>0$, and $\mathcal W=\sum_i W_i n_i$. The number and interaction terms commute with this weighted count.

For the hopping matrix $h$, the normalized commutator
$W^{-1/2} i[h,W] W^{-1/2}$ is off-diagonal between cells and links. In row type $a$ the two contributions have magnitudes $2 g_a|\sinh(s p\cdot r_a/2)|$ each. Each endpoint map is a translation or a restriction thereof. Stack the row bounds in quadrature and use the norm of the Hermitian off-diagonal block. The norm is at most $2\eta$ where

$$
\eta(s,p)=2\sqrt{\sum_a g_a^2\sinh^2(s p\cdot r_a/2)}.
$$

The local number commutator is the same matrix lifted to the full hard-core space. Positivity as above therefore gives

$$
\frac{d}{dt}\langle\mathcal W\rangle\le2\eta\langle\mathcal W\rangle,\qquad
\Pr(\text{particle in receiver at a specified }t\le T)
\le {\rm poly}(T)\, e^{-2sT p\cdot v+2T\eta+o(T)} .
$$

The probability bound concerns occupation at the specified readout, with no intervening measurements. Use $\langle N_{\rm receiver}\rangle$ as an upper bound. Since $\eta/s\to\sqrt{p^T A p}$, any $p\cdot v>\sqrt{p^T A p}$ gives exponential suppression for sufficiently small fixed $s$. In particular choose $p=A^{-1}v$ outside the ellipsoid. The receiver's vacuum is one-dimensional. If the probability of nonvacuum is $\delta$, trace distance to that vacuum is at most $\sqrt{\delta}$ by purification or the pure-state fidelity bound. Two messages therefore become indistinguishable even under arbitrary final decoding. The interaction can be active in this proof. A nonempty background invalidates the last inference.

## 3 · Attaining every exposed velocity

Use edge Fourier amplitudes indexed by their source cell. In the single-particle sector subtract $M$. The column from the cell to the links is $D_a(k)=g_a(e^{ik\cdot r_a}-1)$. The two mobile eigenvalues are

$$
\pm\omega(k),\qquad
\omega^2=2\sum_a g_a^2(1-\cos(k\cdot r_a)).
$$

At positive frequency the upper eigenvector is $(1,D/\omega)/\sqrt2$. Differentiation and Cauchy give

$$
(p\cdot\nabla\omega)^2
\le (p^TAp)\frac{\sum_a g_a^2\sin^2(k\cdot r_a)}{\omega^2}
\le p^TAp .
$$

The second slack in the numerator is $\sum_a g_a^2(1-\cos(k\cdot r_a))^2$. Along $k=\lambda p$, $\lambda\downarrow0$, the group velocity tends to $v=Ap/\sqrt{p^TAp}$ with $O(\lambda^2)$ error. These velocities fill the entire boundary. Interference and coherent superposition matter. Counting the possible paths through the ports would not yield this surface.

**Packet estimate.** For fixed $p\ne0$, use $k_0=T^{-1/3}p$, a normalized smooth compact envelope of linear size $L=T^{3/4}$ modulated by $k_0$, and the constant spinor of the upper band at $k_0$. Compare at time $T$ to the same packet translated by the nearest lattice vector to $Tv$, ignoring one overall phase.

* The Fourier offsets $q=k-k_0$ have RMS $O(1/L)$ and fourth moment $O(L^{-4})$ by finite differences of the envelope and Plancherel. Use a fundamental domain centered on $k_0$. Outside $|q|\le |k_0|/2$ the state norm is $O(1/(L|k_0|))$ or smaller.
* Inside this window the spinor derivative and the Hessian of $\omega$ are $O(1/|k_0|)$ from the explicit column and ellipticity of $A$. Replacing the true polarization costs $O(1/(L|k_0|))$ in norm. The accumulated quadratic phase costs $O(T/(|k_0|L^2))$ using the fourth moment.
* The discrepancy in translation, including rounding, costs $O((T|k_0|^2+1)/L)$. The sum is $O(T^{-1/6})$. The probability outside the translated aperture is $O(T^{-1/3})$.

This is an asymptotic estimate for fixed rates and steps. Interior displacements follow by using the appropriate fraction of the deadline. For a moving observer aim for the boundary intercept itself. A finite number of repeats of this construction with fresh relays and errors tending to zero has vanishing aggregate error. An open box of radius sufficiently large times $T$ gives exponentially small boundary corrections to a one-particle packet, by the same upper bound at boundary links and Duhamel integration. The argument does not provide efficient acquisition of unknown couplings.

Preparing a known separable envelope on the axes can use sequential two-mode rotations along a line, then parallel rotations along lines in each successive dimension, followed by local phase and spinor rotations. This uses $O(L^d)$ ports and $O(dL)$ layers for fixed degree with switched access and sign control. Invert locally to collect the packet. A calibrated clock, launch trigger, energy reservoir and hardware fabrication are external. A single launch uses one charge at energy at most $M+2\sqrt{\sum g_a^2}$ in the drift. Vanishing decoding error is not a fixed-cost observation theorem.

### Finite checks

[incidence_front.py](../simulations/incidence_front.py) verifies a 210-dimensional open two-particle example with actual density coupling. The largest measured growth divided by the bound for six tilts is 0.866026 or less. It also computes a full three-dimensional periodic packet overlap by Fourier summation using $h^3=\omega^2 h$, checked against direct small matrix exponentials. A compact product $\cos^4$ window of half-width $2T^{3/4}$, momentum magnitude $2T^{-1/3}$ and box side $4T+24$ is used.

| Axis amplitudes | Momentum direction | Squared translated overlap at 16 | 32 | 64 |
|---|---|---:|---:|---:|
| 1, 1, 1 | 1, 0, 0 | 0.742052 | 0.811895 | 0.861625 |
| 1, 0.75, 0.5 | 1, 2, 3 | 0.748940 | 0.812504 | 0.852196 |

The target aperture contains the comparison packet. The overlaps bound collection probability from below on these periodic samples. The limiting claim uses the analytic estimate.

## 4 · Which microscopic freedoms survive?

**Distinct graphs.** Use unit cell steps $e_i$ in three dimensions. One carrier has only three axial links of squared amplitude one. A second has the three axes of squared amplitude $1/2$ and all six $e_i\pm e_j$ for $i<j$ with squared amplitude $1/8$. Direct summation gives $A_1=A_2=I$. The squared frequencies at $(\pi/2,\pi/2,0)$ are 4 and 3.5 respectively. A shared front leaves short-distance dynamics free. Cross-species density contact is allowed but inactive on isolated messages.

Increasing the second carrier's first axial squared amplitude by 3 gives $A_2=\operatorname{diag}(4,1,1)$. Both carriers individually still pass every triangle. For the anchor and observer velocity $(1/2,0,0)$ the mixed ratio becomes $5/4$. No drift law here requires isotropy or equal second moments. Conversely T36 gives $A_1=A_2$ if the two tags pass the mixed tests on an open patch. Within this centered ellipsoid family six directions suffice in 3D, the axes and their pair sums, since one nonzero boost on each identifies a quadratic comparison of $A_i^{-1}$.

**Imbalanced endpoints.** Change the axial column to $D_j=b_j e^{ik_j}-a_j$, $a_j,b_j>0$. Set $m^2=\sum_j(a_j-b_j)^2>0$, $h_j=a_jb_j$, so $\omega^2=m^2+2\sum_j h_j(1-\cos k_j)$. Reset $M>\sqrt{\sum_j(a_j+b_j)^2}$ for stability. In this control restrict to **one particle**. The group velocity image is exactly the set of $v$ for which some $\tau>0$ satisfies

$$
m^2\tau+\sum_j 2 h_j\tau
\left(1-\sqrt{1-\frac{v_j^2}{h_j^2\tau}}\right)\le1 ,
$$

with real square roots. Necessity follows from $v_j=h_j\sin k_j/\omega$ with $\tau=1/\omega^2$ and taking the positive cosine to minimize the expression. For sufficiency increase $\tau$ until equality by continuity. Then choose those cosines and the signed sines. This closed image is convex, since each term is the perspective of the increasing convex function $1-\sqrt{1-u}$ evaluated with $u$ proportional to $v_j^2$. It contains zero. It gives the single-particle reliable body: narrow packets attain each velocity at smooth momenta. Outside by a fixed margin the propagator between the apertures decays faster than every power by integration by parts in each band phase, since all three projectors (including the full flat subspace) are smooth and the phase gradients are bounded away from zero in ballistic units. Polynomially many endpoint sites do not spoil this estimate. For arrival before the deadline use convexity and separation from the body, rescaling the phase by the full deadline.

By independent sign symmetry any representing ellipsoid must be axis aligned. Let $c_j$ be the maximal axis speed. With $s=c_j^2$ the smaller root of $s m^2=(h_j-s)^2$, the single-axis residual is

$$
s\,[m^2+2h_j(1-C)]-h_j^2(1-C^2)=(h_j C-s)^2 .
$$

Take $C=s/h_j$. The other momenta vanish at the optimum. Mix the two optimizing points for different axes in the variables $(v_j^2,\tau)$ with equal weights. The perspective inequality is strict because the input ratios on each active axis differ from zero at one endpoint and vanish at the other. Both $\tau$ are positive. Thus the point with those two velocities $c_i/\sqrt2,c_j/\sqrt2$ lies **inside** the image, whereas an axis ellipsoid puts it on the boundary. In $d\ge2$ this rules out every ellipsoid. By T36 some triangle must fail.

For three equal pairs $a_j=2,b_j=1$, axial, face-diagonal and body-diagonal speeds are 0.792287, 0.928731 and 1. The computed route factors on $0,(0.4,0,0),(0.1,0.4,0)$ are 6.216843 and 5.742841, giving log difference 0.079308. This control concerns the fastest lattice packets across the whole band. A relativistic approximation near a band minimum is a different test. No upper bound matching the detuned velocity image is claimed for general interacting messages.

## 5 · Prior work and verification

Run **python check.py incidence_front**. [Incidence.lean](../formal-proofs/ObserverGravity/Incidence.lean) verifies the balanced finite sum identity, Cauchy bound, saturation and a rational sharpness family, plus the imbalanced axis square and sharpness on cleared inputs. Wave analysis, quantum preparation, positivity in Fock space, and convexity are outside Lean.

[Broken down into graph incidences, the wave Hamiltonian has prior art](https://arxiv.org/abs/1711.05394) in Costa, Jordan and Ostrander. [Cedzich et al.](https://arxiv.org/abs/2408.02108) develop general exponential tails for translation-invariant single-particle dynamics. [Faupin, Lemm and Sigal](https://arxiv.org/abs/2110.04313) study many-body particle transport bounds. The precise weighted estimate, matching vacuum protocol, and echo-based comparison of balanced and detuned contacts here are candidates for review. No priority claim.

**Gravity gap.** The fixed cell graph, global time, externally prepared receivers and difference coupling are inputs. The cone is flat, the density contact does not source it, and neither a dynamical clock constraint nor helicity two has been derived. T34's physical mixed stress obstruction remains. A decisive next step is to test how *two* front matrices change under the *same* physical loading, including the reader and the interaction energy.
