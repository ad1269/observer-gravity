# T51 · Source recoil splits two formerly equal propagation bands

**Question under [A54](../assumptions/).** When [T50](recoil-readout.md) finds the same attenuation on every contact of both [T37](incidence-front.md) networks, does the shared linear crossing persist if local source polarizations can respond to the probe? In the model below the crossing is destroyed. The branch through zero becomes quadratic and its coefficients on the two networks differ in **every** direction. The conclusion concerns the small-momentum spectrum. The fastest reliable signal through the occupied medium remains unknown.

## 1 · A dynamical medium

Use the three axes alone with $g_a=1$, or the three axes with $g_a^2=1/2$ and the six oriented $e_i\pm e_j$, $i<j$, with $g_a^2=1/8$. Write $r_a$ for each step and $m$ for their number. Both obey $\sum_a g_a^2 r_a r_a^T=I$. Retain the effective fixed address basis of T50. Work with one probe and **one source qubit per cell** on a periodic cubic box of side at least three. The source charges are fixed in place. Their polarizations can flip and propagate by exchange. In units $\hbar=1$ take

$$
H_R=12\sum_x(1-X_x)/2+\tfrac14\sum_{\langle xy\rangle}(1-\mathrm{SWAP}_{xy}),
\qquad F_x=I+(f-1)(1+Z_x)/2=\tfrac34 I-\tfrac14 Z_x .
$$

Here $f=1/2$. Both signed ends of the link based at $x$ carry $g_a F_x$. The same physical cell controls all its outgoing links. The probe has $1+m$ modes per cell and $2m$ controlled endpoint contacts. The medium uses three exchange bonds per cell. Subtract the fixed source rest costs, the probe rest energy 5 and any uniform scalar charging term. The kinetic norm is at most $2\sqrt{\sum g_a^2}<4$ by stacking the difference rows, so the probe cost stays positive before subtraction. The controlled transfer is part of the conserved energy. Initializing and reading a dressed band are external operations.

Freezing all controls at the active value gives both networks speed $1/2$. Replacing $F$ by its mean in the all-$+X$ source would give speed $3/4$ on both. The latter substitution discards a source excitation.

## 2 · The full source complement

In the frame of the probe cell or link origin let $T_r$ translate the source registers by $r$. Fourier reduction of simultaneous translations gives the cell-to-link block

$$
D_a(k)=g_a F_0(e^{ik\cdot r_a}T_{r_a}-I).
$$

The full matrix has $D,D^\dagger$ off diagonal and $H_R$ on each orbital. Equivalently a probe at the far endpoint moves the reference origin by $-r_a$, then encounters the source at relative position zero. Use a continuous twist $k$ even in a finite box. Only compatible momenta are ordinary periodic modes.

Let $P$ project onto all sources $+X$ with arbitrary probe orbital, $Q=I-P$, $A=PHP$, $B=QHP$ and $H_Q=QHQ$ on the complement. Define $d_a=g_a(e^{ik\cdot r_a}-1)$, $\omega^2=d^\dagger d$, $G=\operatorname{diag}(g_a)$ and let $\mathbf1$ have $m$ entries. The off-diagonal column of $A$ is $3d/4$. Exactly,

$$
B^\dagger B=\tfrac1{16}\operatorname{diag}
\left(\omega^2,\ G(I+\mathbf1\mathbf1^T)G\right).
$$

Indeed the cell column flips the origin source in each output link with amplitude $-d_a/4$. The link columns end on the cell with defect vector $-g_a(e^{-ik\cdot r_a}|-r_a\rangle-|0\rangle)/4$. All steps are distinct and nonzero modulo the box, so only the common origin contributes across different links. The link block is already strictly positive at zero twist.

On $Q$ the source costs at least 12, hence $H_Q\ge8I$. On one-defect vectors its expectation per norm squared is at most $12+12/4+4=19$ including hopping, since the exchange Laplacian has degree six and norm at most twelve. For real $E$ near zero the Schur complement obeys

$$
S_8\ \le\ S=A-EI-B^\dagger(H_Q-EI)^{-1}B\ \le\ S_{19},
\qquad S_U=A-EI-\frac{B^\dagger B}{U-E}.
$$

The upper comparison follows from $\langle w,L^{-1}w\rangle\langle w,Lw\rangle\ge\|w\|^4$ for $w=Bv$, $L=H_Q-EI$. Only the input to this inequality has one defect. The resolvent retains every source sector.

## 3 · A separated quadratic branch

At $k=0$ the uniform cell is an exact zero eigenvector. The Schur link block is negative definite and the complement positive, so there are $m$ lower levels and the zero is simple. Its isolation is uniform in volume. At $E=-\epsilon$, $\epsilon=1/4096$, the link block is bounded above by $(\epsilon-1/[128(19+\epsilon)])I<0$ while the cell entry is positive. At $E=\epsilon$ both are negative. Inertia under block elimination gives the gap. Twist perturbations have uniformly bounded norm derivatives from the finite step list. A resolvent expansion on a smaller isolating circle gives a uniform analytic neighborhood. Complex conjugation relates opposite twists, so for a unit vector $v$

$$
E(hv)=c(v)h^2+O(h^4).
$$

To bound $c$, put $E=ch^2$ in each comparison and eliminate its negative link block. Using $(I+\mathbf1\mathbf1^T)^{-1}=I-\mathbf1\mathbf1^T/(m+1)$ and $\omega^2=h^2+O(h^4)$, the remaining scalar is $h^2(c_U(v)-c)+O(h^4)$, where

$$
c_U(v)=9U\left[\sum_a(v\cdot r_a)^2-
\frac{(\sum_a v\cdot r_a)^2}{m+1}\right]-\frac1{16U}.
$$

The link term has a positive sign because those levels lie below zero. The scalar is the maximum quadratic form over link amplitudes at fixed unit cell amplitude and therefore respects the Schur inequalities. At the true eigenvalue it vanishes. Thus $c_8\le c\le c_{19}$.

The two bracketed shapes have matrices $L_1=I-ee^T/4$ and $L_2=5I-ss^T/10$ for $e=(1,1,1)^T$, $s=(5,3,1)^T$. The leading principal minors of $20(8L_2-19L_1-2I)$ are $75,3800,1299600$. By Sylvester's criterion the mixed network exceeds the axial coefficient by more than $18-1/128+1/304>17.99$ in every direction. Giving both orientations independent links of strength $g_a/\sqrt2$ instead makes the shapes $2I,10I$, retaining separation without directional bias.

**Change one assumption.** Replace all local controls by one shared global qubit with gap 12. Each bare hopping eigenvalue $\lambda=\pm\omega$ then has a lower source branch $3\lambda/4+(12-\sqrt{144+\lambda^2/4})/2$. This restores the common linear crossing by introducing a nonlocal control. Locality of the recoil record matters.

## 4 · Checks and limits

Run **python check.py dressed_source**. [Script](../simulations/dressed_source.py). The minors are exact. Finite checks use twists on translation quotients $x\mapsto(1,2)\cdot x\bmod5$ and $x\mapsto(1,2,4)\cdot x\bmod10$ retaining all distinct step images. In 3D the full fiber dimensions are 4096 and 10240. Solving on the complement of the zero state gives first-axis coefficients 90.098513 and 288.492785, within analytic bounds $[53.9921,128.2468]$ and $[179.9921,427.4968]$. The smallest tensor difference is 122.698756. Linear-system residuals are below $2\cdot10^{-9}$. A separate 2D eigensolve checks the scaled branch at twists $10^{-5},5\cdot10^{-6}$ within 0.005. These are numerical controls, not error-certified bulk values.

Take the twist derivatives at fixed nonzero gap. The bounds persist with increasing box size without establishing convergence of the coefficients. Closing the source gap as in [T52](record-force.md) invalidates these estimates. The zero branch is an excited band, and this calculation supplies neither an internal timing protocol nor a bound on all other carriers. Compare [Dusson, Sigal and Stamm](https://arxiv.org/abs/2105.02058) on Schur perturbation theory and [Marchand, Stamp and Berciu](https://arxiv.org/abs/1609.03096) on hopping coupled to a medium. No priority claim. The spectral bounds are analytic and outside Lean.
