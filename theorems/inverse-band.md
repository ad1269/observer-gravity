# T87 · A moving interaction can pass every chosen sharp test and fail a single packet test

**P09d.15 under [A90](../assumptions/).** Fix any nonzero momentum. Can independent radial profiles repair the [T83](role-exchange.md) separable interaction? Every finite list of sharp scattering matrices and the moving bound energy admit a simultaneous fit. On any regular band of positive width even the pair of complex elastic returns stays a positive mean square distance away from the target. This separation costs an energy-dependent reference if read as a single count. The lower bound need not be useful experimentally.

## 1 · The observable

Use T83 §3 with $c_*=\hbar=1$, $h(m)=\sqrt{P^2+m^2}$ and thresholds 2 and 3. In each of the two bright channels allow **one independent** smooth positive $L^2(dm)$ vector $f_i$, supported above its threshold. At rest $f_i^2=\rho_i$ as in T83, $L_0=g\sigma_x$, $g=1/2$. The moving Hamiltonian is $h(M_0)+FLF^\dagger$, with the two columns inserted in their respective channels. $L$ is any energy-independent Hermitian matrix at this momentum. Angles orthogonal to these channels travel freely. For $E=h(W)$ write

$$
R_i(E)=f_i(W)^2/h'(W),\qquad
G_i(z)=\int_{h(i)}^\infty \frac{R_i(t)}{z-t}dt.
$$

All boundary values are from above. With $B=L^{-1}$ the calibrated scattering matrix gives

$$
K=-2\pi i(S-I)^{-1}=R^{-1/2}(B-G)R^{-1/2},\qquad
J=\frac{K_{22}K_{33}}{|K_{23}|^2}
=\frac{(G_2-B_{22})(G_3-B_{33})}{|B_{23}|^2}.
$$

The external normalizations disappear. A singular $L$ gives rank at most one for $S-I$, and diagonal $L$ gives zero conversion. Neither can match the target on a regular two-channel interval. T83's moving mass control $h(M_0+gV)$ has target $S_0(W)$ by invariance of scattering under increasing spectral functions. It lies outside this restricted ansatz for $P\ne0$.

**Only the elastic returns are needed.** Given $a=S_{22},d=S_{33}$ and $d\ne0$, unitarity gives $\det S=a/\overline d$ and $|S_{23}|^2=1-|a|^2$. The other phase is a diagonal change of channel coordinates, which drops out of $J$. Use a compact lab energy interval $I$ above both thresholds with $d_0\ne0$, nonzero conversion and invertible $S_0-I$. Restricting to such a subinterval suffices. These are phases relative to free transmission. Counts of converted particles alone do not supply them.

## 2 · Why even approximate matching on a band fails

Define $w(z)=\sqrt{z-|P|}\sqrt{z+|P|}$ by principal roots. It maps the upper half plane into itself, and $w(E)=W$. The analytic continuation of the target invariant is

$$
J_0(z)=g^2G_2^0(w(z))G_3^0(w(z)).
$$

Here the superscript denotes the rest transforms. At $z\to0$ from above, $w\to i|P|$. Both rest transforms there have strictly negative real and imaginary parts, hence $\operatorname{Im}J_0(0+i0)>0$. Every admissible moving $J$ is real through zero because both spectral supports lie above it. Exact equality on an interval would extend into the upper half plane by reflection of the zero difference, an immediate contradiction.

To exclude sequences of increasingly sharp fits, put $F_i=(G_i-B_{ii})/|B_{23}|$ and use $F_i^0=gG_i^0(w)$ for the target. Each takes values in the lower half plane. Therefore $Q=\sqrt{F_2}\sqrt{F_3}$ is the unique square root of $J$ with negative imaginary part, also on the regular interval. Its Cayley transform $D=(Q+i)/(Q-i)$ is analytic and bounded by one. Use the same construction for $D_0$.

Suppose the two elastic returns converge in measure on $I$ to their target. Take a subsequence converging almost everywhere. By the determinant test above, infinitely many singular or nonmixing matrices are impossible. Continuity gives $J\to J_0$, then $D\to D_0$ almost everywhere on $I$. This forces convergence of $D$ throughout the upper half plane. Indeed the bounded subharmonic function $\max\{-M,\log(|D-D_0|/2)\}$ is bounded above by its Poisson boundary average. The contribution from $I$ tends to $-M$ times the strictly positive harmonic measure of $I$, and the remainder is nonpositive. Let $M$ increase. Invert the Cayley map to conclude $J\to J_0$ at each interior point.

**Uniform obstruction at two points.** Put $A=h(2)$, $0<y\le1$, $C=2(1+A^{-2})(1+A^{-1})$. Comparing denominators at $iy$ and $i$ gives

$$
|\operatorname{Im}F_i(iy)|\le y(1+A^{-2})|F_i(i)|,\quad
|\operatorname{Re}F_i(iy)|\le (1+A^{-1})|F_i(i)|.
$$

For the second inequality subtract the real parts. The ratio of the difference kernel to $1/(1+t^2)$ is $t(1-y^2)/(t^2+y^2)\le1/A$. The free real constant cancels. Multiplication gives $|\operatorname{Im}J(iy)|\le Cy|J(i)|$. The limit would obey this for every $y>0$, contradicting the target at zero. No uniform bound on the profile sizes or derivatives was used.

**Single packet falsifier.** Split a packet with uniform probability on $I$ coherently between the collision and a calibrated bypass. Pick either bright input with equal probability. For input $i$ the bypass transmits the target elastic amplitude $a_i^0(E)=S_{0,ii}(W)$, with the remaining probability routed to a reject port. A lossless two-port unitary exists at each energy with rows $(a_i^0,-b)$ and $(b,\overline{a_i^0})$, $b=\sqrt{1-|a_i^0|^2}$. Recombine and count only the elastic minus port. Its unconditional probability is

$$
p_-=\frac1{8|I|}\int_I\sum_{i=2,3}|S_{ii}-a_i^0|^2\,dE.
$$

The infimum is strictly positive, since a sequence tending to zero would converge in measure. This also works for smooth positive densities bounded below on a regular subinterval. It needs neither coherent mixing of particle numbers nor two independently drawn energies. It does require access to both incident bright states and a faithful filter on a continuum. A finite set of reference values cannot be substituted without controlling interpolation errors. The result supplies no useful shot count or noise tolerance yet.

## 3 · Exact imitation of finitely many sharp tests

Fix arbitrary distinct $W_j>3$ and let $E_j=h(W_j)$. Include $E_b=h(b)$ for the rest bound mass $b<2$. Set $L=L_0$. For each channel separately prescribe $G_i(E_j+i0)=G_i^0(W_j)$ and $G_i(E_b)=G_i^0(b)$. The imaginary parts then match the external densities as well.

Start with a tiny positive multiple of $R_i(E)=\rho_i(W)$, integrable in lab energy. Add disjoint smooth even bumps centered at the $E_j$ to supply the missing heights. Their own principal values vanish by symmetry, and their total cost $\int R_i(t)/(t-E_b)\,dt$ can be made arbitrarily small. The remaining required cost $c$ is strictly positive. Divide the remaining real principal-value vector by $c$.

For each node put two nonnegative bumps just to its left and right, supported off all nodes, each of unit cost. Their principal-value vectors approach the point-mass vectors $((t-E_b)/(E_j-t))_j$ at the bump locations as the widths shrink. With distances $\epsilon$ and widths $o(\epsilon)$ the vectors multiplied by $\epsilon$ tend to $\pm(E_j-E_b)e_j$. Their convex hull contains a ball around zero of fixed positive radius for small $\epsilon$, by the support function in each unit direction. Hence the original convex hull contains the prescribed finite vector. Use these convex weights times $c$. Taking $f_i(m)=\sqrt{h'(m)R_i(h(m))}$ completes the construction. Below the lowest threshold the product of the two negative transforms increases strictly from zero, so the prescribed pole is unique. Its residue was never fitted. This proof permits arbitrarily narrow structure and addresses one fixed momentum.

## 4 · Reproduction

Run **python3 check.py inverse_band**. [Code](../simulations/inverse_band.py) takes $P=3.75$, nodes $3.5,4,5,6,7$, rest pole about 1.95737, baseline .12 and smooth bumps of halfwidth .016. A nonnegative linear program uses offsets $\pm.065$ in lab energy and one additional low bump per channel. Both transform errors are below $2\times10^{-15}$ at the fitted points, and the largest error of a scattering entry is below $7\times10^{-16}$. For uniform **mass** probability about 5 the rates are

| Halfwidth | Elastic minus, input 2 | Randomized minus | Conversion, one direction, target | Fit |
|---:|---:|---:|---:|---:|
| .001 | 3.55e-8 | 2.33e-8 | .01235053 | .01233272 |
| .02 | .00003291 | .00027860 | .01235463 | .00647705 |
| .2 | .00538231 | .00655367 | .01276445 | .00520814 |

The .00655 result is for **one** fit. Radial and split outer quadratures changed from 128 and 60 to 216 and 110, with maximum change below $4\times10^{-14}$. The smooth radial correction stops at radius 6 (Gaussian factor $e^{-36}$). The baseline is cross-checked against T83. These are floating-point convergence checks.

**Context.** Compare [separable inverse scattering](https://arxiv.org/abs/2406.12827) and [stability of analytic continuation](https://arxiv.org/abs/1812.05715). The combination of a two-return invariant, a positive-support obstruction and finite interpolation for this model is a candidate result for independent review. [Lean](../formal-proofs/ObserverGravity/Storage.lean) checks only finite identities. [T90](storage-probe.md) adds a spectator and shows why the moving interaction remains ambiguous despite this exclusion. Next allow a second independent radial direction in a single channel and test whether the packet floor persists.
