# T59 · Can a stationary trapped quantum source the energy it costs?

**P09d.7 under [A62](../assumptions/).** Yes in a modified semiclassical model. The first attempt destroys the original above-band trap. A uniform matter gap allows a different localized mode below the band. Two waves and a fermion then give the same distant signal per unit of relaxed energy, even when adding a second quantum costs less than the first. A common response under uniform rescaling is an input. We test whether it suffices under spatially nonuniform relaxation, including binding.

## 1 · Independent measurements

Use unit spacing, $\hbar=1$, fixed energy units and the positive nearest-neighbor Laplacian $\Delta$ on $\mathbb Z^3$. Hold a dimensionless classical field $\psi$ at $u>0$ at infinity. It has no kinetic term here. Use perturbations completed from compact support in the gradient norm. Let $H(\psi)$ be a differentiable matter level on finite support including the contacts. Compute the stationary energy and distant amplitude separately,

$$
F=\kappa\sum_{\{i,j\}}(\psi_i-\psi_j)^2+H(\psi),\qquad
q_i=\partial_i H/(2\kappa),\qquad
\psi=u-Gq,\quad G=\Delta^{-1}.
$$

The last equation is stationarity. Each edge is counted once. With $Q=\sum_i q_i$ the field is $u-Q/(4\pi r)+O(r^{-2})$. The integrated flux times $\kappa$ is $\Phi=\kappa Q$. A remote test gap multiplied by $\psi^2$ reads the coefficient $-u Q/(2\pi)$ in its rate. On a smooth branch $\partial_u F=2\Phi$.

Pair the field equation with $u-\psi$. The elastic energy equals $\kappa q^T Gq$. Hence at every stationary point,

$$
\boxed{F-u\Phi=H-\tfrac12\sum_i\psi_i\partial_i H.}
$$

Degree two under simultaneous rescaling of all $\psi_i$ suffices. If contacts have degree two and an occupied level contributes $n s$ of degree $p$, the defect is $(1-p/2)n s$. Even a connected set of calibrated gaps fixes the energy response only after anchoring one level. A common offset invisible to all transitions escapes this argument.

## 2 · Local operator

At zero occupation recover the static functional of [T58](paired-wave.md) at $ad=b^2$, $J=1$, $\kappa=a/d=9$, $a=.75$, $d=1/12$ and $V_i=d k_i=v\,\mathbf 1_{i=0}$. Introduce **separate quantum fluctuations** on a cube of radius $m$ with Dirichlet walls. This changes the dynamics and degrees of freedom of T58.

Let $B$ have the edge incidence rows and diagonal rows $\sqrt{\mu^2+V_i+\mathrm{wall}_i}$, counting missing neighbors at the wall. Write $P=\operatorname{diag}\psi$ and $W_e^2=\sum_i a_{ei}\psi_i^2$ with weight $1/2$ at each endpoint of an internal edge or weight one at the diagonal row's site. Use $W$ positive and $R=WBP$. The matter operator is

$$
\kappa\sum_i V_i\psi_i^2+
\tfrac12\sum_{\ell=1,2}
(\pi_\ell^T P^2\pi_\ell+\phi_\ell^T B^T W^2 B\phi_\ell)
+f^\dagger\begin{pmatrix}0&R^T\\R&0\end{pmatrix}f .
$$

Use exactly one fermion per column of $B$ in total. On positive profiles the two canonical oscillators for each singular value $s$ of $R$ have total zero-point energy $s$. The filled negative band contributes $-s$. Both the vacuum and its derivatives cancel for every profile by construction. Adding one quantum in either wave or promoting the corresponding fermion to an empty zero mode costs $s$. Promotion from negative to positive costs $2s$, as do two bosons. No species coefficient is fitted, but the pairing itself is imposed. We hold occupations during relaxation. No dynamical preparation theorem is assumed.

For normalized right and left singular vectors $z,w$ of a simple positive $s$,

$$
\partial_i s=s z_i^2/\psi_i+s\sum_e w_e^2 a_{ei}\psi_i/W_e^2\ge0.
$$

Differentiate $w^T R z$ at fixed vectors. Summation against $\psi_i$ gives $2s$. Kinetic, bond, contact and hopping responses all enter.

## 3 · First failure

Set $u=1$, $\mu=0$ on the infinite lattice. With $v=5$ and $\psi$ frozen at one, T58's localized mode has frequency about 3.52148 above $\sqrt{12}$. Once released, positive stationary profiles obey $(\Delta+V)\psi=-r$ with $r=n\,\partial s/(2\kappa)\ge0$ and $\psi\le1$. This includes $n=0$. Since $W^2\le I$, for every finitely supported real $f$,

$$
\|Rf\|^2\le\langle Pf,(\Delta+V)Pf\rangle
=\sum_{\{i,j\}}\psi_i\psi_j(f_i-f_j)^2-\sum_i r_i\psi_i f_i^2
\le 12\|f\|^2.
$$

Expand the edge squares and use the field equation against $\psi f^2$. The original above-band state is impossible even in the empty trap. This bound says nothing about embedded eigenvalues.

## 4 · Change only the matter gap

Take $\mu=3$ in $B$ while keeping the long-range field massless. Use the lowest singular value $s$. For $m\ge1$, $v=5,8$ and $n=0,1,2$, minimize the energy over nonnegative profiles with level $\kappa v\psi_0^2+n s$. A minimum exists by harmonic extension outside the finite set and coercivity of the resulting finite positive quadratic form. Define

$$
g=G(0),\quad t=(1+vg)^{-1},\quad
\psi_i^*=1-vt G(i),\qquad
U=t\sqrt{3(1+t^2)+(9+v)t^2}.
$$

Here $\psi^*$ minimizes the empty functional and has minimum $t$. The unit vector at the origin gives $s(\psi^*)\le U$. Comparing with this trial profile and completing the empty square gives

$$
s(\psi)\le U,\qquad
\kappa\|\nabla(\psi-\psi^*)\|^2\le n U,\qquad
\|\psi-\psi^*\|_\infty\le\delta=\sqrt{2gU/\kappa}.
$$

The last step pairs with the translated Green function. The [simple cubic Watson integral](https://arxiv.org/abs/1004.1435) §1.1 gives $6g=1.516386\ldots$. Already $.252<g<.253$ gives $\delta<t$ and $U<3(1-\delta)^2$ for both traps. Thus the minimum is interior and the lowest mode is simple by the connected negative off-diagonals of $R^T R$. The derivative and field equations apply, giving $\psi\le1$.

The on-site rows alone give an exterior squared frequency floor $9(1-\delta-o(1))^4>U^2$ outside a fixed large cube. Restrict $R^TR-s^2$ to that exterior, with spectrum in $[a,b]$ independent of volume, $0<a<b$. Expand the inverse in powers of $I-(R^TR-s^2)_{\rm ext}/b$ divided by $b$. Power $k$ reaches at most $k$ edges and has norm at most $(1-a/b)^k$. The right hand side for the exterior mode lives at the inner interface with bounded norm. This proves uniform exponential localization. Subsequences have normalized limiting modes and profiles by diagonal extraction. Uniform positive lower bounds, the derivative formula and exponential tails permit passage through $Gq$. No uniqueness is claimed.

For minimum energies $F_n$, cross trials give $s(\psi_{n+1})\le F_{n+1}-F_n\le s(\psi_n)$. Equality of consecutive increments would make the middle minimizer minimize both neighboring functionals, requiring $\partial s=0$, contrary to its radial derivative. Strict decrease concerns minima. The charge identity requires only stationarity.

## 5 · A clock and a ranging test

At $u=1$ attach an infinitesimal test gap with rate $N_i=\psi_i^2$ and a wire along the positive axis. Supply a lossless continuum segment of unit length on each link with Hamiltonian $N_e\int(\pi^2+(\partial_s\phi)^2)\,ds/2$, $N_e=(N_i+N_j)/2$. Continuity of the field and flux at joints gives a uniform wave equation in optical coordinate $\int ds/N_e$ with no reflections. This is an ideal probe assumption. No speed or spatial length is derived.

In units of the endpoint clock at radius $R$, round-trip times from $R$ to reflectors at zero and $R/2$ are, respectively,

$$
2N_R\sum_{i=0}^{R-1}N_{i,i+1}^{-1}
=2R+\frac{F}{\pi\kappa}\log R+O(1),\qquad
2N_R\sum_{i=R/2}^{R-1}N_{i,i+1}^{-1}
=R+\frac{F}{\pi\kappa}(\log 2-1/2)+O(R^{-1}).
$$

Expand $N_i=1-F/(2\pi\kappa i)+O(i^{-2})$. The $-1/2$ is essential when the observer's clock changes too. A deadline between predicted arrivals distinguishes two levels given adequate resolution and negligible backreaction. [T60](deadline.md) instead treats finite capture in the original wave model. Neither hardware nor noise model transfers automatically.

Taking the wire literally gives flat spatial geometry with a varying lapse. At fixed clock redshift this gives only half the leading logarithmic coordinate delay of GR, the $\gamma=0$ versus $\gamma=1$ comparison in the [parametrized post-Newtonian time delay](https://arxiv.org/abs/1403.7377). This is a discriminator even when the static energy test passes.

## 6 · Numerical experiment and scope

Run **python3 check.py boundary_load** with [boundary_load.py](../simulations/boundary_load.py). The infinite elastic Green function uses three scaled Bessel factors integrated in log heat time from $-32$ to $\log 10^8$ plus a two-correction asymptotic tail. Orders 384 and 512 differ below $5\cdot10^{-13}$ on the checked grid. Iterate the field with mixing .6, solving the empty contact exactly and recomputing the lowest eigenpair. The field residual is below $3\cdot10^{-12}$, the eigenpair residual below $10^{-9}$. Full diagonalization at $m=1$ checks both promotions and the paired vacuum. A finite difference checks the source derivative. Radii 1, 2, 4 and 6 give the following final values, changing by less than $10^{-6}$ in energy between the last two. These are stationary branch checks, not certified global minima.

| $v$ | $F_0$ | $F_1-F_0$ | $F_2-F_1$ | $N_0$ for 0, 1, 2 quanta |
|---:|---:|---:|---:|---|
| 5 | 19.879354 | .958363 | .878136 | .195155, .175590, .158651 |
| 8 | 23.826479 | .629300 | .586707 | .109510, .100276, .092072 |

The integrated mismatch is below $10^{-9}$. Independently evaluating $4\pi\kappa r(\psi_{n-1}-\psi_n)/(F_n-F_{n-1})$ on axis gives 1.000000954 at $r=512$ for all four increments. The outer half-trip shift for the first increment divided by the prediction gives 1.00134 and 1.00158 there. Replacing $\psi$ by $\sqrt\psi$ in $P,W$ alone preserves calibration at one and leaves a defect .975042 and .799938 respectively at $n=1$.

[Lean](../formal-proofs/ObserverGravity/BoundaryLoad.lean) covers finite integer graph algebra, the upper-band form bound and the occupation inequality with given premises. The spectral, variational and long-range analysis is on paper. The static law has prior art in [Giulini](https://arxiv.org/abs/1306.5966) and quantum matter in a classical self-field in [Franklin et al.](https://doi.org/10.1088/0264-9381/32/6/065010). The tests here concern the fate of the trap and independent charge and delay measurements. No priority claim. [T61](quantum-load.md) and [T62](removal-sum.md) test quantized alternatives.
