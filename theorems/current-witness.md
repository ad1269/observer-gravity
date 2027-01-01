# T96 · A stationary test of energy exchange on a line

**P09d.17 × R1o/R3o under [A99](../assumptions/).** Consider a finite internal system carried on the [T95](return-clock.md) rails, coupled to the [T94](split-rigidity.md) quantum field. Prepare opposite local coherences that agree on **the full probability distribution of total energy**. Can a remote sensor distinguish them? One time-averaged reading always fails. Two copies with a common launch suffice, without choosing any observation time. In the specified class, exact invisibility for every pair is equivalent to two operator conditions. One fixes the field hop on the occupied subspace and the other requires the source to commute with internal dynamics.

This is an inverse experiment. Its null hypothesis is a **proposed extra physical condition** on a scalar detector. A current can be physical, and a field may legitimately distinguish it. Even a metric theory can respond to currents and stresses. No general principle of gravity requires this null. The fixed-position control reverses a flow between two coincident internal stores, without reversing any spatial motion.

## 1 · One set of degrees of freedom

Use units with $\hbar=1$. Number the four bonds of T91 in table order. The field coordinates lie on that cycle with Pauli operators $X_x,Z_x$. In T94's transported frames keep all original six spectator spins in their lower indices. This is an invariant subspace. Retain every field configuration. With $f=1.2,\ \kappa=.45,\ g=.12$ use

$$
 F=-f\sum_x X_x-\kappa\sum_{x\sim y}Z_xZ_y
 -\tfrac12\sum_{x,\nu}d_{x\nu}c(Z_x),\qquad
 c(z)=\sqrt{(1+gz)^2+(gz/2)^2}.
$$

Now install resonant ports on the same bonds. An excitation occupies one slot $p$ on the two T95 rails at physical contact $x(p)=p\bmod4$. Its internal basis labels include a body store and a reference store. These are **added** local modes. We did not change the original unequal gaps to fake a resonance. The held test uses only slot 0, the moving test uses the eight slots. The mobile and held settings differ in the available exchanges. Within a setting, preparations change and the Hamiltonian stays fixed.

Write $P_p=|p\rangle\langle p|$, $L$ for the real rail Laplacian, $h$ for real symmetric internal energy, $V$ for a real symmetric source and $r$ for the sensor. Tensor identities are implicit. With $x(0)=0$ take

$$
 H=L+F+h+\sum_p P_p Z_{x(p)}V
 - fP_0\left(|+\rangle\langle-|_0(U-I)
              +|-\rangle\langle+|_0(U^T-I)\right).
$$

Here $+,-$ denote the **Z** eigenvectors. The last term replaces just one flip when the source is occupied. $U$ is a real orthogonal operation on internal labels with positive definite symmetric part. In the vacuum this modification vanishes. It can mix the two one-excitation states of a physical pair, extended by identity on empty and doubly occupied states. Such a rotation generally entangles the two stores, while passing a ground-branch test. $U=I$ is T94 transport in these frames. The extra restriction excludes reflections. The rail interaction in this theorem is independent of field and internal state. [T97](moving-exchange.md) changes it.

Take a normalized launch at slot 0, field in the product of $X=+1$ states, and storage in

$$
 w_\pm=(|a\rangle\pm i|b\rangle)/\sqrt{2},\qquad a\ne b .
$$

Use the same real ready state outside the two labels. The sign is a controllable local relative phase, including for nonadjacent labels in an internal reaction graph. Preparation, access to that phase, and the factorization are assumptions. For example $h=eI+jX$ exchanges two equal-gap levels. The initial contribution of $jX$ to the derivative of the population of $a$ is $\pm j$. These are opposite currents where that matrix element exists. For a missing edge this is a coherence test. Each spectral projector of **the whole real H** is real, even at degeneracy. Conjugation thus preserves all energy probabilities. This includes the work stored in contact terms, the field and reference. It says nothing about the preparation machines. Complex conjugation here refers to the chosen real basis.

A sensor reads $A=Z_r$. Alternatively measure the T93 spin at $r=2$ with conditional polarization
$m(z)=[b_r(1+gz)+\sqrt{1-b_r^2}\,gz/2]/c(z)$, $b_r=.52$. Its mean is $\bar m+\Delta m\langle A\rangle$ with $\bar m=(m(+)+m(-))/2$ and $\Delta m=(m(+)-m(-))/2\ne0$. The same calibration gives the T93 relative angle $2\arctan(\sqrt3\langle m\rangle)$ if coherent mark comparisons remain available. The spin reading alone suffices. No access to hidden storage at the receiving end is used.

## 2 · A two-copy test with no time label

Let $\rho_\pm$ include the launch and let $D(t)=\operatorname{Tr}(A\,e^{-itH}(\rho_+-\rho_-)e^{itH})$. Conjugation makes $D$ odd. For a finite Hamiltonian let $\mathcal T_H$ discard off-diagonal blocks between distinct total energies, preserving all degeneracies. This is also the infinite uniform time average. On one copy the two stationary sensor means agree.

Use two identical independent devices, both initialized at the same event. Take **one joint** projection $\mathcal T_{H_1+H_2}$ for each of the four input sign choices. Subtract the two opposite-sign sensor products from the two same-sign products. In formulas,

$$
 W_{ab}=\operatorname{Tr}\!\left[(A\otimes A)\mathcal T_{H_1+H_2}
 ((\rho_+-\rho_-)\otimes(\rho_+-\rho_-))\right]
 =\overline{D(t)^2}
 =\sum_\omega |D_\omega|^2 .
$$

The overline is the infinite average, and $D_\omega$ sums **all** amplitudes at the same signed gap. The last identity follows by expanding the finite Fourier series. Hence $W_{ab}=0$ iff $D$ vanishes identically. The corresponding spin-product contrast is $(\Delta m)^2 W_{ab}$. In each setting the two signs and the sensor bits can be kept as classical records and compared afterwards. This test is even under reversal of the time coordinate. It detects an effect without fixing its sign or choosing an arrow.

The input is a shared launch and a common unknown age at readout, or the equivalent joint stationary ensemble. Local sensor measurements are granted. They generally fail to commute with the field Hamiltonian and can exchange energy with the apparatus. It is a physical synchronization resource. Independent averages give zero. Even an arbitrarily small relative clock mismatch can eliminate all common nonzero gaps in the infinite average. A shared finite uniform window of width $T$ instead tests $T^{-1}\int_0^T D(t)^2dt$, still strictly positive for nonzero analytic $D$. Changing the second generator by operator norm $\epsilon$ changes that average product by at most $4\epsilon T$ by the unitary difference bound, with fixed states and norm-one sensors. A window needs a sampling mechanism. No finite apparatus that prepares the exact joint ensemble from scratch is claimed.

**Precision.** Four bounded product means with $N$ independent runs per setting have joint additive contrast error at most $\delta$ except with probability at most $8\exp(-N\delta^2/32)$ by Hoeffding. For $M$ distinct signed gaps within spectral width $B$, $|D^{(q)}(0)|\le\sqrt{M W_{ab}}\,B^q$. This gives a conservative lower bound on $W$ from any nonzero derivative. An approximate null need not usefully delimit a weak edge.

## 3 · Inverse theorem

Let $d$ be the field distance from 0 to $r$. Write $N_{xr}$ for the number of shortest field paths, including the empty one. For each reachable slot set $l_p$ equal to its rail distance from launch and $s_p$ equal to the field distance from $x(p)$ to $r$. Each rail hop projects to one field link or stays in place. Define

$$
 B_d=(4 f\kappa)^d N_{0r},\qquad
 C_d=\sum_{p:l_p+s_p=d}
 (4 f\kappa)^{s_p} N_{x(p)r}(2l_p+1)
 \binom{2l_p}{l_p}|(L^{l_p})_{p0}|^2 .
$$

Both are positive by the source term, even for a held source. Under A99,

$$
 \boxed{\quad W_{ab}=0\ \text{for all pairs}\quad
 \Longleftrightarrow\quad U=I,\quad [h,V]=0 .\quad}
$$

The leading possible derivatives giving the two steps are

$$
 D^{(2d+1)}(0)=-2f B_d (U-U^T)_{ab},\qquad
 D^{(2d+3)}(0)\big|_{U=I}=8 f C_d [h,V]_{ab}.
$$

In each formula all lower derivatives vanish under its hypotheses. Derivatives are a proof technique. No timed differentiation is needed to test an exact null.

**Proof.** Expand repeated Heisenberg commutators $\mathcal D_H O=i[H,O]$ backwards from $Z_r$. Until the first term acting on storage, only the field acts. To reach a fresh site requires first an $X$ flip at the current end, then a $ZZ$ interaction, giving $Z_y\mapsto-2fY_y\mapsto4 f\kappa X_yZ_x$. Each new end is a $Z$. A local longitudinal bias cannot replace either step. At minimum length only extensions along shortest paths occur. Every peeled $X$ has unit expectation in the ready field.

At the launch flip the modified term contributes $if(U-U^T)$ after taking the $X=+1$ field expectation, times $B_d$. The sign-pair difference on $i$ times a real skew matrix is minus twice its $ab$ entry. A first encounter with the longitudinal source at slot $p$ takes at least $2s_p+2$ steps, since one more flip is required to fail to commute with its $Z$. The resulting slot projector needs at least $2l_p$ rail commutators to bring both indices back to slot 0. All other interactions are diagonal in the slot. Since $s_p+l_p\ge d$, none contributes this early. A null on all pairs forces symmetric orthogonal $U$, hence identity by positivity of its symmetric part.

With $U=I$, the first longitudinal contribution at shortest length is $-4 f(4 f\kappa)^{s_p}N_{x(p)r}$ times $P_p V$ after field expectation. Every word containing no $h$ gives a polynomial in real symmetric $V$ on storage and is blind to the sign pair. Thus at least one further commutator is needed. At order $2d+3$ exactly one $h$ and $2l_p$ rail commutators remain. They commute as superoperators, giving $2l_p+1$ placements of $h$. The launch contraction of $\mathcal D_L^{2l_p}P_p$ keeps only the central binomial term because each side has to reach the source. It gives $\binom{2l_p}{l_p}|(L^{l_p})_{p0}|^2$. The remaining $i[h,V]$ yields the claimed positive coefficient. This proves necessity. For sufficiency diagonalize $h,V$ simultaneously in a real orthonormal basis. Every internal component has equal weight for the two preparations. Tracing out storage makes the entire rail and field state identical in the two trials at every time. This last direction holds for arbitrary additional storage-independent rail and field dynamics.

## 4 · What geometry of the allowed internal transitions buys

Suppose the off-diagonal support of $h$ is a connected graph with no triangle or four-cycle, and $V$ adds no new edges. This concerns **internal configurations**, distinct from the physical ring. On any two consecutive distinct edges $i,j,k$ there is only one common neighbor of $i,k$ and no direct edge. Therefore

$$
 0=[h,V]_{ik}=h_{ij}V_{jk}-V_{ij}h_{jk}.
$$

All edge ratios agree by connectivity. Write the common ratio $\alpha$. The diagonal $V-\alpha h$ commutes with $h$, making it a constant $\beta I$. A single edge works directly. Thus $V=\alpha h+\beta I$. Both constants are free, even $\alpha=0$.

For an error bound take $|[h,V]_{ij}|\le\epsilon$, $m,M$ the minimum and maximum nonzero off-diagonal magnitudes of $h$, $R$ its diagonal range, $D,D_e$ the graph and line graph diameters, and $\Delta$ the maximum degree. Choose any edge ratio as $\alpha$. Each ratio differs by at most $b=D_e\epsilon/m^2$ by walking along adjacent edges. On each edge the two diagonal residuals differ by at most $\epsilon/m+Rb$ from that commutator entry and triangle exclusion. Choosing $\beta$ at any vertex and bounding the row sum gives
$\|V-\alpha h-\beta I\|\le D(\epsilon/m+Rb)+\Delta Mb$.

**Failure on an internal square.** Use $h=.7I+.21X_1+.13X_2$, $V=.1I+.02X_1+.08X_2$. They commute, have the same edges and disagree on the relative cost of the two flips. Every sign test passes. Removing any coupling restriction also allows nonlinear functions of $h$. See [T97](moving-exchange.md) for a minimal additional transition and a residual failure involving motion.

## 5 · Reproduction and limits

Run **python3 check.py current_witness**. The [calculation](../simulations/current_witness.py) uses real symmetric Hamiltonians with complex preparations, complete diagonalization, direct nested commutators through seventh order and a separate projection of a small doubled system. Equal-gap grouping at tolerances $10^{-11}$ and $10^{-10}$ agrees to $10^{-10}$ in the tested cases. Very small splittings elsewhere could defeat this numerical classification. For $r=2$ with unit rail weights, $B_2=2(4f\kappa)^2$, and $C_2=B_2+12(4f\kappa)+120$ in the moving test. The two routes to slot 2 add in amplitude. Use $h=.70I+.175X$ and $\gamma=(c(+)-c(-))/(c(+)+c(-))$.

| Held or moving | Change from $V=\gamma h,\ U=I$ | $D^{(5)}$ | $D^{(7)}$ | $W_{01}$ | Signed angle difference at rate 1 |
|---|---|---:|---:|---:|---:|
| Both | None | 0 | 0 | below $10^{-25}$ | below $10^{-12}$ |
| Both | Drop the exchange part of $V$ | 0 | 0 | below $10^{-25}$ | below $10^{-12}$ |
| Held | Add $.12Z$ to $V$ | 0 | −3.76234 | .006757 | −.000822 |
| Moving | Add $.12Z$ to $V$ | 0 | −62.59728 | .010891 | −.002418 |
| Held | Rotate $U$ by .17 radians | 7.57764 | −250.674 | .010172 | .001833 |
| Moving | Rotate $U$ by .17 radians | 7.57764 | −280.984 | .017613 | .001165 |

The last column uses a separate exponentially distributed inspection of the field as in T95 and the angle of the averaged polarization in radians. It assumes a prepared direction of evolution and the sensor reading at that inspection. $W$ needs neither a rate nor an angle but requires shared preparation. In the disconnected **held** control the signal vanishes. A moving carrier can itself transmit information. The held test controls for this channel.

**Related work.** [Mahoney and Lent, eq. 38](https://doi.org/10.3390/sym14112253) analyze shortest-path Ising commutators. [Bartlett, Rudolph and Spekkens](https://arxiv.org/abs/quant-ph/0610030) discuss reference frames and joint averaging. [De Castro, Espinasse and Rochet](https://arxiv.org/pdf/1603.08113) study support-constrained identification from commuting matrices. [Zych and Brukner](https://arxiv.org/abs/1502.00971) formulate operator-level equivalence for quantum internal energy. The proposed result for review is the two-copy inverse criterion with separate tests of transport and the source, including the mixed rail and field path coefficient. No priority claim. Only the finite scalar steps in [Lean](../formal-proofs/ObserverGravity/MovingExchange.lean) are kernel checked.
