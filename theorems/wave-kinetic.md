# T56 · What survives when a wave couples to kinetic and bond energy?

**Analytic obstruction under [A59](../assumptions/).** In three or four spatial dimensions, no choice of translated local kinetic, stiffness and force couplings in the single scalar class below makes the distant charge proportional to the complete static energy for all weak held sources. This includes anisotropic couplings. In three dimensions, after the leading attraction is calibrated, the discrepancy in the two-source energy Hessian averaged over axial placements is

$$
-\frac{d^2}{64\pi^3 J^{3/2}r^3}+o(r^{-3}).
$$

Here $d$ is the stiffness perturbation evaluated on a constant field. Setting it to zero loses the leading binding response. This extends [T54](wave-vacuum.md). The vacuum term itself has a familiar continuum precedent in the weak-coupling scalar Casimir energy, [Wagner, Milton and Parashar, §3](https://arxiv.org/abs/0811.2442). The question here is whether that term can be reconciled with a separately measured monopole. No priority claim.

## 1 · The experiment

Use lattice spacing and $\hbar$ equal to one, measured frequencies in fixed units. Two controllable held contacts have weak strengths $k_i,k_j$. Vary their positions and compare the mixed ground-energy derivative against the mixed derivative of the monopole measured by a third weak contact. For the test to succeed at every separation, their ratio must equal the single-contact energy calibration whenever the denominator is nonzero.

On a periodic cubic lattice in dimension $D$ let $L=\Omega I+J\Delta$, with $\Delta$ positive, $\Omega,J>0$. Take a real, time-reversal-even quadratic field with conjugate variables $\phi,\pi$,

$$
H=\tfrac12\pi^T B\pi+\tfrac12\phi^TS\phi-\sqrt2 b F^T\phi+U,\qquad b\ne0,
$$

$$
B=I+\sum_i k_i P_i,\quad S=L+\sum_i k_i V_i,\quad
F=\sum_i k_i f_i,\quad U=a\sum_i k_i .
$$

The real symmetric matrices $P_i,V_i$ and vector $f_i$ are translates of fixed finite stencils of bounded coefficients. Normalize $\mathbf1^Tf_i=1$, write $w_i=V_i\mathbf1$, $d=\mathbf1^T w_i$. The stencils need no reflection symmetry. An example has $P_i$ proportional to the site projector and $V_i$ equal to $d$ times that projector plus arbitrary incident squared differences. Smooth higher powers in the sources with finite interaction range are allowed since their mixed vertex at disjoint distant sites vanishes. Keep finite source support and positive $B,S$. Differentiate, take infinite volume, take $\Omega\downarrow0$, then increase separation. We assume fixed vertices across the limits.

With $G=L^{-1}$, $h=S^{-1}F$, define

$$
q=F-(S-L)h,\qquad Q=\mathbf1^T q,\qquad h=Gq .
$$

The mean field is $\sqrt2 b h$. Subtract only the unloaded vacuum. The ground energy and isolated calibration are

$$
E=U-b^2 F^T h+W,\qquad W=\tfrac12\operatorname{Tr}
(\sqrt{B^{1/2}SB^{1/2}}-\sqrt L),\qquad
A=E_i(0)=a+\tfrac14\operatorname{Tr}(P_i\sqrt L+V_iL^{-1/2}).
$$

Subscripts denote derivatives in $k$. Thus $Q_i(0)=1$. At disjoint supports,

$$
E_{ij}(0)=-2b^2 f_i^TG f_j+W_{ij}(0),\quad
Q_{ij}(0)=-w_i^TG f_j-w_j^TG f_i .
$$

For a distant identical probe at $x$, the contact transition per unit strength changes by $-2b^2 f_x^Th+b^2 h^TV_xh+W_x(k)-W_x(0)$. The first term is asymptotic to $-2b^2 Q G(x)$ for nonzero $Q$. For zero $Q$ the leading coefficient vanishes. The other terms are $o(G(x))$ along the test axes by §3. An internal transition with a fixed bare gap decoupled from the field has zero shift, even at equal unloaded frequency. Counting the energy of a bypass battery can equally spoil the comparison. No integrated clock apparatus or claim about the fastest signal is implicit here.

## 2 · Two independent expressions for the vacuum response

Choose real orthonormal free modes with frequencies $\omega_m$. In that basis define

$$
C^i_{mn}=\frac{(V_i)_{mn}}{\sqrt{\omega_m\omega_n}}-
\sqrt{\omega_m\omega_n}(P_i)_{mn}.
$$

The pair-creation part of the quadratic derivative is $\frac14\sum_{mn} C^i_{mn} a_m^\dagger a_n^\dagger$. The two contractions and two differentiations give

$$
W_{ij}(0)=-\tfrac14\sum_{mn}\frac{C^i_{mn} C^j_{mn}}{\omega_m+\omega_n}.
$$

For a uniform rescaling of the whole free Hamiltonian $P=I,V=L$ this amplitude vanishes. An exact change of variables $B=e^{-2K}$, $S=e^KLe^K$ with diagonal $K$ also leaves every frequency invariant. Its stiffness derivative has $d=0$ after gap removal.

Equivalently put $G_\nu=(L+\nu^2 I)^{-1}$, $M_i=V_i-\nu^2 P_i$. For disjoint stencils the trace-log identity gives

$$
W_{ij}(0)=-\frac1{2\pi}\int_0^\infty
\operatorname{Tr}(M_i G_\nu M_j G_\nu)\,d\nu .
$$

Indeed integrate the log determinant ratio of $B^{1/2}SB^{1/2}+\nu^2 I$ to $L+\nu^2 I$ with measure $d\nu/(2\pi)$. Factor the numerator determinant into $\det B$ and $\det(S+\nu^2 B^{-1})$. Both the mixed log determinant of $B$ and the mixed vertex of $B^{-1}$ vanish at separated sites. This derivation keeps the full zero-point energy.

In $D>2$ the finite-support restriction of $G_\nu$ stays bounded at low frequency in the stated limits, by integrability of $1/|p|^2$. Thus the support resolvent series converges uniformly at sufficiently weak coupling. Also $S\ge cL$ for some $c>0$, by the same bound on the restricted inverse. At high frequency the original log determinant ratio and its first two derivatives are $O(\nu^{-2})$ by the bounded finite-rank perturbation expansion. These bounds justify the indicated derivatives and limits. In $D=2$ the normalized force gives an infrared divergent static Green term at zero load. The same unrenormalized weak static expansion is unavailable.

## 3 · A long-distance term insensitive to derivative couplings

For separation $r e_1$ plus any fixed offset $v$, evaluation of the first Fourier integral yields

$$
G_\nu(r e_1+v)=\int_{[-\pi,\pi]^{D-1}}\frac{d^{D-1}\theta}{(2\pi)^{D-1}}\,
\frac{e^{-(r+v_1)\kappa+i\theta\cdot v_\perp}}{2J\sinh\kappa},
\qquad
\kappa=2\operatorname{arsinh}\left(\tfrac12\sqrt{\nu^2/J+4\sum_j\sin^2(\theta_j/2)}\right)
$$

in the gapless bulk, $r>|v_1|$. Set $\nu=\sqrt J\,u/r$ and $\theta=y/r$. Then $Jr^{D-2}G_\nu\to g_D(u)$ independently of $v$, where

$$
g_D(u)=\int_{\mathbb R^{D-1}}\frac{d^{D-1}y}{(2\pi)^{D-1}}
\frac{e^{-\sqrt{u^2+|y|^2}}}{2\sqrt{u^2+|y|^2}} .
$$

For bounded $\nu$, $\kappa$ is comparable to $\sqrt{\nu^2/J+|\theta|^2}$. The rescaled integrand is dominated by $C e^{-c(u+|y|)}/|y|$, integrable for $D>2$. Above a sufficiently large fixed frequency the factor $e^{-\kappa}\le J/\nu^2$ gives an exponentially small integrated tail even with the polynomial vertices. Thus each cross-block Green matrix tends after rescaling to $g_D(u)$ times the all-ones matrix. In the trace only $d^2$ remains at leading order,

$$
W_{ij}(0)= -\frac{d^2}{2\pi J^{3/2}}r^{3-2D}
\int_0^\infty g_D(u)^2\,du +o(r^{3-2D}).
$$

In $D=3$, $g_3=e^{-u}/(4\pi)$. In $D=4$, $g_4=uK_1(u)/(4\pi^2)$ and the coefficient is $-3d^2/(1024\pi^3 J^{3/2})$. The same two cross-block bounds give $W_x(k)-W_x(0)=O(r^{3-2D})$ at a remote probe. In the resolvent identity the two blocks are joined by a finite-support scattering matrix bounded at low frequency and at most polynomial at high frequency for fixed weak sources. The quadratic mean-field term is $O(r^{4-2D})$.

## 4 · Can anisotropic static fields hide the discrepancy?

Average over separations $r e_\ell$ and $-r e_\ell$ along all $D$ axes, holding both stencils fixed in the laboratory. For every fixed offset $v$ the static kernel has

$$
\overline{G(r e+v)}=G(r e_1)+O(r^{-D-2}).
$$

To see this, average over all signed permutations of $v$ inside the transfer formula at $\nu=0$. This is equivalent by cubic symmetry. The extra factor is

$$
1+\frac{|v|^2}{2D}(\kappa^2-|\theta|^2)+O(|\theta|^4)=1+O(|\theta|^4).
$$

Here $\kappa^2=|\theta|^2+O(|\theta|^4)$. Integrating as in §3 gives the bound. This step matters because an unaveraged quadrupole can have the same $r^{-3}$ order as the vacuum term in three dimensions.

By summing over the two finite stencils,

$$
\overline{E_{ij}-A Q_{ij}}=2(Ad-b^2)G(r e_1)+\overline{W_{ij}}+O(r^{-D-2}).
$$

The leading static term forces $Ad=b^2$ and hence $d\ne0$. In $D=3,4$ the negative vacuum term then dominates the static remainder. This contradicts equality at every separation. With point forces and $w_i=d\,\delta_i$, the static remainder is exactly zero in any $D>2$.

The [T53](harmonic-binding.md) visibility premise also fails for $D=3$, $A\ne0$ with all weak signed loads and arbitrary finite separations. The positive Gaussian precision $R$ obeys $RBR=S$, hence $R^2\ge cL/\|B\|$ and $R\ge c'\sqrt L$. The overlap bound of [T54 §3](wave-vacuum.md) still forces equal $Q$ for residual visibility. If equal $E$ always implied equal $Q$, local inversion on one contact would give $E=F_*(Q)$ near zero. The extra Hessian term $F_*''(0)$ would be constant in separation, hence zero by decay. The same contradiction follows. This implication uses the logarithmic overlap divergence specific here to three dimensions.

## 5 · Checks and limits

Run **python check.py wave_kinetic** with [the deterministic script](../simulations/wave_kinetic.py). A 12-site ring at $\Omega=1/4,J=1$ compares the spectral sum, frequency integral and Richardson differences of exact mode sums at steps 0.004 and 0.008. Errors relative to the spectral sum are below $10^{-13}$ and $10^{-9}$ in absolute units respectively. A local squeeze gives zero to rounding.

In the 3D gapless lattice set $J=1$. The columns give $-64\pi^3r^3 W_{ij}$. Use site stiffness $d=1$, kinetic coefficient 0.8 and each adjacent squared-difference coefficient 0.4 when present.

| $r$ | Site only | All three | Omit site |
|---:|---:|---:|---:|
| 8 | 1.013467 | 1.073967 | 0.003455 |
| 16 | 1.003217 | 1.016291 | 0.000168 |
| 32 | 1.000796 | 1.003956 | 0.00000994 |
| 64 | 1.000199 | 1.000982 | 0.000000613 |

Changing the scaled integration cutoff and Gauss order from (32,40) to (48,64) moves the entries by less than $8\cdot10^{-7}$. This is a convergence check, not a rigorous error bound. The script also tests a two-site-length offset under axial averaging, the 2D logarithm and the 4D site coefficient. These are analytic arguments and numerical checks. No spectral or asymptotic step is formalized here.

**Scope and next test.** The single field, regular local vertices, source class and fixed free dynamics are substantive assumptions. Additional fields with independent vacuum contributions or a physical constraint relating readout to energy lie outside the proof. Test whether a compensating sector preserves both ground energy and record overlap. A cancellation in the spectrum alone does not supply a clock, an independent spatial generator or a tensor field.
