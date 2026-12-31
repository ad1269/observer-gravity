# T49 · Two finite loads test universal propagation

**P09d.4, pinned sector under [A52](../assumptions/).** Give the two [T37](incidence-front.md) networks the same conserved source and equal increases in the number of active contact addresses. Must two observers see the same response to this load? **No.** Even a cubically symmetric allocation can split the fronts at first order. Conversely, within a fixed linear allocation rule, matching mixed echoes along the three axes at any two distinct positive loads forces the same fractional increase on every link. Two suitably chosen face directions already suffice. Matching at a single load or matching all first derivatives can fail this stronger test.

## 1 · A common resource

Retain T37's three-dimensional cells and balanced hopping. Carrier 1 has three axial links of bare squared hopping one. Carrier 2 has three axes of squared hopping $1/2$ and six steps $e_i\pm e_j$ for $i<j$ of squared hopping $1/8$. Write $r_a$ for a step and $g_{0a}$ for its bare hopping. Each species has its own conserved number. In each cell a separate pinned register holds a conserved charge $q$, uniform across the patch. Set $u=q/n$ for a fixed positive integer $n$.

A link has $m$ active addresses with equal signed hopping magnitude $g_{0a}\sqrt{m_0}/m$ per address at each end, opposite signs as in T37. A unit-amplitude cell excitation couples only to the normalized uniform link state. Its squared hopping is $g_a^2=g_{0a}^2 m_0/m$. This is the coherent budget of [T31](slot-reference.md) with a single cell address. Specify the microscopic allocation before testing echoes.

| Network | Bare addresses per link $m_0$ | Loaded $m$ | Fixed totals |
|---|---:|---:|---|
| 1 | $3n$ | $3n(1+u x_i)$ | $\sum_i x_i=3$ |
| 2 | $n$ | $n(1+u y_a)$ | $\sum_a y_a=9$ |

Coefficients are nonnegative. Use integer counts at both loads and preallocate enough slots for the largest tested setting on each link. Each species uses one cell mode, $9(n+q)$ active link modes and $18(n+q)$ endpoint couplings per cell. One finite source register controls both species' incident allocations at the link origins. In a null control leave all extras idle.

**Energy.** In units $\hbar=1$ use source energy $3q$ per cell, on-site energy $5$ per excited mode and an interaction $u/4$ per excited mode, controlled by the same charge. Include the loaded hopping itself in the total Hamiltonian. A vacuum with pinned source has extensive energy. Relative one-particle energies lie within $2\sqrt{\sum_a g_a^2}$ of $5+u/4$, giving a positive gap. Empty address hardware has zero assigned energy. The scalar charging term alone is a phase within a fixed number sector. No work is switched during propagation. Changing $q$ means comparing prepared sectors, with externally supplied source work. Recoil is absent.

The uniform pinned sector factors out, preserving the empty probe detector. The T37 weighted upper bound stacks all address rows in quadrature, since $m$ times the squared address hopping gives $g_a^2$. The one-particle bright sector attains the bound. Thus

$$
A_j(u)=\sum_{a\in j}g_a^2 r_a r_a^T,\qquad A_1(0)=A_2(0)=I.
$$

Take the bulk ballistic limit at each fixed setting first. Derivatives refer to the smooth continuation of the slot formula, approachable along rational loads using growing hardware. The reader, moving relay, clock calibration and the preparation and collection cost of T37 remain external. This is a prediction for those protocols.

## 2 · What the anchor reads

At velocity $b v$ with unit $v$ and $b>0$ strictly inside both fronts, [T36](echo-geometry.md) gives the mixed log return ratio

$$
L_v=\log\frac{1-b^2 v^T A_2^{-1}v}{1-b^2 v^T A_1^{-1}v},\qquad
L'_v(0)=\frac{b^2}{1-b^2}v^T(A'_2-A'_1)v .
$$

Clock rescaling at the relay cancels. Each individual ellipsoid passes triangle reversal. The following tests use $x_i=1$ except in the null control.

* **Null and common.** Idle extras give $I$ on both. Uniform fractional allocation $y_a=1$ gives $I/(1+u)$ on both.
* **Accidental crossing.** Set $y=2$ on axes and $1/2$ on diagonals. Then $A_2=I[(1+2u)^{-1}+(1+u/2)^{-1}]/2$. At $b=1/2$ every log slope is $-1/12$. Yet both fronts equal $I/2$ at $u=1$.
* **Two-link change.** Change only $y_{12+},y_{12-}$ from one to $2,0$. Every axial slope vanishes while the normalized $e_1+e_2$ slope is $-1/12$ at the same boost.
* **All slopes agree.** Take axial $y=(1,1/2,3/2)$ and diagonal pairs $12,13,23$ with both signs assigned $2,0,1$ respectively. Then $A_2-A_1=u^2\operatorname{diag}(1/2,3/8,3/8)+O(u^3)$. Even the complete linear response misses this split.

## 3 · Why two positive loads suffice

For carrier 2 write $R$ with rows $g_{0a}r_a^T$ and $Y=\operatorname{diag}(y_a)$. Then $R^TR=I$ and $A_2=R^T(I+uY)^{-1}R$. For any unit $v$ define

$$
h_v(u)=\frac{v^T(A_2^{-1}-I)v}{u}
=\min_{R^Tz=v}\left(\frac{\|z-Rv\|^2}{u}+z^TYz\right).
$$

Indeed the minimizer is $z_u=(I+uY)^{-1}RA_2^{-1}v$, by completing the square. The orthogonal decomposition $z=Rv+(z-Rv)$ gives the displayed form. This is the same quadratic minimization idea as [Thomson's principle](https://arxiv.org/abs/1206.3856) with different linear constraints.

At $0<s<t$, test the old minimizer at $t$. Then

$$
h_v(s)-h_v(t)\ge (1/s-1/t)\|z_s-Rv\|^2 .
$$

Matching the two mixed returns at both loads on axis $i$ forces $h_{e_i}(s)=h_{e_i}(t)=x_i$. Consequently $z_s=Re_i$. The minimizing equation gives $YRe_i$ in the range of $R$. With all three axes, $YR=RZ$ for $Z=R^TYR$. The axial rows force $Z$ diagonal. Each diagonal step equates the two corresponding diagonal entries and its own $y_a$. Connectivity and the totals force every $y_a=1$, hence every $x_i=1$. The inequality also bounds the optimizing flow's displacement from measured slope errors. No energy law here forces the two coincidences.

**Four comparisons suffice.** Instead use just $v=(e_1+e_2)/\sqrt2$ and $w=(e_2+e_3)/\sqrt2$ at both loads. Carrier 1 has inverse slope $\sum_i v_i^2 x_i$ independent of load, and likewise for $w$. Hence $YRv$ and $YRw$ lie in the range of $R$. With $a_i$ the axial entries of $Y$, the axial rows imply $YRv=R\operatorname{diag}(a_i)v$, and likewise for $w$. On any coordinate pair $i,j$ the two restricted vectors $(v_i,v_j),(w_i,w_j)$ are independent. Each diagonal row therefore forces $a_i=a_j=y_{ij\pm}$. This fixes all $y$ to one. The two echoes then give $x_1+x_2=x_2+x_3=2$ and the total fixes all $x$ to one. For general unit $v,w$, sufficient conditions are $v_i w_j-v_j w_i\ne0$ for every pair and independence of the three rows $(1,1,1),(v_i^2)_i,(w_i^2)_i$. These tests require a boost inside both fronts at both settings. The first face direction alone misses $x=(3/2,1/2,1)$ with $y$ uniform even at every admissible load.

**Independent six-direction certificate.** Add the normalized pair sums at each load, identifying both full inverse matrices and hence both fronts. On each axis the second front's diagonal is a weighted mean of $f_u(y)=1/(1+uy)$ with weights $g_{0a}^2$ on incident steps summing to one. For $x=x_i$,

$$
f_t(y)-f_t(x)-\frac{t(1+sx)^2}{s(1+tx)^2}[f_s(y)-f_s(x)]
=\frac{t(t-s)(x-y)^2}{(1+tx)^2(1+ty)(1+sy)} .
$$

Equality of both means forces every incident $y=x$. [Lean](../formal-proofs/ObserverGravity/IncidenceLoad.lean) proves this row rigidity on cleared integer inputs, propagation across shared links, a crossing witness and the scalar zero-residual step of the three-axis argument. The matrix and measurement arguments are analytic.

## 4 · Stress and reproduction

Run **python check.py incidence_load**. The [script](../simulations/incidence_load.py) uses exact symbolic tensors and minimizers. At $n=2$, $q=0,2,4$ it reconstructs 30 tensors by upper-band spectroscopy at wave numbers 0.001 and 0.002, then solves 90 mixed returns by ray intersection. Absolute tolerances are $10^{-10}$ and $2\cdot10^{-9}$. Positive-load extrapolation at $10^{-4},2\cdot10^{-4}$ agrees with leading coefficients within $5\cdot10^{-7}$. No sampling.

At common $u=1$ test the [T29](mixed-shift.md) reverse leg with central-difference translation on every orbital. The vertex from $p$ to $p+k e_1$ is $[\sin p_1+\sin(p_1+k)]I/2$. Between upper-band states, the commutator with the uniform Hamiltonian divided by $k$ tends to $-\sin p_1\,\partial_1\omega(p)$. At $p=(0.5,0.2,0.3)$ the centered estimates at $\pm10^{-5}$ give $-0.265751,-0.263011$, within $10^{-8}$ of the respective formulas before rounding. Both violate the zero reverse target. This tests the chosen translation only. The two-load criterion is conditional on fixed routing and the bright-mode law. A uniform change of speed supplies no curvature, gravitational field equation or selection of dimension. No priority claim.
