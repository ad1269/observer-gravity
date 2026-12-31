# T83 · What does exchanging the two observers actually test?

**P09d.14 under [A86](../assumptions/).** Compare two prepared collisions by reversibly switching which moving system enters an interaction. The same two systems supply the energy and recoil in both alternatives. A single return flag gives a conditional test of the full complex scattering law. In the relativistic two-to-three example of [T82](collision-kinematics.md) no common multiplicative dressing of a separable interaction can make all these tests pass, even allowing an arbitrary momentum-dependent two-by-two coupling matrix. A positive control includes interaction energy in the moving mass. For one choice of first-order vertex the tests force a strictly positive second-order elastic correction.

## 1 · Three meanings of switching

* **Describing one trial.** Relabel states and effects by the same unitary and the probabilities agree by cyclicity of trace. The same holds for a coherent quantum change of description with all devices transformed. This says nothing about a repeat of the experiment.
* **Interchanging identical copies.** The permutation commutes with $S\otimes S$ for every $S$, even for a law depending arbitrarily on the velocity of the pair relative to a medium. [T86](exchange-loops.md) quantifies how well a velocity dependence can hide.
* **Letting either moving system supply the collision.** Keep the apparatus and laws fixed and prepare two systems that have the same internal comparison data. Test whether which system is active can be detected. This is a new, falsifiable requirement. A failed test could also mean that the apparatus has a velocity-dependent response.

Work in $1+1$ dimensions in units $c_*=\hbar=1$ with the common free bands of T82. The very existence of a shared additive translation label, its orientation, the free mass shell and physical calibration of the comparisons are inputs. A normalized timelike reading has coordinates $(\cosh t,\sinh t)$ for a real number $t$ called rapidity. Its reciprocal score against another is $\cosh(t-s)$. Choose two marked standards a nonzero distance $d$ apart in this parameter. Their scores on a leg determine $\cosh t$ and $\cosh(t-d)$ in coordinates centered on the first standard. Subtraction fixes $\sinh t$ as well. Thus matched scores on **both** standards determine every leg up to a common shift once orientation is fixed. An interchange that reverses the order of the standards is a reflection. Requiring that transformation too would impose a parity test.

For unit rest energies take incoming rapidities $y\pm \operatorname{arcosh}(5/2)$ and outgoing $y\pm\operatorname{arcosh}(2),y$. All ten pairwise scores are independent of $y$. With $W$ the total invariant mass and $P$ the total momentum, $(E,P)=W(\cosh y,\sinh y)$, $W=5$. One reference is tagged through the reaction, from the first positive-relative leg to its positive-relative daughter. A second mark can be on the other incident leg. The tag costs no extra energy here. The reference momentum change on this specific outcome is $-0.559237$ at $y=0$ and $-1.074046$ at $y=\log 2$. A tagged leg is a material reference with a supplied readout, not a self-sufficient laboratory.

## 2 · A comparison that does not require boosting an output

Make two identical free rails with a scattering region on the first only. Use normalized incoming packets on both. In the sharp limit rail A carries $(W,y)$ and B carries $(W,z)$. Each contains the same internal channel preparation $x$, specified by relative data, with calibrated phases where needed. The free flight on the bypass is subtracted using a blank run. Use a degenerate control bit in $|+\rangle$.

1. On control 1 exchange **all** the incoming systems between the rails. On 0 leave them alone. The full swap $F$ commutes with both total free energy and momentum. For example $\exp[-i\pi(I-F)/2]=F$ gives an ideal bounded generator in integrated pulse units. Transport of momentum to the idle rail compensates the change in the active rail. In the example the active energy changes by $1.25$ and momentum by $3.75$, with the opposite change on the other rail.
2. Scatter on the active rail. Undo the controlled exchange on the entire outgoing spaces, including the three-particle sector. A switch moving only the two initial particles would leave a record of the path.
3. Project each rail onto its own original internal preparation, retaining its energy and momentum. Record the control sign jointly with both returns. Count all remaining events as other, even when a conversion succeeded.

In the ordered slots the alternatives at sharp labels are $S_y x\otimes x$ and $x\otimes S_z x$. Write $a_y=x^\dagger S_y x$. The three **unconditional** probabilities are
$$
 p_\pm=|a_y\pm a_z|^2/4,\qquad
 p_{\rm other}=1-(|a_y|^2+|a_z|^2)/2 .
$$
The joint minus probability is zero exactly when the complex return amplitudes agree. A bare minus count without the two returns can be nonzero even for identical interactions. The source, a common path phase, two switches, a second packet and the return tests are resources. The switches are ideal operations on asymptotic rails. Their synthesis by local autonomous observers remains open. In particular the apparatus must not leak a path-dependent recoil to an unobserved degree of freedom. The interaction can have nonlocal tails.

**Finite criterion.** On a calibrated $d$-dimensional channel block, test basis vectors and $(e_i+e_j)/\sqrt2,(e_i+i e_j)/\sqrt2$ for $i<j$. The $d^2$ joint minus nulls imply $S_y=S_z$ on that block. The basis fixes the diagonal. The other tests fix the sum and difference of each pair of transposed entries by complex polarization. Conversely equality suffices. If each minus probability is at most $\epsilon$, the diagonal defects are at most $2\sqrt\epsilon$ and the off-diagonal defects at most $8\sqrt\epsilon$ by the same subtraction. Leakage to untested channels need not agree unless these tests span the full space or both blocks are unitary. If they do, and matching works at every rapidity, the scattering operator in the representation with measure $dW\,dy$ commutes with shifts of $y$. A single rapidity step permits a periodic law. Two incommensurate steps at every starting point and continuity suffice by density. The comparison phases must be fixed independently of $S$. Coherently mixing two and three particles is a strong control assumption. T86 treats its absence.

**Packet correction.** For independent preparations with distributions $A,B$ in $(W,y)$, tracing the mechanical labels gives $D_{AB}=\mathbb E|a_u-a_v|^2/4$ for the joint minus event. Even an exactly covariant collision can give a false alarm because $W$ varies. Repeat with independent copies prepared from the same source on both rails. Then
$$
 D_{AB}-(D_{AA}+D_{BB})/2
   =|\mathbb E_A a-\mathbb E_B a|^2/4 .
$$
This subtraction cancels the spread without assuming a zero-width packet. Each raw probability estimated to absolute error $\epsilon$ gives error at most $2\epsilon$ in the excess. A null at one width only constrains the mean. Nulls for shrinking matched windows at all regular points recover the sharp test by continuity. This also follows almost everywhere by differentiation of locally integrable functions.

**Offset control.** If an unread recoil tag averages a probability into $J_d(y)=[p(y-d)+p(y+d)]/2$, a periodic defect can disappear exactly. For instance $p(y)=1/2+0.3\cos(\pi y/(2d))$ gives a constant. One further setting solves this special problem since
$$
 p(y)=J_d(y-d)+J_d(y+d)-J_{2d}(y).
$$
The errors add to at most three times the single-setting bound. Equal mixture weights and translated packet shapes are required. Two equal-$W$ systems at center rapidities $\pm d$ can supply the balanced offsets by randomly selecting the active rail. Changing to $2d$ costs $2W(\cosh 2d-\cosh d)$ more center energy. The identity applies to packet averages too.

## 3 · A two-to-three scattering law with the correct flux

Use distinguishable particles. At each total $P$ use internal mass $m$ and channel angles in the free spectral decomposition. The kinetic operator is multiplication by $h(m)=\sqrt{P^2+m^2}$. We give precise meaning to the Gaussian option in T82. Use a flat $dm$ representation, with the coarea density absorbed unitarily into the states. Select the even unit vector on the two incident directions and a normalized angular vector on the three-body shell. For example, in its rest frame use the polar angle of two independent momenta and flat normalized angular measure after absorbing the radial Jacobian. Strict radial growth of the energy away from zero gives one radius for each angle at $m>3$. Carry the angle by the matched relative rapidities. Take the constant vector on that circle. Every other angular combination is free. Use the squared radial form factors
$$
 \rho_2(m)=\frac{e^{-(m-2)}}{\sqrt{\pi(m-2)}},\qquad
 \rho_3(m)=e^{-(m-3)}
$$
above each threshold, zero below. These integrate to one, corresponding to Gaussians in radius $\sqrt{m-n}$ in one and two dimensions. This is a choice of interaction profile.

At fixed $P$ the change from the first particle's momentum to incident energy has Jacobian $|v_1-v_2|$. The two equal-mass roots have equal absolute derivative, so one incident direction has squared overlap $1/2$ with the even channel. The relative speed changes from $1.833030$ to $1.681679$ in §1. The invariant product $E_1 E_2 |v_1-v_2|$ stays fixed. In the $dm$ representation the remaining flux factor in going to $dE$ is $1/h'(W)$. All outgoing angles are counted. No fixed laboratory aperture has been imposed.

Consider $H_P=h(M_0)+F L F^\dagger$, where $M_0$ multiplies by $m$, $F$ inserts the two vectors $s_P(m)\sqrt{\rho_i(m)}$ in their separate channels and $L$ is a Hermitian matrix. At rest $s_0=1$, $L_0=g\sigma_x$, $g=1/2$. Take smooth positive common $s_P$ with square-integrable profiles, and first use $L=L_0$. At $W>3$ put
$$
 R_i=\rho_i(W)s_P(W)^2/h'(W),\quad
 G_i=\int\frac{\rho_i(m)s_P(m)^2\,dm}{h(W)-h(m)+i0}.
$$
Use $R,G$ for diagonal matrices. Summing the rank-two resolvent, as in [T75](mobile-junction.md), gives the bright block
$$
 S_P=I-2\pi i\sqrt R\,(L^{-1}-G)^{-1}\sqrt R,\qquad
 p_{2\to3}=|(S_P)_{32}|^2/2
$$
for a single incident direction. At $L=0$ take $S=I$. The sign $\operatorname{Im}G=-\pi R$ ensures unitarity. The stationary argument is fiberwise away from thresholds. No global trace-class assumption in total momentum is needed.

## 4 · A no-go theorem for a common change of strength or shape

**Claim.** Fix $P\ne0$. There is no function $s_P(m)$ in §3 and no constant-in-energy Hermitian matrix $L(P)$ giving $S_P(W)=S_0(W)$ for all $W>3$. This allows a different strength at each total momentum and even direct diagonal contacts. The unknown shape multiplying the two profiles is shared. This last restriction matters.

**Proof.** A singular $L$ has scattering correction of rank at most one, whereas the target has rank two. For the remaining case invert the scattering correction:
$$
 -2\pi i(S-I)^{-1}=R^{-1/2}(L^{-1}-G)R^{-1/2}.
$$
Equality of the off-diagonal entries with their rest values forces $s_P(W)^2/h'(W)$ to be constant for all $W>3$, since the rest off-diagonal is nonzero. Absorb this positive constant into $L$ and rescale the profiles. The entire three-particle profile must then obey $s_P(m)^2=h'(m)$ on its support. Hence $R_3=\rho_3(W)$.

Write $A=h(W),B=h(m)$. With the common pole subtracted, rationalization gives
$$
 \frac{h'(m)}{A-B}-\frac{1}{W-m}
   =-\frac{P^2}{B(WB+mA)} .
$$
The two imaginary parts agree. The right side extends smoothly across $m=W$. It follows that
$$
 (L(P)^{-1})_{33}=(L_0^{-1})_{33}
      -\int_3^\infty\frac{P^2\rho_3(m)}{h(m)[Wh(m)+m h(W)]}\,dm .
$$
The right side is strictly increasing in $W$. No constant can do this. This proof uses the upper channel to avoid assuming anything about the lower profile below the conversion threshold. The continuum of off-diagonal data fixed that shape first. Two measurements alone do not exclude an arbitrary shape.

**Why flux correction helps only initially.** With no dressing the subtracted kernel is instead
$$
 \frac{1}{A-B}-\frac{A/W}{W-m}=\frac{P^2}{W(WB+mA)}>0 .
$$
Even the first transition amplitude in $g$ picks up $A/W$. Dressing each vertex leg by $\sqrt{h'(m)}$ sets $R=\rho$ and removes that leading error. Intermediate virtual propagation still samples the entire profile. In the pure exchange model this first affects the elastic amplitude at order $g^2$ and the conversion amplitude at order $g^3$. A phase-sensitive comparison tests more than conversion alone.

**Independent bound-state test.** For bare or flux dressing with $L=L_0$, the pole below threshold solves $g^2 G_2 G_3=1$ with both $G_i<0$. At rest the product rises continuously from zero at energy $-\infty$ to infinity at $2^-$, since the lower density has a square-root singularity. The mass operator is at least $2-g>0$. At the rest pole $W_b$ and any $P\ne0$, the flux-dressed integrands have strictly larger absolute values by the first subtraction above. Bare ones are larger still. Monotonicity in energy implies a unique moving pole **below** $h(W_b)$. This statement does not require defining a positive invariant mass when a pole falls below $|P|$. The example in §6 stays above it. A moving bound state thus detects the defect without measuring inter-channel phases.

## 5 · A repair and a forced term

Change the way a rest interaction $gV$ is put in motion. Let $V$ exchange the two undressed normalized form factors with unit strength and write
$$
 M=M_0+gV,\qquad H_P=\sqrt{P^2+M^2}.
$$
By the invariance principle for wave operators, strictly increasing $h$ on these positive spectra gives the same scattering operator for $h(M),h(M_0)$ as for $M,M_0$. The perturbation of mass is finite rank in each fiber. Bound masses transform by spectral calculus. This is an established relativistic construction. Its use here is a positive control. It adds a nonseparable interaction to the moving Hamiltonian. We have not derived its uniqueness, a local field theory or cluster separability for arbitrary additional particles.

**What the exchange requirement itself fixes.** Consider small $g$ and allow
$H_P=h(M_0)+gB_P+g^2 C_P+\cdots$.
Compare each order, assuming a regular stationary expansion at the tested energy. Equality of the first amplitude requires the on-shell vertex to be $h'(W)V(W,W)$. Extend it off shell by a definite choice,
$$
 B_P(W,m)=D(W,m)V(W,m),\qquad
 D=\frac{W+m}{h(W)+h(m)} .
$$
This secant agrees with the required derivative at coincidence. It is an input away from coincidence. With this choice the **diagonal on-shell part** of $C_P$ is forced by the second amplitude. In channel $i$, let $j$ be the other channel. The iterated vertex contributes $\rho_i(W)\int \rho_j(m) D^2/(A-B+i0)\,dm$ before the external flux factor $1/h'(W)$. Matching the rest result requires
$$
 \boxed{\frac{C_{P,ii}(W,W)}{\rho_i(W)}
 =\int \rho_j(m)\frac{h'(W)-D}{W-m}\,dm
 =\int \rho_j(m)\frac{1-D^2}{2h(W)}\,dm>0}
$$
for $P\ne0$. The imaginary parts cancel because $D(W,W)=h'(W)$. The second equality follows by multiplying out $A^2-W^2=B^2-m^2=P^2$. The last sign uses $0<D<1$. This is an elastic correction even though the microscopic rest vertex only changes channel.

An independent check comes from squaring the positive control. At first order $\{h(M_0),B_P\}=\{M_0,V\}$ gives exactly the secant. At second order $\{h(M_0),C_P\}=V^2-B_P^2$ gives precisely the same diagonal integral. Thus for this extension one can **predict** a part of the moving interaction without postulating the full square root. Other off-shell extensions can change that prediction. On-shell constraints cannot in general fix an entire Hamiltonian.

## 6 · Numerical checks and counterexamples

Run **python3 check.py role_exchange**. [Code](../simulations/role_exchange.py) uses $W=5$, $y=0,\log 2$ (total $P=0,3.75$). The cutoff is one through $|P|=1$ and smoothly zero from 3. The conversion columns count one incident direction, including the undisturbed odd part. The joint flag uses the **even** input alone. The last column uses independent packets with uniform probability in $W\in[4.9,5.1]$ and in rapidity within $.04$ of the stated centers.

| Interaction | Conversion at rest | Conversion moving | Joint minus, sharp | Packet excess |
|---|---:|---:|---:|---:|
| Bare with cutoff | .01235052 | 0 | .000116607 | .000117831 |
| Bare, cutoff removed | .01235052 | .02188291 | .000064385 | .000065126 |
| Corrected leading flux | .01235052 | .01189088 | .000000675 | .000000674 |
| Interaction in mass | .01235052 | .01235052 | 0 | 0 |
| Momentum-dependent phase only | .01235052 | .01235052 | 0 | 0 |

The mass control has raw packet $D_{AB}=2.3100\times10^{-6}$ from spread alone. Its equality uses the analytic invariance principle in the implementation. In the last row conjugate that scattering matrix by $\mathrm{diag}(1,\exp(i\pi P/3.75))$. Single-channel returns miss the phase. Take $x=(1,1)/\sqrt2$ with an independent phase standard. The joint minus probability is now **.02470105**. Co-transforming the standard would erase this contrast. [T86](exchange-loops.md) distinguishes such conventions from observable loop phases.

| Pole test | Rest mass | Inferred mass at $P=3.75$ |
|---|---:|---:|
| Bare | 1.957370 | 1.734113 |
| Corrected leading flux | 1.957370 | 1.942913 |
| Interaction in mass | 1.957370 | 1.957370 |

At $W=5,P=3.75$ the forced corrections per external density for internal channels 2 and 3 are .04139941 and .03337685. The code checks the two integral forms independently. Principal values use the Gaussian Hilbert transform and exponential integral as in T82 plus the smooth corrections in §4. An independent Cauchy quadrature in $\sqrt{m-n}$ through 12 agrees within $2\times10^{-11}$ on the 36 checks. The radial weight at the cutoff is proportional to $e^{-144}$. Packet quadratures of orders 8 and 16 per dimension agree within $10^{-11}$. A separate diagonalization discretizes radius on $[0,6]$ with 64 and 112 Gauss nodes per channel. All three inferred masses agree with their integral or spectral predictions within $10^{-11}$. Symmetric matrix differences with steps .01 and .02 and Richardson cancellation reproduce the linear and quadratic square-root coefficients within $2\times10^{-8}$ entrywise. These are numerical checks, without certified error bars. A very small nonzero flag can require many trials, especially against the packet background.

**What has been established.** The rail test infers scattering covariance on calibrated accessible channels if its nulls hold. The counterexamples make the nulls extra physical information. [T84](local-clock.md) tests a local phase comparison without the rail switches. [T85](record-transport.md) derives a common spatial map under a sharp symmetry hypothesis on a lattice. They are separate constructions. The T78 lattice does not acquire relativistic bands from these results. The time ordering of controls, relative phase preparation, common transport and relativistic free kinematics still have to coexist in one device. No gravitational source or metric response has been inferred.

**Proof scope and prior work.** [Lean](../formal-proofs/ObserverGravity/RoleExchange.lean) checks finite identities including rationalization, the second-order numerator, packet subtraction, polarization and a finite positive-sum obstruction. Smooth scattering, apparatus assumptions and the integral argument remain analytical. See [Giacomini, Castro-Ruiz and Brukner](https://arxiv.org/abs/1712.07207) for quantum reference frames, [Andersson, Jex and Barnett](https://arxiv.org/abs/quant-ph/0208153) for interferometric comparison, [Ivanov](https://arxiv.org/abs/1201.5040) for scattering phases, [Polyzou and Elster](https://arxiv.org/abs/1404.2365) and [the invariance principle](https://homepage.physics.uiowa.edu/~wpolyzou/papers/jlab.pdf) for relativistic reaction theory. The comparison protocol, common-profile obstruction and secant-vertex test in this specific model are candidates for independent review. No priority claim.

**Next falsifier.** Relax the shared dressing to independent functions for the two channels. Test whether both normalized principal values and their on-shell product can agree simultaneously. Compare with the bound pole and require the same calibration to survive adding a noninteracting spectator.
