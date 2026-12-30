# T26 · Does eliminating instantaneous exchange fix the tensor speed?

**No in the prescribed-source sector.** For every $a,b>0$ in
[T25](constraint-gain.md), the retarded tidal force and the exchange
between two conserved external sources have only the tensor wave cone
$c=\sqrt{ab}$. In matter units this can be narrower or wider than the
speed-one cone. A compact quadrupolar pulse distinguishes all three
cases with one coupling calibration. This control leaves dynamical
consistency to [P09c](../open-problems/P09.md). A separate cubic
calculation below forces equal speeds if **two** specified integrated
charges survive interactions with regular corrections.

## Precise test

Use [A26–28](../assumptions/) in the energy branch of T25.
On $\mathbb R^3$ compare two histories differing by an arbitrary
smooth, spacetime-compact prescribed source with
$\dot\rho=-\nabla\cdot j$, $\dot j=-\operatorname{div}\sigma$,
$\sigma=\sigma^T$. Fix the local representatives

$$
 Q=\alpha\rho,\qquad S=-\alpha j/a,\qquad T=\alpha\sigma/a,
 \qquad G=\alpha^2/a>0.
$$

Extending the packet monopoles to these local vertices is an input.
Take zero difference in past data, no incoming wave, and freely
falling infinitesimal pairs of initially comoving test packets.
Ignore their stress and recoil. A changing isolated net charge would
violate the first continuity law. Even a compact redistribution with
nonzero dipole acceleration would violate the second. We therefore
use a quadrupole. A nonzero tidal difference before the tensor front
for any such pair would falsify the support claim.

## Exact linear calculation

Use the T25 representative with the redundant $d$ term removed.
The matter Hamiltonian gives the metric perturbation in signature
$(-,+,+,+)$,

$$
 \gamma_{00}=-2\alpha n,\qquad \gamma_{0i}=\alpha\beta_i/a,
 \qquad \gamma_{ij}=2\alpha h_{ij}/a .
$$

For separation $X$ at rest the first-order relative acceleration
in a local inertial frame is $-E X$, where

$$
 E_{ij}=R_{0i0j}=\partial_{(i}\dot\gamma_{j)0}
       -\tfrac12(\partial_i\partial_j\gamma_{00}+\ddot\gamma_{ij}).
$$

Parentheses include a half. This curvature is unchanged by
$\delta\gamma_{\mu\nu}=2\partial_{(\mu}\zeta_{\nu)}$.
Indeed the linear T25 gauge changes are
$\delta h=\partial_{(i}\xi_{j)}$, $\delta\pi=-C^*\theta/a$,
$\delta\beta=\dot\xi+\nabla\theta$, $\delta n=-\dot\theta/a$,
with $\zeta=(\alpha/a)(\theta,\xi)$ as a covector. Directly using
Hamilton's equations gives the independent cancellation check

$$
 E=\frac\alpha a\left[c^2(K_0 h+I Q/2)
                    -a(T-I\operatorname{tr}T/2)\right].
$$

Here $\operatorname{tr} K_0 h=-C(h)=-Q$. Neither an isolated lapse
nor a spatial transverse projection measures this force.

**Wave equations.** Choose the multiplier evolution

$$
 \dot\beta=c^2(2\operatorname{div}h-\nabla\operatorname{tr}h)-a\nabla n,
 \qquad \dot n=-c^2\operatorname{tr}\pi/2.
$$

With $L=\partial_t^2-c^2\Delta$, the gauge variations of the
two residuals (left minus right) are $L\xi$ and $-L\theta/a$.
Thus these conditions are reachable with retarded gauge parameters.
Differentiation gives

$$
 Lh=a(T-I\operatorname{tr}T/2)+c^2 I Q/2,\qquad
 L\beta=2c^2 a S,\qquad
 Ln=-c^2(bQ+\operatorname{tr}T)/2 .
$$

In $\ddot h$, the gradient terms from $K_0$ and $C^*n$ cancel
against the symmetric derivative of $\dot\beta$. In $\ddot\beta$,
the trace momentum gradient cancels against $-a\nabla\dot n$.
These equations hold for the solution of the original first-order
system. For each Fourier mode this is a linear initial value problem,
and the residuals satisfy $\partial_t(D-S)=0$ and
$\partial_t(C-Q)=a\nabla\cdot(D-S)$. Hence the constraints hold from
zero past data. The retarded wave solutions determine the fields,
and $\dot h$ determines $\pi$. This construction needs no elliptic
boundary signal. For a separate static check, decaying pressureless
data give $\Delta(\alpha n)=Gc^2\rho/2$, the attractive T25 sign.

Writing $s=\operatorname{tr}\sigma$ gives

$$
 L(\gamma_{00},\gamma_{0i},\gamma_{ij})
 =G\left(c^2(c^2\rho+s),-2c^2 j_i,2\sigma_{ij}+I_{ij}(c^2\rho-s)\right).
$$

Local derivatives preserve retarded support. A second source with
primed components reads $-\gamma_{\mu\nu}{\tau'}^{\mu\nu}/2$ in its
Hamiltonian, with $\tau'=(\rho',j',\sigma')$. Integration against a
conserved compact test source kills pure gauges. Explicitly the
response is $-G$ times

$$
 \sigma':W\sigma-\tfrac12s'Ws
 -2c^2 j'\cdot Wj+\tfrac{c^2}2(\rho'Ws+s'W\rho)
 +\tfrac{c^4}2\rho'W\rho,\qquad W=L^{-1}_{\rm ret}.
$$

This is a directed response. A quadratic exchange action uses a
symmetric Green prescription and the corresponding double-counting
factor. The numerator in either case has no inverse Laplacian.

## A finite-distance experiment

Let $A=\operatorname{diag}(1,-1,0)$ and $\psi=f(t)g(|x|)$.
For arbitrarily small amplitude $\epsilon$ take

$$
 (\rho,j,\sigma)=\epsilon\,
 (A:\nabla\nabla\psi,-A\nabla\dot\psi,A\ddot\psi).
$$

Both conservation laws follow by commuting derivatives. All three
components are nontrivial. This is a signed difference of profiles
with zero integrated energy and momentum. A common static density
can dominate the perturbation on its support. No preparation by a
positive-energy dynamical Klein–Gordon field is claimed.

Use a common length unit and its speed-one crossing time. Set
$B(z)=\exp(1-1/(1-z^2))$ for $|z|<1$, zero elsewhere, and
$f(t)=B(t-1)$, $g(r)=-\partial_r B(r/R)/r$ with the smooth limit
at zero, $R=1/2$. The retarded kernel
$\delta(t-|x|/c)/(4\pi c^2|x|)$ gives, for $r>R$,

$$
 u=W\psi=F(t-r/c)/r,\qquad
 F(v)=\frac1{2c^2}\int_{-R}^R B(y/R)f(v-y/c)\,dy.
$$

Indeed angular integration replaces the polar cosine at source
radius $s$ by the distance $r+y$, leaving the radial weight
$\int_{|y|}^R s g(s)\,ds=B(y/R)$. At the detector $(0,0,r)$,

$$
 \frac{E_+}{G\epsilon}
 =2c^2\frac{\partial_r\ddot u}{r}
 -c^4\left(\frac{\partial_r^2u}{r^2}-\frac{\partial_r u}{r^3}\right)
 -\partial_t^4u
 =-\left(\frac{F^{(4)}}r+\frac{2cF^{(3)}}{r^2}
 +\frac{3c^2F''}{r^3}+\frac{3c^3F'}{r^4}+\frac{3c^4F}{r^5}\right),
 \qquad E_+=(E_{xx}-E_{yy})/2 .
$$

The lapse term uses $(\partial_x^2-\partial_y^2)^2u=
4(\partial_r^2u/r^2-\partial_r u/r^3)$ on axis. All near-field terms
are retained. The exact front is $(r-R)/c$ and the pulse vanishes
after $2+(r+R)/c$. Indeed $F$ is strictly positive between the
corresponding retarded times and flat at both endpoints. If $E_+$
vanished on an initial open segment inside the front, uniqueness
for the displayed fourth-order ODE with zero initial jet would
force $F=0$ there.

**Numerical samples of $E_+/(G\epsilon)$** at fixed matter times.
Zeros follow from disjoint support. Other entries use quadrature.

| $r$ | $t$ | $c^2=1/4$ | $c^2=1$ | $c^2=4$ |
|---:|---:|---:|---:|---:|
| 8 | 5 | 0 | 0 | 0.1220872 |
| 8 | 9 | 0 | 0.5205786 | 0 |
| 8 | 17 | −10.00245 | 0 | 0 |
| 12 | 7 | 0 | 0 | 0.08010093 |
| 12 | 13 | 0 | 0.3455920 | 0 |
| 12 | 25 | −6.669938 | 0 | 0 |

At $r=8,t=5$ the fast tensor response precedes even the earliest
speed-one signal at $7.5$. Requiring no such advance would only
impose $c\le 1$. Conversely the slow case passes that stronger
one-way bound. These are linear field response times, with no
autonomous signaling protocol or apparatus cost established.

## Independent nonlinear test · One mixed cubic coefficient

**Change of hypothesis.** Replace the prescribed source by a real
canonical Klein–Gordon field of mass $m>0$. Retain $\alpha\ne0$.
For this test alone assume
a reduced equal-time canonical description on the two transverse
traceless (TT) polarizations and the scalar, with no additional modes.
Take the free Hamiltonians $H_m,H_T$ and physical translation generators
$P_m,P_T$ with $\{f,P_z\}=-\partial_z f$ for each canonical field.
Thus $P=-R$ in [T27](wave-charge.md).
Use $H_2=H_m+H_T$. In $H_3$ take the entire mixed one-TT, two-scalar
vertex to be

$$
 V=-\frac{\alpha}{a}\int h^{TT}_{ij}\partial_i\phi\partial_j\phi\,d^3x .
$$

This is the TT part of the canonical scalar stress. The trace drops
out. A term proportional to the TT momentum or a new interaction
surviving this projection would require a fresh test. Local canonical
changes adding a free Hamiltonian derivative leave the test unchanged.

**Conditional claim.** Suppose two time-independent, translation-invariant
charges with no linear part are conserved through degree three, with

$$
 Q_2=\alpha H_m+\beta H_T,\qquad
 J_2=\alpha P_m+\beta c^2 P_T .
$$

Here $\beta$ is an unknown charge coefficient, unrelated to the shift.
$J_2$ is the integrated current expected for free localized packets
of charge proportional to energy since $E\nabla E=c_s^2 p$.
Requiring this *second* quantity to stay conserved through cubic
order is a substantive additional premise. Assume polynomial Fourier
coefficients in the scalar momenta for the mixed cubic parts of
these charges at fixed nonzero tensor momentum and continuity in
that tensor momentum, as for finite spatial derivatives. Then $\beta=\alpha$ and $c=1$. This does **not** derive
the existence of either nonlinear charge from the constraints.
[T27](wave-charge.md) tests the constraints separately.

**Proof.** For $F=Q,J_z$ the necessary identity is

$$
 \{F_3,H_2\}=\{H_3,F_2\}.
$$

Polarize it in arbitrary real initial data and complexify the
amplitudes. After removing the spatial momentum delta function, the
identity holds pointwise by testing with arbitrary smooth Fourier
packets. No infinite plane wave is a physical state here. Fix $d>0$
and momenta

$$
 k=(0,0,-2d),\qquad p=(u,0,d),\qquad q=(-u,0,d).
$$

Choose tensor polarization $A$ above, with canonical field and
momentum amplitudes $X=(1,2icd/a)$ multiplying $A$, and both
scalar amplitude pairs $Y=(1,-icd)$. The TT projection acts at
fixed $k$ and has no $u$ denominator. Crucially, these are valid
equal-time inputs for every real $u$, independently of the frequencies.
The free time derivatives are

$$
 \dot X=2icd X,\qquad
 \dot Y=-icd Y-(0,D),\qquad D=u^2+m^2+(1-c^2)d^2.
$$

The three frequency factors sum to zero. Thus the left side of
the identity is divisible by $D$ for **every** trilinear polynomial
kernel, including momentum-dependent corrections. The identity is
polynomial on a real interval, so take its remainder modulo $D$.
Equivalently evaluate at $u^2=(c^2-1)d^2-m^2$, possibly complex.
Choose $d$ away from the isolated zero of this expression. No
continuation of states, dispersion branches or scattering amplitudes
is required. The same argument applies to rational kernels regular
at the chosen root after clearing denominators.

The mixed vertex coefficient is $2(\alpha/a)p^TAq=-2\alpha u^2/a$,
including the two scalar orderings. Denote its nonzero remainder by
$V_*$. The remainders on the right are respectively

$$
 2icd(\beta-\alpha)V_*,\qquad 2id(c^2\beta-\alpha)V_* .
$$

Both must vanish. The first fixes the tensor charge. Together they
force equal speeds. Dropping the second leaves the first compatible
with every speed, as witnessed by $Q=\alpha H$. A pole in $F_3$ on
$D=0$, noncanonical reduced brackets, boundary contributions outside
this expansion, or only approximate identities on a finite momentum
grid can invalidate the proof. This is a necessary test, with no
sufficiency or uniqueness claim.

**Weaker regularity for the speed test.** With exact identities at
all real momenta, continuous cubic kernels at real resonances suffice
to exclude unequal speeds. For $c>1$ choose $d>m/\sqrt{c^2-1}$ in
the sum channel, so $D=0$ with real $u\ne0$. For $0<c<1$ take
$K>2cm/(1-c^2)$, $p=(u,0,K)$, $q=(u,0,0)$,
$u^2=[(1-c^2)K/(2c)]^2-m^2$. Now $E_p-E_q=cK$. Use the
three wavevectors $-K e_z,p,-q$ with free frequency factors
$icK,-iE_p,iE_q$. Their sum vanishes and the vertex is
$-2\alpha u^2/a$. The two equations again require $\beta=\alpha$
and $c^2\beta=\alpha$. A fixed momentum cutoff can exclude these
triads. The polynomial argument above also determines the charge
at equal speeds and works on an open range of the tested momenta.

**Real kinematic checks.** At $m=1$ take a sum of two unit-amplitude
scalar cosines. The plus stress is
$(\phi_x^2-\phi_y^2)/2$ where subscripts denote derivatives. For
$c=2$ use $p=(\sqrt2,0,1),q=(-\sqrt2,0,1)$.
The sum harmonic has $(k_z,\omega)=(2,4)$ and plus amplitude $1$.
For $c=1/2$ use $p=(\sqrt5/2,0,2),q=(\sqrt5/2,0,0)$.
The difference harmonic has $(k_z,\omega)=(2,1)$ and plus amplitude
$5/8$. Both are on the tensor shell. For $c=1$ neither channel is
possible at nonzero transfer, since sums of future massive vectors
are timelike and nonzero differences on one mass shell spacelike.
The polynomial test covers this last case too.

These channels are familiar from
[Moore and Nelson](https://arxiv.org/abs/hep-ph/0106220), §3,
on gravitational Cherenkov radiation, and
[Creminelli et al.](https://arxiv.org/abs/1809.03484), §3,
on decay into slower scalars in a different theory. The calculation
here tests cubic conservation coefficients. It gives no decay rate
and assumes no rich reaction network. No priority claim.

## Comparison and verification

[Hertzberg, Litterer and Sandora](https://arxiv.org/pdf/2005.01744),
§III, Eqs. (38–40), already give the cancellation and source
rescaling. Their exchange numerator reproduces the one above for
$D=H=K=1$, $L=c^2$ in their notation, up to overall convention.
In coordinates $x^0=ct$, $(c^2\rho,cj,\sigma)$ is a conserved
symmetric source with the standard trace-reversed exchange. This
rescaling leaves the measured ratio of the two propagation speeds
unchanged. Section VII, Eqs. (89–95), discusses a **common** symmetric
conserved tensor for interacting particles. Applying that argument
to tensor packets too requires a common relation between energy
flux and momentum. Our external source omits tensor energy entirely.
This is a control on the reach of the linear exchange test, with
no competing claim about a complete interacting theory.

Run **python check.py retarded**. The [script](../simulations/retarded.py)
checks the source identities, first-order constraints, wave reduction,
tidal cancellation, axial coefficients, real massive channels and
remainders for all eight cubic amplitude entries symbolically. Adaptive
quadrature and 384-point Gauss–Legendre on the overlap interval agree
to $2.1\times10^{-12}$ in absolute value in the recorded run, including
four off-center times per speed and distance. This is a convergence
comparison, no rigorous quadrature bound. No randomness or fit.
The support and conservation arguments are analytic and await review.
Next test whether the interacting constraints supply both charges
with the required regular reduced kernels.
