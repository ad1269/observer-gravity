# T20 · Smooth geometry from observation costs

**Claim tested.** On a refining family of quantum networks, suppose
two launch channels agree on every unloaded distance. Must the same
static positive energy distribution change their limiting T05 sectional
curvatures equally? No. Even when the limiting length metrics coincide,
one must control conversion delays before taking a curvature limit.
Use [A01–04, A19, A21](../assumptions/). The construction specifies
the port set and local contacts. It does not derive the spatial dimension.

## A fixed microscopic rule

Work in one small chart with dimensionless lengths in reference units.
Each port $x$ has a commuting register with possible load densities
$\rho_x\ge0$. In a sector its source energy is $V_x\rho_x$ for a
positive cell volume $V_x$. The independent source Hamiltonian is
$\sum_x V_x\hat\rho_x$. For example use a two-level register per cell
with levels 0 and the desired density times the cell volume in energy.
Include more levels to compare several profiles on one device.
Take the same sector for both observer trials. Hopping preserves the
source and annihilates carrier vacuum. The input increment is the sum
of the loaded cell energies. These are prescribed static backgrounds.

In each channel $\alpha$ take $q_\alpha(x)=1+\lambda_\alpha\rho_x$
bounded away from zero and define the hopping strength on a link of
unloaded chart length $\ell=|x-y|$ by

$$
 J^\alpha_{xy}=\frac{\pi v_*}{2\ell}
 \sqrt{q_\alpha(x)q_\alpha(y)} .
$$

Use this function of the register **operators** in the fixed Hamiltonian
menu. One microscopic interpretation is a source-dependent amplitude
at each end. The bare rates and their modulation are inputs, with no
spatial distances fitted after loading. The unloaded transfer time
measures $\ell/v_*$. Under [T18](observation-cost.md) every optimized
path uses weights

$$
 w^\alpha_{xy}=v_* T^\alpha_{xy,\mathrm{direct}}
   =\frac{|x-y|}{\sqrt{q_\alpha(x)q_\alpha(y)}} .
$$

Here $v_*$ is the same calibration for every channel and load at a given
cutoff. For bounded microscopic hopping choose $v_*=2J_0\ell_{\min}/\pi$
with the smallest link length $\ell_{\min}$. Then $J\le J_0\sup q$.
Choose the prepared excitation gap above this bound and the conversion
strengths. An attaining swap uses zero mean interaction energy and RMS
equal to its hopping strength. A calibrated distance of order $r$
takes physical time of order $r/v_*$. Refinement can make this time
diverge. Holding $v_*$ fixed instead requires unbounded hopping. Both
ideals leave the controller and its clock external.

## Intrinsic distance with a subcubic error bound

Assume a smooth positive $q$ with bounded first two derivatives and
a uniform lower bound in a convex neighborhood. Place ports on a
$\delta$-net and allow every chord of length at most $h$. Keep the
marked endpoints and stay away from the domain boundary. For pairs at
chart separation comparable to $r$, take $h=o(r)$ and $\delta=o(hr^2)$.
Then the minimum calibrated cost satisfies

$$
 d_{\rm obs}(x,y)=d_g(x,y)+O(rh^2+r\delta/h),\qquad
 g=q^{-2}\sum_i dx_i^2.
$$

**Proof.** Taylor expansion of the endpoint geometric mean and integration
along a straight chord both give midpoint slowness times length up to
$O(\ell^3)$. Along a unit Euclidean arclength parametrization of a short
$g$-geodesic, bounded curvature changes the endpoint chord length by
$O(\ell^3)$ and the midpoint by $O(\ell^2)$, so the same estimate holds.
Here bounded curvature of the path follows from bounded Christoffel
symbols and uniform metric equivalence. Split the minimizing arc into
$O(r/h)$ pieces of comparable lengths near $h/2$. Snap intermediate
points to ports within $\delta$. Each resulting chord is available and
its weight changes by $O(\delta)$ from the unsnapped chord. This proves
the upper bound and limits the minimizing polygon's Euclidean length
to $O(r)$ by uniform positivity. Integrating on this polygon gives
the lower bound since $\sum\ell^3\le h^2\sum\ell$. Paths leaving a
fixed interior neighborhood cost order one, so they cannot improve
the small-$r$ bound. Thus the error is $o(r^3)$.

A relative link bias bounded by $\eta$ adds $O(r\eta)$ by path
comparison. A nonnegative extra delay of at most $\tau$ in calibrated
units per serial handoff adds $O(r\tau/h)$ on the constructive path,
provided the original lower bound still applies. Sufficient conditions
are $\eta=o(r^2)$ and $\tau=o(hr^2)$. A common endpoint delay requires
$o(r^3)$ or separate calibration. These are precision requirements,
not demonstrated hardware performance. For example $h=r^2,\delta=r^5$
works ideally. A 3D regular net in a fixed volume then uses order
$r^{-15}$ ports. The simulation below uses a much smaller stencil.

## A smooth sign reversal with identical matter

Use dimension three and a patch $|x|<1$ with $\rho(x)=1-|x|^2$.
The two channels have $\lambda_\pm=\pm1/4$. Write $q=a+b|x|^2$
with $a=1+\lambda$, $b=-\lambda$. In the unloaded sector $q=1$
for both. For $g=e^{2f}I$, $f=-\log q$, the sectional curvature of a
coordinate plane is

$$
 K_{ij}=e^{-2f}(-f_{ii}-f_{jj}+f_i^2+f_j^2-|\nabla f|^2)
 =q(q_{ii}+q_{jj})-|\nabla q|^2=4ab .
$$

The same computation in any orthogonally rotated frame gives constant
curvature. The $\lambda_+$ channel gives $-5/4$ and the $\lambda_-$
one $+3/4$ in inverse reference length squared. The opposite responses
are permitted by the specified microscopic amplitudes. No law has been
derived forcing those signs. For uniform loading $b=0$, even nonzero
energy density changes only the scale. At fixed central density the
profile's second derivative can vary the curvature.

For a general smooth scalar response $q_\alpha(\rho)$, test radial
profiles $\rho=\rho_0-\kappa |x|^2/2$ in a neighborhood of the origin.
The center has $K_\alpha=-\kappa (q_\alpha^2)'(\rho_0)$. Agreement for
every such test on a connected density interval, with a common unloaded
normalization, is equivalent to identical speed laws on that interval.
With several density components, testing independent Hessians gives
the partial derivatives of $q_\alpha^2$. Equal responses under
redistribution at fixed total density force this function to depend
only on the sum, on a convex domain. This is an identification test.
It supplies no reason the couplings must pass it.

## What the finite instrument actually reads

Fix the six ports $\pm r e_i$ before loading. For each of the 15 pairs
subdivide its straight chord into $m$ equal links, identifying coincident
vertices. Only these links are present. For the marked pairs a direct
chain wins for all sufficiently small $r$ uniformly in $m$. The only
extra junction is the center when $m$ is even. A path deviating from
a straight segment via a noncollinear junction pays an order-$r$
Euclidean gap, whereas all load corrections beyond uniform rescaling
are $O(r^3)$ on competing paths. Diagonal passage straight through
the center counts as the same chain. This sparse experiment estimates
the curvature at one center. The dense-net proof is separate.

For chart chord length $L$ the squared radius at fractional position
$t$ is $r^2-L^2t(1-t)$. The trapezoid average of $t(1-t)$ is
$(1-m^{-2})/6$. Expanding the sum of link weights gives

$$
 d_m(L)=L/a-\frac{b L}{a^2}
 \left[r^2-\frac{L^2}{6}(1-m^{-2})\right]+O(r^5).
$$

The remainder is uniform since each link contributes at most a constant
times its length times $r^4$. The true metric has the same expansion
without the $m^{-2}$ term. For example for $K>0$ its exact short
distance is $2\arcsin(\sqrt K L/(2q(r)))/\sqrt K$, with asinh and
$|K|$ for $K<0$, by stereographic coordinates. Thus the distance
error is $O(r^3/m^2+r^5)$.

In each coordinate plane the marked ports lie at equal geodesic radius
on orthogonal center rays. Put $R=d_m(2r)/2$. The [T05](README.md)
diagnostic computed from observed distances is

$$
 \widehat K_m=\frac{3}{4R^4}\left[2d_m(2r)^2-4d_m(\sqrt2 r)^2\right]
 =4ab(1-m^{-2})+O(r^2).
$$

One link per pair gives **exactly zero** for both channels at any small
radius. Any $m\to\infty$ restores the coefficient as $r\to0$.

### Change one operation · allow conversion

Give each layer and each onsite conversion its own addressable contact
under the same total budget. The lifted graph has vertices $(x,\pm)$.
Apply the T18 potential cut to a target set by clipping distance from
the launch state at its distance to that set. The lower bound and
attainment apply when either final channel is accepted. Let conversion
cost $c$ be the same at each port. Since the fast layer is cheaper on
every loaded edge, moving the first conversion to the beginning and
deleting all later ones never increases the cost. Consequently

$$
 d_{\rm launch\,fast}=d_f,\qquad
 d_{\rm launch\,slow}=\min(d_s,c+d_f)
$$

for distinct ports. These are metrics here. In a concatenation with
at least one converted leg the fast layer can carry both legs for one
conversion. In vacuum neither observer benefits from conversion.

* A fixed positive $c$ leaves the two small-scale limits distinct.
  This may require a weakening conversion contact under refinement.
* At $c=o(r)$ both see the fast leading length on the marked pairs.
  This is agreement on the cheapest protocol, even when the two
  propagation laws differ.
* At $c=\mu r^3$ each of the six measured lengths in a plane for
  slow launch is $d_f+c$ for small $r$. Expanding the four-point sum,
  including the measured $R$, gives

$$
 \widehat K_s-\widehat K_f\ \longrightarrow\
 -6(\sqrt2-1)\mu a_f^3 .
$$

This last shift is an **instrumental bias**. It persists after subtracting
the unloaded result because the optimal protocol only switches under
load. A common leading metric does not make every finite-resolution
curvature estimator consistent. At $c=o(r^3)$ the bias disappears.
For example a conversion with fixed microscopic hopping $J_c$ costs
$c=v_*\pi/(2J_c)$, so with bounded rates and $\ell_{\min}=o(r^3)$
it is automatically cheap enough. The order of limits matters.

### Reproduction and comparisons

Run **python check.py cost_curvature**. [The calculation](../simulations/cost_curvature.py)
uses shortest paths on the actual weighted stencils, including both
connected layers, after [T18](observation-cost.md). It checks all
three planes. No geodesic distances enter the edge generator.

| $m$ | $r$ | Fast | Slow at $c=1$ | Slow at $c=r^3$ | Slow at $c=r^4$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 1/4 | 0 | 0 | −4.204673 | −1.137656 |
| 16 | 1/16 | −1.245078 | 0.747110 | −6.054580 | −1.547598 |
| 128 | 1/128 | −1.249923 | 0.749955 | −6.103289 | −1.287844 |
| limit | 0 | −1.25 | 0.75 | −6.104… | −1.25 |

The analytic estimates and symmetry certificates are distinct from
these finite numerical checks. No claim of first transfer geometry or
first graph convergence theorem. [Davis and Sethuraman](https://arxiv.org/abs/1711.06952)
prove variational convergence on random geometric graphs.
[Van der Hoorn et al.](https://arxiv.org/abs/2008.01209) recover Ricci
curvature via Ollivier curvature. [Bachmann et al.](https://arxiv.org/abs/1911.05076)
use stereographic constant-curvature models. [Caravelli et al.](https://arxiv.org/abs/1108.2013)
study propagation on a dynamical lattice in a fixed-background limit.
The narrower tests here are the calibrated two-channel comparison and
the coefficient of the conversion bias.

Even an exact optical metric does not fix a spacelike metric. For
static spacetime $-N^2dt^2+\gamma_{ij}dx^idx^j$, null travel times
determine lengths for $\gamma/N^2$ [Gibbons and Warnick, §2](https://arxiv.org/pdf/0809.1571).
Our controlled transfer need not even be a null front. The extra
identifications in [T21](static-response.md) are a diagnostic only.
