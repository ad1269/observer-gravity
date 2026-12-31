# T36 · Which return coincidences select a Lorentz cone?

**P09d.3 · Restricted derivation.** [T35](interaction-events.md) rules out passive agreement as a sufficient principle. Change one assumption at a time. Ask for equality of the *outcomes of two experiments* whose final contacts can be compared at one observer. First exchange the carriers in a two-leg echo. Then reverse a three-leg route. Neither requires synchronized clocks.

**Conditional theorem.** Under the homogeneous convex propagation assumptions [A39](../assumptions/), a common ellipsoidal velocity body for all tested tags is equivalent to

1. equality of the two mixed return factors for every tag against one reference tag, on lines through one observer, and
2. equality of the clockwise and reverse return factors for the reference tag, on triangles through that observer.

It suffices to test an arbitrarily small open patch of observer velocities around the anchor. These two equalities are new physical premises relative to T35. Coordinates can be changed without preserving either symmetry between experiments. Section 5 gives a finite menu obstruction. [T37](incidence-front.md) supplies a microscopic mechanism for the ellipsoid and a control with the same contact graph.

## 1 · What is measured and what is assumed

Record the ordered intersections of signal histories with observer histories. Each observer starts at one common event. In the proposed experiment, split a launch into two classical signals or repeat the run. Relays receive, convert if required and immediately re-emit. Ask whether the two returns meet the **same** tick of the launch observer. For a scaling limit compare their tick difference divided by launch age. Finite delays sublinear in age disappear for a fixed number of legs and fixed interior velocities. A fixed offset can also be removed by comparing two launch ages. A delay proportional to launch age could counterfeit the result.

Only now add the structure needed for the theorem. Assume an affine description of the ballistic limit, with straight observer histories $(t,tx)$, $t>0$, common time orientation, and independent calibrated tags. Observer clock units may differ by fixed positive factors. For tag $i$, reachable displacements over time $T$ have limiting form $TK_i$ for a compact convex body $K_i\subset\mathbb R^d$ with interior. Use a common open patch inside every body. Ordinary chart variables here need no Euclidean metric on physical space. Neither affine structure, locality, dimension, the tagged fronts, nor adequate relay control follows from incidence alone.

The factor from launch age at $x$ to earliest arrival age at $y$ is

$$
m_i(x,y)=\min\{\lambda\ge1:\lambda y-x\in(\lambda-1)K_i\}.
$$

Indeed displacement divided by elapsed time is $(\lambda y-x)/(\lambda-1)$ for distinct rays. Require the ability to hit strictly interior rendezvous to sublinear tolerance with matching receiver apertures, or exact contact on a cofinal schedule. Mere convergence of sets can leave parity holes. The threshold is stable to sublinear errors because the receiver is strictly inside the speed body. Moving an arrival by a fixed positive fraction later gives a strictly interior point by convexity. Coincident rays have factor one by convention. Local clock units multiply each factor by $\alpha_y/\alpha_x$, which cancels on closed routes. No distant simultaneity is observed.

A direct signal uses one tag throughout a leg. Free conversion in flight could convexify the union and erase physically different fronts. Also, a speed body inferred only from possible directed paths may be much larger than one for reliable signaling. A39 must specify which is being tested.

## 2 · Two carriers, two orders

Use a coordinate $u$ along a line through two observers. Let the intersection of $K_i$ with that line be $[l_i,r_i]$. For $u<v$,

$$
m_i(u,v)=\frac{r_i-u}{r_i-v},\qquad
m_i(v,u)=\frac{v-l_i}{u-l_i},\qquad
\frac{m_i(u,v)}{m_i(v,u)}=\frac{P_i(u)}{P_i(v)},\quad
P_i(x)=(r_i-x)(x-l_i).
$$

The ratio identity also holds for the reversed orientation. From the same emitter use $i$ out and $j$ back, then $j$ out and $i$ back. Coincident returns mean

$$
m_i(u,v)m_j(v,u)=m_j(u,v)m_i(v,u)
\iff P_i(u)P_j(v)=P_j(u)P_i(v).
$$

Alternatively compare the dimensionless factors for the same tag order with the emitter and receiver exchanged, as in T35. A single-tag round trip gives the same product from either end automatically. It has no power to detect this asymmetry.

**Three velocities suffice on a line.** Fix the anchor $u$ and two other distinct interior velocities $v,w$. Matching both returns forces $P_i/P_i(u)$ and $P_j/P_j(u)$ to agree at three points. They are quadratics, and each unnormalized leading coefficient is $-1$. Both ordered endpoints therefore agree. Repeat through the anchor in every direction to recover $K_i=K_j$. A dense set suffices by continuity of the radial function. No parity assumption or preselected boost group enters.

**Two can fail.** $[-2,2]$ and $[-8,3]$ pass at $0,1$ but the cleared difference at $0,-1$ is 40. Of 2,401 ordered pairs of intervals with $l=-8,\ldots,-2$ and $r=2,\ldots,8$, 85 pass the first test. Exactly the 49 equal pairs pass both.

**Noise and leverage.** For $u=0$ let $E(x)=P_i(0)P_j(x)-P_j(0)P_i(x)$. If $|E(\pm h)|\le\epsilon$,

$$
h^2|P_i(0)-P_j(0)|\le\epsilon,\qquad
|h|\left|P_i(0)(r_j+l_j)-P_j(0)(r_i+l_i)\right|\le\epsilon .
$$

Take the even and odd parts. A measured absolute log return ratio at most $\delta$ gives $|E(x)|\le(e^\delta-1)P_j(0)P_i(x)$, requiring independent bounds on the denominators for a numerical certificate. Arbitrarily small boosts can be ill-conditioned. For reciprocal fronts $[-c_i,c_i]$ a single nonzero boost $v$ suffices. The ratio at rest is $(1-v^2/c_j^2)/(1-v^2/c_i^2)$. Speeds 1 and 2 at $v=1/2$ give $5/4$.

## 3 · One carrier, three observers

A common square speed body passes every mixed test. Shape requires a different experiment. Write $m$ for the reference tag and set

$$
\Delta(o,x,y)=\log\frac{m(o,x)m(x,y)m(y,o)}
{m(o,y)m(y,x)m(x,o)} .
$$

At $o=0$ define $H(x)=m(x,0)/m(0,x)$ in common affine units. Vanishing of the anchored triangle differences is exactly

$$
m(x,y)/m(y,x)=H(x)/H(y).
$$

An arbitrary finite table satisfying this identity has a positive potential. It need not represent a spacetime. The following step uses the assumed propagation law.

**Proof on an open patch.** Along *every* chord, the last ratio equals $P(x)/P(y)$ in a line coordinate by §2. Thus $H$ on the patch of that chord is proportional to its endpoint product. It is quadratic on each line. On a small box around zero interpolate it from three points in each coordinate in turn. This gives one polynomial of degree at most two in each variable, exactly equal to $H$ on the box. Restrict to $tx$ for all small directions. All homogeneous parts of total degree greater than two vanish there, hence identically. Therefore

$$
H(x)=1+b\cdot x-x^T A x .
$$

In every radial direction the quadratic must agree all the way to the two roots with the normalized endpoint product. Its leading coefficient is strictly negative since both endpoints are finite and straddle the anchor. Thus $A$ is positive definite and $K=\{H\ge0\}$ globally. This proof needs no boundary smoothness.

Homogenizing gives a Lorentzian form, up to normalization,

$$
Q(t,z)=t^2+t b\cdot z-z^T A z .
$$

Completing the square gives one positive and $d$ negative directions. Conversely an ellipsoid has precisely these chord products up to a line-dependent factor, so the ratios cancel around every triangle. Together with §2 this proves the equivalence. At a new anchor translate velocities first. In one spatial dimension every bounded speed interval already has this form. The triangle test gains discriminatory power in two or more dimensions.

**Control.** Allow each tick to move by any element of $\{-1,0,1\}^2$. Use rendezvous at exact lattice points on rays $(0,0),(1/2,0),(1/2,1/2)$, so half-speed markers accept on even ticks. Launch at age 4. The forward route arrives at ages $8,16,24$, the reverse at $8,12,18$. Both histories are perfectly definite. Agreement about meetings does not enforce reversal. Rounding a moving marker to a cell on odd ticks defines a different experiment.

### What the tick data alone can tell us

After the shape test the symmetric factors $s_{ij}=\sqrt{m_{ij}m_{ji}}$ give

$$
B_{ij}=(s_{ij}+1/s_{ij})/2.
$$

To see this, normalize each ray to $Q=1$. The two roots of the null separation equation are reciprocal. The larger is $s_{ij}$, so $B$ is the matrix of Lorentz inner products. Its inertia on a spanning sample gives one positive and $d$ negative eigenvalues. A nonspanning sample only sees the dimension of its span. In the reverse direction, for a finite positive table with $s_{ij}\ge1$, diagonal one, triangle balance and this inertia (zeros allowed), spectral factorization gives unit future rays in that many dimensions. All have the same time orientation since their mutual inner products are positive. The potential supplies clock rescalings making the one-way factors symmetric. This establishes compatibility with *some* ray model, without proving that the underlying process is affine.

The numerical test uses a tilted anisotropic quadratic, 27 observer rays and unrelated clock scales. Nonzero eigenvalues to six places are $-1.741206,-1.337045,-0.746945,30.825196$. This recovers an input dimension. There is no explanation yet of why nature should choose three.

## 4 · From finitely many noisy triangles to a shape bound

Here is one conservative certificate. Work in auxiliary chart units with $B_1\subset K\subset B_R$. Sample an $s$-net of $|x|\le\rho<1$ in that ball including the anchor, testing all anchored pairs with absolute log error at most $\epsilon$ (include readout uncertainty). The supporting half-spaces give

$$
m(x,y)=\max_{p\in K^\circ}\frac{1-p\cdot x}{1-p\cdot y},\qquad
K^\circ=\{p:p\cdot z\le1\text{ on }K\}.
$$

Since $|p|\le1$, the log has Lipschitz bound $1/(1-\rho)$ in either argument. The uniform anchored error is thus at most $\eta=\epsilon+8s/(1-\rho)$, a loose bound. Set $a=\rho/\sqrt d$, $n=2d$ and

$$
D=\frac94 (1+\rho)^2(e^\eta-1)\sum_{j=0}^{d-1}(5/4)^j .
$$

On the cube $[-a,a]^d$ the exact $H$ differs on any line from a scaled chord quadratic by at most $(1+\rho)^2(e^\eta-1)$. Match at one point and use the log bound and $H\le(1+\rho)^2$. Let $T$ interpolate the exact $H$ on the tensor grid $\{-a,0,a\}^d$. The one-variable interpolation operator has sup norm $5/4$ by summing the absolute Lagrange weights. Subtract the nearby quadratic before interpolating and telescope the $d$ operators to get $\|T-H\|_\infty\le D$. This is an existence estimate. Estimating $T$ directly from one-way factors requires knowing the relative units of the affine chart.

On unit $u$, write $H(tu)=1+tL(u)-t^2J(u)$ on the radial interval. $J\ge R^{-2}$. The difference $T(au\sin\theta)-H(au\sin\theta)$ is a trigonometric polynomial of degree at most $n$. Every Fourier coefficient is at most $D$ in magnitude, so its first and second derivatives at zero give, for homogeneous parts $T_1,T_2$,

$$
|T_1(u)-L(u)|\le n(n+1)D/a=:\alpha,\qquad
|-T_2(u)-J(u)|\le n(n+1)(2n+1)D/(6a^2)=:\beta .
$$

If $\beta<R^{-2}$ then $1+T_1+T_2$ defines an ellipsoid. Its reciprocal radial function differs from that of $K$ by at most $\alpha+R\beta$ by the positive-root formula $(\sqrt{L^2+4J}-L)/2$. Without the net, inner-radius control and propagation assumptions, passing finitely many isolated triangles is inconclusive.

## 5 · Price of a finite set of routes in three dimensions

Suppose a tick allows a finite list of displacement vectors, composable freely with bounded rounding overhead in the large-time velocity limit. Then the limiting speed body is their convex hull, by counting uses and approximating convex weights with frequencies. This postulate concerns macroscopic routing with sublinear endpoint tolerance. Exact lattice arrivals need separate checks. Let $K$ be a full-dimensional polytope with $N$ vertices, anchor 0 interior. Define

$$
E(K)=\sup_{x,y\in K/2}|\Delta(0,x,y)|.
$$

**Bound.** $E(K)\ge1/[4(2N-4)]$. For $K=-K$ the denominator improves to $2(2N-4)$. The best possible order for menus of at most $N$ directions is $1/N$.

* Triangulate the boundary without adding vertices. Euler counting gives $F=2N-4$ triangles. Joining to 0, some tetrahedron with base $a,b,c$ has at least $1/F$ of the total volume. In the norm with unit ball $K-K$, let $D_*$ be the longest base edge.
* For any three differences of points in $K$, $|\det(u,v,w)|\le6\,{\rm vol}(K)$. Project perpendicular to $u$. A fiber has length at least $|u|$. By convexity, shrinking the projection toward that fiber by $1-t$ gives fibers of length at least $t|u|$. Integrate to get volume at least $|u|$ times projected area divided by three. Repeat in the plane with the projected $v$, then bound the remaining width by the projected $w$. Degenerate determinants are immediate.
* Apply this to $a,(b-a)/D_*,(c-a)/D_*$. Consequently $D_*^2\ge1/F$, or $2/F$ using $2a$ for symmetric $K$. Let $x,y$ be the endpoints of the longest edge divided by two and $z$ their midpoint. With gauge $p_K$, $H=(1-p_K(x))(1+p_K(-x))$ at $x$ and similarly elsewhere. On this segment $p_K=1/2$, so $H$ is convex there.
* The chord through $x,y$ has length at most one in the difference-body norm, hence $P(z)\le1/4$ in its unit coordinate. The average of $P(x),P(y)$ equals $P(z)-D_*^2/16$. At least one endpoint $w$ has $(P(w)/H(w))/(P(z)/H(z))\le1-D_*^2/4$ by taking the ratio of sums. Its anchored log defect has magnitude at least $D_*^2/4$.

**Matching order.** For symmetric $B_\rho\subset K\subset B_1$, a maximizing dual vector $p$ for $m_K(x,y)$ gives $\rho p$ feasible for the ball. For $x,y\in K/2$, both dot products have magnitude at most $1/2$. Scaling $p$ from $\rho$ to 1, the log ratio derivative is at most $4/3$. Hence each leg differs from the ball in log by between 0 and $4(1-\rho)/3$. Subtract the two three-leg sums to get $E(K)\le4(1-\rho)$.

For integer $n\ge2$ use directions through all integer points on the cube surface $\|z\|_\infty=n$. Normalize to unit length, round each component to the nearest multiple of $1/(8n^2)$, then rescale the body by its outer radius. Every ray on the cube meets a grid point within $1/\sqrt2$, meaning its intersection has such a neighbor. Normalizing changes the directional distance to at most $1/(\sqrt2 n)$ since both lengths are at least $n$. Thus support in each direction before rounding is at least $1-1/(4n^2)$. Rounding changes support and outer radius by at most $\sqrt3/(16n^2)$. Their ratio is at least $1-1/(2n^2)$. There are $O(n^2)$ directions, giving the claimed rate. Clearing denominators costs growing wire length or time per step.

For $n=2,4,8$ the script finds 98, 386 and 1,538 vertices. The largest **sampled** log defects on anchored half-edge/midpoint tests are 0.033961, 0.010302 and 0.002769. The rate proof is analytic. This obstruction applies to finite classical route menus. Coherent interference changes what can be recovered, as in [T37](incidence-front.md).

## 6 · Scope and prior art

Run **python check.py echo_geometry interaction_events**. [Source](../simulations/echo_geometry.py) checks rational intervals and lattice meetings, finite polytope samples and the Gram calculation. [EchoCone.lean](../formal-proofs/ObserverGravity/EchoCone.lean) and [Cycle.lean](../formal-proofs/ObserverGravity/Cycle.lean) verify cleared algebra, three-point rigidity, two-point failure, stability of the numerator, cycle cancellation and the chord midpoint inequality. The continuum, stability interpolation, volume argument and transport hypotheses remain analytic.

* $\log m$ on this slice is a Funk distance. See [Papadopoulos and Troyanov](https://doi.org/10.1016/j.exmath.2008.10.001). Triangle comparisons and synchronization have a long history, including [Minguzzi](https://arxiv.org/abs/1009.3005). Our concurrent straight rays turn multiplication into addition in log age. Arbitrary accelerated or rotating observers need not pass even in flat spacetime.
* The global exact rigidity is closely related to existing cone theorems. For the full cone gauge $M$, a ratio potential $H$ of degree two makes $x\mapsto x/H(x)$ gauge-reversing with identity action on rays. Compare [Walsh, Theorem 1.1 and proof of Corollary 1.4](https://arxiv.org/abs/1312.7871) and [Jerónimo-Castro and McAllister](https://arxiv.org/abs/1204.3947). The inertia calculation is the usual hyperbolic Gram construction, compare [Keller-Ressel and Nargang](https://arxiv.org/abs/1903.08977).
* The concrete questions for review are the tagged echo criterion on an open patch, its finite-error version and the finite-direction cost. No priority claim. Even exact success gives only conformal causal data within this class. Neither a ruler scale nor a gravitational field equation has been fixed.
