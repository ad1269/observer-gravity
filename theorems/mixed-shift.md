# T29 · Reverse the mixed bracket to measure missing stress

**Bottom-up obstruction and a repair test.** Under [A30–31](../assumptions/),
a mobile band that passes both uniform-leg tests of [T28](band-shift.md)
fails a third test, even in the continuum. The defect fixes an entire
stress matrix. In three dimensions six independent responses are
necessary for a particular local cancellation. This does not count
propagating degrees of freedom.

## 1 · The opposite uniform leg

In the usual spatial action on a scalar lapse, a shift acting on a
constant lapse gives zero. Test this action as a **candidate** rule on
the same source operators as T28. Normalize the uniform clock to
$Q(0)=H_m$ with eigenvalue $E(p)$, and a local candidate displacement
$D_i(k)$ transferring $k$ with regular diagonal limit $p_i$.
Use physical momentum sign, $D_i(0)\to-R_i$ in T27. Exactly,

$$
 \langle p+k|[D_i(k),Q(0)]|p\rangle
 =-[E(p+k)-E(p)]\langle p+k|D_i(k)|p\rangle .
$$

This uses the **uniform** generator on external legs, without inserting
a projected product. Thus for $E=\sqrt{m^2+|p|^2}$ the result is

$$
 -k_j\,p_i p_j/E+o(|k|).
$$

In contrast T28 gave $[D_i(0),Q(k)]$ with matrix element
$k_i E+o(|k|)$, as desired. A regular improvement of $D_i(k)$
vanishing at zero changes only the remainder. The failure persists
for any smooth dispersion with $p_i\partial_j E\ne0$. It persists
on a charged band with extra intermediate states if the **same total
uniform generator** is diagonal at both endpoints and the shift
vertex has that limit. Even adding spectator factors cannot repair
it while keeping those premises. Physical time evolution, a local
normal constraint, and an asymptotic charge must be distinguished.

## 2 · What a second sector has to cancel

Suppose the extra contribution to this commutator factors to leading
order through $r$ independent local response channels as
$k_j\sum_{A=1}^r B^A_{ij}u_A(p)$, with $B^A$ constant across momenta
and directions. Assume an open momentum chart and all small transfer
directions. This models fields whose inhomogeneous transformation
is linear in the first derivative of a displacement. Vanishing for
every $k$ requires the matrix $p p^T/E$ in their span. Probe $p=e_i$
and $p=e_i+e_j$ for $i<j$, in a common momentum unit. Multiplying by
$E$ gives a basis of symmetric matrices by subtraction. If those probes are
outside the chart, any symmetric form orthogonal to all $p p^T$
on an open set vanishes as a polynomial. Consequently

$$
 r\ge d(d+1)/2 .
$$

With a *fixed* transfer direction only $d$ components need be visible.
A direction-dependent or nonlocal factorization changes the count.
The same test works in every $d$. It gives neither a preferred value
of $d$ nor a unique representation of the response.

**Classical check of the sign and sufficiency for this bracket.**
Use $J_m[\xi]=\int\Pi\,\xi^i\partial_i\phi$, the opposite sign to $D$.
It changes $\phi$ by $\xi\cdot\nabla\phi$ and $\Pi$ by
$\partial_i(\xi^i\Pi)$. Directly at fixed Euclidean metric,

$$
 \{H_m[N],J_m[\xi]\}
 =-H_m[\xi\cdot\nabla N]+\int N\,\sigma_{ij}\partial_i\xi_j,
$$

with the scalar stress of [T27](wave-charge.md). If a symmetric
coordinate $u_{ij}$ shifts by $\partial_i\xi_j+\partial_j\xi_i$,
the vertex $-\tfrac12\int N u_{ij}\sigma_{ij}$ cancels the extra
term at zero $u$. This explicitly uses a spatially transforming
field. In the ADM example it is $u=\kappa h$ and the cancellation
is between different polynomial orders. It does not contradict
the eigenstate obstruction. The matter band is no longer an exact
eigenband of the interacting generator with the stipulated bare
vertices. No dynamics for a new field follows from this test.

[Exact stress and rank check](../simulations/mixed_shift.py).
The same script samples the infinite lattice symbol at $p=m=1$,
$k=a=1/8,\ldots,1/256$ by successive halving, with the time filter
below and $\tau=k^{-2/3}$. The Fourier component of the centered
shift in T28 has unfiltered vertex
$(s(p)\sqrt{E'/E}+s(p+k)\sqrt{E/E'})/2$ with $s(p)=\sin(ap)/a$.
The reverse bracket divided by $k$ goes from $-0.755525$ to
$-0.708073$, tending to $-1/\sqrt2$.

## 3 · Test the clock operation outside the one-particle sector

A separate problem is that even the putative local time generator
creates pairs. Use the T28 massive lattice with spacing $a$, side
$L$ and physical volume $\mathcal V=L^d$. Let $Q(k)$ be its
vacuum-subtracted energy density Fourier sum with bond fraction
$r\in[0,1]$, and $k=K e_1$. The coefficient of
$a^\dagger_{p+k}a^\dagger_{-p}$ in the ordered sum with overall
factor $1/2$ is $F_{\rm pair}$. It is T28's number vertex with
$E'E$ negated in the numerator, since both momentum factors are now
creation terms. Write $\widehat x=2\sin(ax/2)/a$ and $E'=E(p+k)$.

$$
 F_{\rm pair}=
 \frac{(E'-E)^2-\widehat K^2}{4\sqrt{EE'}}
 +i\frac{(1-2r)\sin(aK/2)\widehat p_1\widehat{(p_1+K)}}
 {2\sqrt{EE'}},\qquad
 \frac{\|Q(k)|0\rangle\|^2}{\mathcal V}
 =\frac{1}{2\mathcal V}\sum_p |F_{\rm pair}|^2 .
$$

Use unwrapped half angles. The real part follows by taking the scalar
product of the two forward-difference symbols, whose squared distance
is $\widehat K^2$. The two Wick contractions give the factor $1/2$,
also for identical pair momenta.

**Sharp-time scaling.** Keep $m,L,K>0$ fixed, with allowed nonzero
transfer. On the principal zone $E\asymp m+|p|$, $E'\asymp E$ with
constants independent of small $a$, and $|E'-E|\le|\widehat K|$.
The real part is bounded by $C K^2/E$ and the imaginary part by
$C |1-2r|K$. For a centered split the norm squared per volume is
bounded in $d=1$, grows as $\Theta(\log(1/a))$ in $d=2$ and
$\Theta(1/a)$ in $d=3$. Indeed sum $1/E^2$ in shells. For the
lower bound in $d\ge2$ take a fixed angular sector nearly transverse
to $k$, with $|p|$ large compared to $K,m$ and $a|p|$ small. There
$|E'-E|\le K/2$ by the group velocity bound in that direction.
For every fixed asymmetric split the growth is $\Theta(a^{-d})$.
A box with $ap_1$ bounded away from zero and the zone edge has
imaginary part bounded away from zero. Thus a density reassignment
invisible to both T28 slopes can change the ultraviolet cost by
powers of the cutoff.

### Change one operation · finite duration

In the interaction picture convolve with three centered unit-area
boxes each of width $\tau$, a $C^1$ window of total duration $3\tau$.
Its multiplier is $\mathrm{sinc}^3(\omega\tau/2)$ with
$\mathrm{sinc}(x)=\sin x/x$. Use $\omega=E'+E$ for creation and
$\omega=E'-E$ for transport. The former has multiplier magnitude
at most $8/[(E'+E)\tau]^3$, while the change of the latter from one
is at most $K^2\tau^2/8$ by the window variance. Uniform charges
are unchanged. For $d\le3$, fixed $m>0$ and small $K$, the squared
pair norm per volume is at most $C K^2\tau^{-6}$, uniformly under
refinement and for $L$ bounded below. This follows by summing
$E^{-6}$ per volume. At fixed $L,K,\tau$ the continuum limit is
independent of the split by dominated convergence. On a normalized
one-particle input the pair creation norm is bounded by $\sqrt3$
times its vacuum value, by commuting the incoming creation operator
past the pair creator. Only this leakage to three particles is bounded.

For instance in mass units take $K=2\pi/L\to0$ and
$\tau=K^{-2/3}$. The **total** leakage norm is
$O(K^{3-d/2})=o(K)$ in $d\le3$ and $K\tau\to0$. Both T28 limiting
slopes survive. The reverse mixed obstruction also survives when the
shift is averaged with the same window. In fact its ordered pair
vertex is $(E's_i(p)-E s_i(p+k))/(2\sqrt{EE'})$ by the two
creation contractions. Since $|s_i|\le E$ and both eigenvalue
increments are bounded by $K$, this is uniformly $O(K)$ too.
The same smeared leakage bound therefore applies to the shift. The duration diverges in this
limit. This is a bound on a smeared generator, with no construction
of an autonomous clock, no latching cost and no operator-norm bound
on a full bosonic Fock space.

**Numerics.** [Direct sums](../simulations/pair_leakage.py) in a
$2\pi$ box with $m=K=1$, $d=1,2,3$ and $N=8,16,32,64,128$ sites per
axis. The following are squared vacuum norms per physical volume
in $d=3$. Site contractions check both energy splits including wrapping
at $N=8$ to $2\times10^{-12}$.

| $N$ | Centered, instantaneous | One-sided, instantaneous | Centered, $\tau=1$ | One-sided, $\tau=1$ |
|---:|---:|---:|---:|---:|
| 128 | 0.115246 | 241.266 | 0.0000536329 | 0.0000537311 |

Run **python check.py mixed_shift pair_leakage**. The numerical
comparison illustrates the bound. It is not how the bound was derived.

**Context.** Stress transformations are standard in canonical gravity.
[Helfer](https://arxiv.org/abs/gr-qc/9602060) and
[Torre and Varadarajan](https://arxiv.org/abs/hep-th/9811222) discuss
stronger implementability problems in QFT. [Fewster and Ford](https://arxiv.org/abs/1909.07295) study stress
fluctuation distributions. Here the tests concern a specific lattice
density, its vacuum norm, a finite-duration window, and a projected
commutator. No general nonunitarity or priority claim. The
[next problem](../open-problems/P09.md) is to produce the compensating
response from actual records.
