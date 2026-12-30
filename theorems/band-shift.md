# T28 · Can the energy current act as a spatial shift?

**Question.** In [T24](charge-motion.md) a nonzero soft commutator
requires a current. Does the current implement translations on the same
records? Even a free massive lattice field fails the second test over
a full band. The current passes the first test exactly. The mixed defect tends
uniformly to zero on a fixed physical momentum window under refinement
in **every** spatial dimension.

## Two necessary tests

Use [A25 and A30](../assumptions/). Take one smooth family of normalized
states in a momentum chart in $d$ dimensions, with finite-volume
normalization before taking the band limit. Set $\hbar=1$. Write
$Q(k)$ for a density transferring momentum $k$, with
$F(p,k)=\langle p+k|Q(k)|p\rangle$ regular and $F(p,0)=q(p)\ne0$.
Assume that $|p\rangle$ is a simultaneous eigenstate of the Hermitian
uniform charge $Q(0)$ and candidate uniform shifts $D_i(0)$, with
differentiable eigenvalues $q(p),s_i(p)$ respectively. These are
source operators **before** imposing constraints. The test would be
vacuous on states annihilated by all the generators.

For any such uniform operator $A$ with eigenvalue $u(p)$ define
$L_j(A)$ as the $k_j$ derivative at zero of the matrix element
$\langle p+k|[A,Q(k)]|p\rangle$. No extra factor of $i$ is used.
The matrix element equals $[u(p+k)-u(p)]F(p,k)$ exactly by acting at
the two ends. In particular

$$
 L_j(Q(0))=\partial_j(q^2/2),\qquad
 L_j(D_i(0))=q\,\partial_j s_i .
$$

A regular divergence improvement in $Q(k)$ leaves both slopes unchanged.
An energy degeneracy is harmless if the common eigenstate hypothesis
holds. With mixing in a degenerate multiplet one must test the full
matrices. Projecting the two operators separately can discard
intermediate states if the uniform operators do not preserve the band.

The proposed interpretation requires two *additional* identities in
a flat chart, with one constant invertible matrix $B$ for all probes.

$$
 L_j(Q(0))=\sum_i B_{ji}s_i,\qquad
 L_j(D_i(0))=q\,\delta_{ij}.
$$

The first is the proposed normal-normal bracket with a uniform leg.
The second tests a shift calibrated to act on a Fourier transfer as
$[D_i(0),Q(k)]=k_i Q(k)+o(|k|)$ in these matrix elements. Neither
identity follows from energy conservation. They sample only a small
part of a deformation algebra.

**Conditional implication.** On a connected open chart the mixed
identity gives $s=p+b$ with a constant vector $b$. Then
$\nabla(q^2/2)=B(p+b)$ forces $B$ symmetric by equality of mixed
partials and

$$
 q^2=c+(p+b)^T B(p+b).
$$

For $q$ calibrated to energy and common positive $B$, this fixes a
common quadratic dispersion after the momentum offsets. A zero of
$q$ disables division and requires a separate argument. The derivation
does not supply any of these generators.

**How many independent shifts?** Before testing the mixed identity,
allow $r$ candidate shifts and a constant $d\times r$ matrix in the
first identity. Collect current columns $L(Q(0))$ at several momenta
in a matrix $J$. A common fit requires $r\ge\mathrm{rank}(J)$.
If $r<d$ and $J$ has full row rank, the operator norm error of *any*
such fit is at least $\sigma_{\min}(J)$. Multiply the error on the
left by a unit vector orthogonal to the fit's columns. This is a
lower bound on shifts visible to these probes. It cannot exclude
additional generators acting elsewhere, determine $d$ or select a
unique normal direction.

## A lattice obstruction

* **Open patch.** If $q^2$ extends real analytically and periodically
  on the universal cover of the Brillouin torus, equality to this
  polynomial on any open set extends everywhere, impossible for
  invertible $B$. Even branch crossings cannot rescue $q$ if it is
  an eigenvalue of a finite-dimensional periodic analytic Hermitian
  Bloch matrix $H(p)$. With $P$ the displayed polynomial,
  $\det(H(p)^2-P(p)I)$ would vanish identically by analyticity.
  Along some ray $|P|$ is unbounded while $H$ is bounded. This extra
  hypothesis need not hold for an interacting or dressed band.
* **Full period.** For differentiable periodic $s_i$ with continuous
  derivative, the normalized mixed defect $L_i(D_i(0))/q-1$ (no sum)
  averages to $-1$ over a period in $p_i$. Its maximum absolute value
  and root mean square are at least one. Only this mixed test is needed.
* **Finite ring.** With $N$ sites, spacing $a$ and $k=2\pi/(Na)$,
  there is no derivative. Test an exact continuous translation law at
  the smallest positive transfer instead, including the wrapping edge.
  If every $F(p,k)$ is nonzero, then
  $$
   R(p)=\frac{\langle p+k|[D(0),Q(k)]|p\rangle}{kF(p,k)}-1
       =\frac{s(p+k)-s(p)}{k}-1.
  $$
  Telescoping gives the same mean and bounds for $R$. Already two
  momenta give opposite increments. A zero form factor can break the
  cycle. A discrete translation phase respects wrapping automatically
  and is a different target.

## Change one assumption · restrict the momentum window

Take a nearest-neighbor massive Klein–Gordon lattice in units of
continuum speed one. For canonical site oscillators use the
vacuum-subtracted Hamiltonian

$$
 H=\frac12\sum_x :\!\left[\pi_x^2+m^2\phi_x^2+
  \sum_i (\phi_{x+a e_i}-\phi_x)^2/a^2\right]\!: .
$$

Set $q=E$, $B=I$. Plane waves have annihilation part
$e^{ip\cdot x}/\sqrt{2 V E(p)}$ in $\phi_x$, multiplied by $-iE(p)$
in $\pi_x$, where $V$ counts sites. Use the local candidate
$D_i(0)=-\sum_x\pi_x(\phi_{x+a e_i}-\phi_{x-a e_i})/(2a)$.
Opposite momenta cancel the pair terms by oddness of the centered
difference. The number terms give the eigenvalue below. In particular
$\pm p$ can be energy-degenerate with opposite shifts.

$$
 E^2=m^2+\frac4{a^2}\sum_i\sin^2(ap_i/2),\qquad
 L_i(Q(0))=s_i=\frac{\sin(ap_i)}a,\qquad
 \frac{L_j(D_i(0))}{E}=\delta_{ij}\cos(ap_i).
$$

The current passes the first test exactly. It fails the mixed test
even though it is a local conserved charge. On $|p_i|\le K$,

$$
 |s_i-p_i|\le a^2 K^3/6,\qquad
 |\partial_i s_i-1|\le a^2 K^2/2 .
$$

These follow by integrating $1-\cos x\le x^2/2$. At the $d$ momenta
$K e_j$, $J=I\sin(aK)/a$. For $0<aK<\pi$ this requires at least
$d$ shifts, with a nonzero uniform margin as $a\to0$ for fixed $K>0$.
The dimension entered in the lattice.

### Finite check

In one dimension split each forward bond between its initial and final
sites with fractions $r,1-r$. Weight site terms by $e^{ikx}$ to define
$Q(k)$. Writing $E'=E(p+k)$, direct contraction gives

$$
 F=\frac{E'E+m^2+(e^{-ia(p+k)}-1)(e^{iap}-1)
 [r+(1-r)e^{iak}]/a^2}{2\sqrt{E'E}}.
$$

For $0\le r\le1$, $m>0$, the bond term has magnitude at most
$\sqrt{(E'^2-m^2)(E^2-m^2)}$, strictly less than $E'E$. Division is
safe in exact arithmetic. The normalized finite defect is
$R=\mathrm{sinc}(\pi/N)\cos(ap+\pi/N)-1$ with
$\mathrm{sinc}(x)=\sin(x)/x$. Hence for $N>2$ its RMS is
$\sqrt{1+\mathrm{sinc}^2(\pi/N)/2}$.

Run **python check.py band_shift**. The [script](../simulations/band_shift.py)
checks the trigonometry symbolically and constructs one-particle
matrices from the oscillator modes for $a=m=1$, $N=8,16,32,64,128$,
$r=0,1/2,1$. It compares both commutators, including a coherent pair
for the mixed test. Uniform operators preserve particle number, so
compression here is exact. Oscillator Hilbert spaces are infinite.
These are deterministic floating-point checks of finite matrices,
with no oscillator cutoff or clock implementation.
From 8 to 128 sites $|R(0)|$ falls from 0.099684 to 0.000402 while
RMS rises from 1.214422 to 1.224704. This is a volume change.
Separately the script samples the analytic symbol at $K=1$ for
$d=1,\ldots,5$ and $a=1,1/2,1/4,1/8$ to test refinement.

[WaveCharge.lean](../formal-proofs/ObserverGravity/WaveCharge.lean)
checks the telescoping identity, both bounds and sharpness for a
constant shift, after clearing denominators on a common integer grid
with positive transfer and nonempty cycle. The division by form
factors and real-valued KG calculation are external. In the continuum
$D_i(0)$ approaches $-R_i$ of [T27](wave-charge.md).
[T29](mixed-shift.md) reverses which mixed leg is uniform.

## Precedents and next experiment

[Kato, Sakamoto and So](https://arxiv.org/abs/0803.3121) and their
[finite-volume analysis](https://arxiv.org/abs/1212.1533) study lattice
locality and the Leibniz rule. Here only two uniform-leg matrix
elements are tested. [Teitelboim](https://doi.org/10.1016/0003-4916(73)90096-1)
uses path independence for hypersurfaces. [Brown and Kuchař](https://arxiv.org/abs/gr-qc/9409001)
introduce dust reference variables in gravity. [Höhn, Russo and Smith](https://doi.org/10.1103/PhysRevD.109.105011)
study quantum hypersurfaces in given $1+1$ Minkowski spacetime.
[Sasakura and Sato](https://arxiv.org/abs/1506.04872) recover a
deformation algebra in a formal continuum limit of a constrained tensor
model. [Lee](https://arxiv.org/abs/1912.12291) includes off-diagonal
lapse components. These comparisons caution against inferring one
scalar and three spatial constraints from a clock alone. No priority
claim for the dispersion or the lattice obstruction.

**Next.** On one set of dressed records, compare two independent
local clock implementations against a separately calibrated
displacement. Fit $B$ once, cross-check coherent input states and
bound leakage out of the tested sector. Then vary both Fourier legs
away from zero. A continuous shift fit on one diagonal band leaves
off-band matrix elements and the full constraint algebra open.
