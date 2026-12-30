# T11 · Same pressure, different local records

**O01, finite proof for review.** Fix the physical tensor factors. Use
[A01–03 and A13–15](../assumptions/) with all source states, one
independent apparatus and arbitrary finite sequences. A gate on one
allowed patch and the apparatus must commute with the entire interacting
$H+K$, where $K$ is the apparatus energy. Here the tested data are the
partition functions at **all temperatures and uniform fields**, even
before taking the thermodynamic limit. Do they fix the minimum size of
an informative contact? The answer is no.

## Two experiments with identical thermodynamics

Take a finite connected, simple, triangle-free graph with a perfect
matching by edges, and at least three matched pairs. This includes
the periodic simple cubic lattice of even side $L\ge4$. Put

$$
H_0(B)=-J\sum_{\{i,j\}\in E} Z_iZ_j-B\sum_i Z_i,\qquad J>0.
$$

On each ordered pair rotate $01\mapsto c\,01+s\,10$,
$10\mapsto-s\,01+c\,10$, fixing $00,11$. Here $c,s$ are real,
$c^2+s^2=1$ and $cs\ne0$. Let $W$ be the product of these rotations,
$S_i=W Z_i W^\dagger$ and $H_\theta(B)=W H_0(B)W^\dagger$.
For the first and second endpoints, respectively, with mate $i'$,

$$
S_i=c^2Z_i+s^2 Z_{i'}\ \pm\ cs(X_iX_{i'}+Y_iY_{i'}).
$$

The total physical magnetization is unchanged. The full joint
multiplicities of energy at zero field and magnetization agree, hence
so does $Z(\beta,B)$ for every volume, $\beta$ and $B$. The rotated
model is a finite-range commuting quantum model. It can have four-site
terms. We are comparing a larger class than classical nearest-neighbor
Ising models. Rotating the allowed patches along with $H$ would merely
change coordinates and would destroy the test.

## Which readers exist?

In the bare model any $Z_i$ controls a reversible neutral copy. A
sequence of these recovers every label, hence all energy means.
In the rotated model every singleton contact is identity on the source.
Among **all** two-site patches precisely the matched pairs admit
informative contacts.

**Proof.** First take a contact $U$ touching just one site of a
dimer $D$. Choose an external site $k$ adjacent to an endpoint
$l$ in $D$. Such an edge exists by connectedness, and triangle
freeness excludes adjacency to both endpoints. In the equation
$[U,H_\theta+K]=0$, extract the coefficient of $S_k$ by multiplying
by it and taking normalized trace on its entire untouched dimer.
The four operators $I,S_k,S_{k'},S_k S_{k'}$ are orthonormal for that
trace. Apparatus terms vanish, the field gives a scalar and all
remaining terms outside touched dimers commute with $U$. Thus
$[U,S_l]=0$. Now extract $X$ and $Y$ on the untouched mate of the
contacted site $i$. The nonzero coefficient $\pm cs$ forces
$[U,X_i]=[U,Y_i]=0$, so $U$ is identity there.

For a nonmatched pair, the connected graph of dimers has an edge
from one of the two touched dimers to a third. Use its outside endpoint
as $k$. The first extraction can now give an additional term from
the other touched dimer. The second extraction kills this term. One
touched site drops out and the singleton argument removes the other.
For a true pair either dressed sign can control a copy on that pair.
On the cubic lattice there is an exterior edge from **each** endpoint,
so the two extractions using exterior dimers force $U$ to commute with
both signs. All such contacts preserve the two labels and cannot flip
either one. This proves the criterion. A finite list of failed attempts
at a gate does not certify the absence of a gate.

For singleton histories the apparatus therefore evolves independently
of the source, including with interleaved common waits. At zero field
on a bipartite graph the aligned and checkerboard labels give the
extreme energies $\mp J|E|$. Ambiguity changes from zero to
$2J|E|=6JL^3$ on the torus. As a control, leave one dimer unrotated.
The other singletons are still blind, and both bare signs on the
exceptional dimer are readable. Align the checkerboard with the
all-plus input on that dimer by changing one minus sign. The hidden
difference is still $2J|E|-12J$ on the torus.

## Stability when contact conservation is relaxed

Keep singleton support and define $\delta_a=\|[U_a,H_\theta+K]\|$
in energy units. Each normalized extraction above is contractive.
Thus both Pauli commutators have norm at most
$r_a=\delta_a/(J|cs|)$, and the third at most $2r_a$ by multiplication.
Averaging the contact over the four Pauli conjugations changes it by
at most $r_a$ and yields an apparatus-only contraction. Telescoping,
including free waits, puts the two output apparatus vectors for any
two pure source inputs within $\sum_a r_a$ of the same apparatus
evolution after factoring out their respective free source vectors
(in joint vector norm). Equivalently compare each output to the
corresponding product, purifying mixed states if needed. The trace
norm difference of the two reduced states is at most $4\sum_a r_a$
by contractivity and the rank-one difference bound. Every record
therefore has total variation distance at most $2\sum_a r_a$.

Conversely a bare controlled NOT from a checkerboard-minus site has
contrast $c^2$ against all-plus. Its defect is $O(J|s|)$ as $s\to0$
with $c\to1$, uniformly in volume. Only the at most ten exterior bonds
of its dimer can contribute. Each changes by at most
$J(2s^2+2|cs|)$ from a term commuting with the copy, and the physical
uniform field commutes. Thus fixed nonzero contrast costs total defect
of order $J|s|$ near the identity. This prices a relaxation of A13,
without constructing its work source.

## What the arithmetic solution supplies

[Li, Li, Qi and Sun, arXiv:2612.31314v1](https://arxiv.org/abs/2612.31314v1)
give a scalar pressure expansion. None of the above requires that result.
A useful separate consequence **conditional** on their Theorem 6.1 and
Corollary 7.2 is a crossover for differentiation of the truncated series.
Let $y=e^{-4\beta J}$, $h=\beta B$,
$m_n=2\,\mathrm{Pal}_n(y)((1-y)/4)^n$ and let $\psi_N$ denote their
pressure through order $N$. Equations (6.1), (6.2) and (7.10) give
pressure error at most $N^{-1/2}$ and
$\sqrt n\,m_n\to m_{\rm sp}/\sqrt\pi$. Differentiating the finite sum gives

$$
\partial_h\psi_N=\tanh h\left(1+\sum_{n=1}^N m_n\,\mathrm{sech}^{2n}h\right),
\qquad
\lim_{N\to\infty}\partial_h\psi_N(y,x/\sqrt N)
=m_{\rm sp}(y)\,\mathrm{erf}(x).
$$

Indeed $2n\log\cosh(x/\sqrt N)=x^2 n/N+O_x(N^{-1})$ uniformly up to
$N$. The first $\epsilon N$ terms after rescaling are bounded by
$O_x(\sqrt\epsilon)$ since $\sqrt n\,m_n$ is bounded. The rest converge
by Riemann sums, giving
$x m_{\rm sp}\int_0^1 u^{-1/2}e^{-x^2u}du/\sqrt\pi$.
The first derivative of each finite truncation vanishes at $h=0$
even in the ordered phase.
$N$ is series order, not lattice volume. This calculation neither
audits the authors' Lean project nor assumes a critical power law.

For an optional check download the authors'
[coefficient CSV](https://github.com/DavetheSlayer/3d-ising-formalization-evidence/blob/main/data/b_nk_n1_to_34.csv).
With $y=1/16$ and $x=1$ the following gives approximately
0.869473, 0.856777, 0.849815, 0.845935. These are finite truncations.

~~~python
import csv, math
from collections import defaultdict
from fractions import Fraction
y = Fraction(1, 16)
pal = defaultdict(Fraction)
with open("b_nk_n1_to_34.csv") as rows:
    for r in csv.DictReader(rows):
        pal[int(r["n"])] += int(r["b_nk"]) * y**int(r["k"])
for N in (4, 8, 16, 34):
    h = 1 / math.sqrt(N)
    print(math.tanh(h) * (1 + sum(2 * float(pal[n] * ((1-y)/4)**n)
          / math.cosh(h)**(2*n) for n in range(1, N+1))))
~~~

## Evidence and scope

[Lean](../formal-proofs/ObserverGravity/Ising.lean) independently
handles the **two**-dimer open four-spin path, $c=3/5,s=4/5$, by
matrix entries including every singleton. It proves the joint spectral
identities and the blind histories, with extremal labels of energies
$-3,+3$ at $J=1,B=0$. The three-dimer hypothesis above is used for
the nonmatched-pair proof. [The exact cube check](../simulations/ising_echo.py)
uses integer matrices and rational nullities. All 8 bare singleton
dimensions are 2, all rotated ones 1. Four matched pairs have
dimension 4 and the other 24 have dimension 1.

[Cotler, Penington and Ranard](https://arxiv.org/abs/1702.06142)
study spectral determination of locality under restrictions on the
Hamiltonian class. [T10](weak-port.md) already separates spectrum and
one missing energy term. The addition here is a uniform-field invariant
family with an extensive ambiguity, a two-site matching test and a
defect scale. [T12](operator-history.md) asks what more is needed
to recover the dynamics. No priority claim.
