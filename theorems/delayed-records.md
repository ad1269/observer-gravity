# T44b · How much must delayed comparisons disagree?

**First bounds for R2d under A47.** Keep the full initial $BC$
state, both initial triple bit distributions and *every* finite
classical history on $BC$ from [T44](classical-history.md). In
particular repeated resets and readouts are allowed. Work on exactly
four qubits at $h=1$, fixed positive calibration, no additional ready
register. Let $\Omega\ge\eta I$ for $\eta>0$. Reset only $C$ to
$c=0,1$ and wait $T$. Define $E(\eta)$ as the infimum over admissible
models of the worse of the two probabilities $\Pr((A,E)\ne(c,c))$.
In this note $E$ as a qubit label is distinct from the function
$E(\eta)$.

Use $p,q$ from [T43](classical-clock.md) and set
$a=(1+e+e^2)/3$, $\nu=a\eta$. For all sufficiently small floors,

$$
(1+7a)\eta\le E(\eta)\le 8a\eta.
$$

There is also a narrower asymptotic bracket,

$$
28.0119 < \liminf_{\eta\downarrow0} E(\eta)/\eta < 29.0234 .
$$

The upper bound on the liminf uses a sequence of floors.
We have not proved a limit, uniform upper bound of that size
or exact optimality.

## Repeated resets localize the third bit

Use T43 through its spectral calculation, which needs only the
specified records. Complementing all bits gives the corresponding
result in the two-excitation sector. The same hidden bit $F$ is
obtained since it is defined by the one-step image of $B$. The
rate is one. Each of the six nonuniform vertices belongs to a
three-level orbit. Both uniform vertices are invariant.

A two-step experiment forces $F$ to act on the exterior $AE$ alone.
Since it commutes with the initial bits, its value-$c$ projector
is block diagonal in $BC$, with exterior projections $F_{c,x}$
for each pair $x$. Reset $C=c$ and evolve for $T$. By faithfulness
the support is now the entire $F=c$ subspace. Replace $BC$ by an
arbitrary pair $y$. The exterior support after discarding $BC$ is
the span of the ranges of all $F_{c,x}$. After another $T$ the
shared bit $B$ must equal $c$ with certainty in the target.
Thus every one of those ranges lies inside $F_{c,y}$ for every
$y$. All are the same. Write the common rank-two subspaces as
$H_0,H_1$, using that $F$ is unitarily conjugate to a single bit.

## A uniform lower bound

Write $R_{fbd}$ for the exterior diagonal block of $\Omega$ in
the joint vertex $(F,B,C)=(f,b,d)$, supported on $H_f$. It has
trace $q$ for a uniform vertex and $p$ otherwise. Its two eigenvalues
are at least $\eta$ in a uniform vertex and at least $\nu$ in a
nonuniform vertex. Indeed each three-level ladder has relative
eigenvalues $1,e,e^2$ and equal position weights, so the smallest
allowed position mean is $a\eta$. The ladder bases on distinct
channels are orthogonal.

The step $V=U(T)$ maps each vertex $(f,b,c)$ onto $(c,f,b)$ by
a unitary $W_{fbc}:H_f\to H_c$. Stationarity implies
$W_{fbc}R_{fbc}W_{fbc}^\dagger=R_{cfb}$. After the reset to $c$
the exterior output is

$$
\gamma_c=\sum_{f,b,d}W_{fbc}R_{fbd}W_{fbc}^\dagger.
$$

The reset removes off-diagonal terms in old $C$. The final trace over
$BC$ removes the other off-diagonal terms since the output pair is
$(f,b)$. Each summand contributes an error
$\ell(R,z)=\mathrm{Tr}\,R-\langle z|R|z\rangle$ with $z_c=|cc\rangle$
and $R$ the transported block. This is at least its smaller eigenvalue
even when $z_c$ is outside the two-dimensional support.

The six nonuniform terms contribute at least $6\nu$, the crossed
uniform term at least $\eta$. The unaltered uniform term $R_{ccc}$
contributes at least $\nu$ by a separate argument. For the shared
pair $cc$, both prescribed exterior bit marginals give weight $q$
at $c$ and $p$ at $\bar c=1-c$. Subtracting the two diagonal entries
of this classical two-by-two table gives $q-p$. Consequently

$$
\ell(R_{ccc},z_c)
\ge q-\Pr(A=E=c,BC=cc)
=p-\Pr(A=E=\bar c,BC=cc)\ge\nu .
$$

For the last inequality the exterior block at fixed $BC=cc$ is
$R_{ccc}\oplus R_{\bar ccc}$ since the excitation sectors are
invariant. Its largest eigenvalue is at most $\max(q,p-\nu)=p-\nu$
when $\nu\le p-q$. Summing gives the stated lower bound. The
upper bound takes $\delta=\nu$ in T44 for $2\nu\le q$.

## Why the leading lower bound is strictly larger

For any candidate write its worst error as $(1+7a)\eta+d$.
It suffices to study $d=O(\eta)$ by the available upper bound.
For each bit $i$, write $j=1-i$ and consider three nonnegative
excesses from the preceding accounting.

* $d_1$ is the excess above $\nu$ of the unaltered block
  $R_{iij}$, read at $z_i$.
* $d_2$ is the excess above $\nu$ of $R_{jii}$, read at $z_j$.
* $d_3$ is the excess above $\eta$ of the crossed $R_{iii}$,
  transported by $W=W_{iij}$ and read at $z_j$.

The unaltered terms in a trial are precisely the stationary blocks
with that trial's value of $F$. For $i=0,1$ these six terms are
distinct. Thus for at least one choice $d_1+d_2+d_3\le d$.
Let $u,v$ be principal eigenvectors of $R_{iii},R_{iij}$.
Then $Wv$ is principal for $R_{jii}$. Put
$\mu=\lambda_{\min}(R_{iii}|_{H_i})$, so $\eta\le\mu\le\eta+d_3$.

For a rank-two block of trace $w$, smaller eigenvalue $m$ and
principal vector $x$ the error on $z$ lies between
$m+(w-2m)s(x,z)^2$ and $m+w s(x,z)^2$, where
$s(x,z)=\sqrt{1-|\langle x,z\rangle|^2}$. These follow by expanding
in the two eigenvectors. This sine distance equals the operator norm
of the difference of the two rank-one projections. Apply the triangle
inequality along $z_i,v,W^\dagger z_j,u$, interpreting the middle
comparison as $s(Wv,z_j)$ and the last as $s(z_j,Wu)$.
Formally extend $W$ to any unitary on the full exterior to cover
targets outside $H_j$. Cauchy–Schwarz yields

$$
\nu-\mu\le q s(z_i,u)^2
\le q\left[\frac{2}{p-2\nu-2d}+\frac{1}{q-2\eta-2d}\right]
(d_1+d_2+d_3-\mu+\eta).
$$

The first inequality uses the unaltered uniform term. The denominators
are positive for small floors since each smaller eigenvalue is bounded
by its trial error contribution. The factor multiplying the excess
sum is greater than one, so $\nu-\eta$ is bounded by that factor times
$d$. Taking a sequence approaching the infimum to $o(\eta)$ gives

$$
\liminf E(\eta)/\eta\ge 1+7a+\frac{a-1}{1+2q/p}
=28.0119516\ldots
$$

## A coherent flag improves the diagonal construction

T44 still works with a positive flag density matrix $\tau_n$ having
the same diagonal as before. Each sector still evolves by a tensor
product and tracing the flag still removes its unitary. Coherence
does matter for the later private comparison.

Choose $\eta_m=q/(1+e^{3m})$ for positive integers $m$, set
$x=0.06$, $r=(a+x)\eta_m$ and define

$$
H(w,l,\phi)=\frac1w
\begin{pmatrix} w-r & z\\ \bar z&r\end{pmatrix},
\qquad z=e^{i\phi}\sqrt{(r-l)(w-r-l)}.
$$

Use $X=H(q,\eta_m,0)$ for sectors zero and three and
$Y=H(p,a\eta_m,\pi/6)$ for one and two. The flag eigenvalues are
$l/w,1-l/w$ so the minimum eigenvalue of the whole model is
$\eta_m$. Both initial classical marginals and every shared history
are preserved. At $T$, $X^{iT}$ is scalar. Seven of the eight old
vertices therefore contribute $r$ each. The remaining uniform vertex
moves into a nonuniform sector. For either reset the exact error is

$$
7r+q\,(Y^{iT}X Y^{-iT})_{11}
$$

where the index $1$ denotes flag value one. To evaluate its limit
divide out the phase on the principal eigenvector of $Y$. The other
phase tends to $\omega=e^{2\pi i/3}$ because $aq/p=e$. The normalized
principal vectors of $X,Y$, with first coordinate real positive, have
second components
$\sqrt{(a+x-1)\eta_m/q}$ and $e^{-i\pi/6}\sqrt{x\eta_m/p}$ respectively
up to $o(\sqrt{\eta_m})$. The second component of the transported
first vector is $\omega$ times the listed amplitude for $X$ plus
$1-\omega$ times the listed amplitude for $Y$, at the same precision. The small
eigenvalue of $X$ contributes another $\eta_m$ after multiplication
by $q$. Since $(\bar\omega-1)e^{-i\pi/6}=-\sqrt3$, the ratio tends to

$$
7(a+x)+1+\left(\sqrt{a+x-1}-\sqrt{3xq/p}\right)^2
=29.0233064\ldots .
$$

This improves $8a=29.6195678\ldots$ along this sequence. It does
not determine the optimal flag or exclude other encodings.

**Verification.** [Python](../simulations/modular_classical.py)
checks $m=1,2,3,4$ by full matrices, including the two-step resets,
spectral floor and both outer errors. Error divided by floor runs
from 28.9432070 to 29.0232968 for those choices. The inequalities
and limits are analytic and have not been formalized in Lean.
[Open problem](../open-problems/Relational.md).
