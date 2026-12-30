# T30 · How much must a reference leave the record sector?

**Necessary bound.** In [T29](mixed-shift.md) a uniform clock acting
diagonally on an entire mobile band fixes the reverse mixed matrix
element. Allow excursions into other states, including a reference.
They can supply the missing term, but both generators cannot have
$o(\sqrt{|k|})$ leakage while correcting an order-$|k|$ discrepancy.

## Exact calculation

Use [A32](../assumptions/). Let $P$ be the space of prepared records,
$R=I-P$, $Q$ the Hermitian uniform clock and $D$ a displacement
Fourier component. $D$ need not be Hermitian. Take unit vectors
$i,f$ in $P$ with $P Q P$ eigenvalues $e,h$, respectively. Set
$v=\langle f|D|i\rangle$. Inserting $P+R$ gives

$$
 \langle f|[D,Q]|i\rangle
 =(e-h)v+
 \langle R D^\dagger f,R Q i\rangle
 -\langle R Q f,R D i\rangle .
$$

Define $\ell_D^2=\|R D^\dagger f\|^2+\|R D i\|^2$ and
$\ell_Q^2=\|R Q i\|^2+\|R Q f\|^2$. If the left side has modulus
at most $\epsilon$, Cauchy–Schwarz and Young's inequality give

$$
 |(h-e)v|\le\epsilon+\ell_D\ell_Q
 \le\epsilon+\tfrac12(\ell_D^2+\ell_Q^2).
$$

Thus a code-preserving clock and shift cannot both act this way if
the discarded term must cancel a nonzero stress. The product bound
is invariant under reciprocal rescaling of the two generators.
For non-eigenvectors retain the in-sector commutator
$\langle f|[PDP,PQP]|i\rangle$ in place of $(e-h)v$.
This last version is the appropriate comparison for the finite
packets of [T31](slot-reference.md). The exact source Hamiltonian
there is $Q_0$. No exact eigenstate evades the endpoint identity.

### Sharpness even for exactly commuting lifts

On four real coordinates let $P$ retain the first two. For an
integer $n\ge1$ use

$$
 Q=n^{-2}\begin{pmatrix}
 n^2&0&n&0\\0&n^2+2&0&n\\ n&0&n^2+2&0\\0&n&0&n^2
 \end{pmatrix},\qquad
 D=n^{-2}\begin{pmatrix}
 0&n^2&0&-n\\n^2&0&n&0\\0&n&0&n^2\\-n&0&n^2&0
 \end{pmatrix}.
$$

Direct multiplication gives $[D,Q]=0$. For the first and second
basis vectors $v=1$, $h-e=2/n^2$, and every individual outgoing
norm is $1/n$. Both inequalities saturate at $\epsilon=0$.
This demonstrates algebraic sharpness. It supplies no spatial
transport law.

### Verification and predecessors

[Reference.lean](../formal-proofs/ObserverGravity/Reference.lean)
checks the endpoint rearrangement given two matrix element
decompositions, arbitrary finite lists of integer path products,
Young and product bounds, a positive-signal exclusion and the
four-state witness after clearing denominators. For integer units
for $Q,D$ use product units for the tolerance. The analytic argument
above treats complex Hilbert spaces. To use real components one can
rotate the matrix element to real phase and split the contractions
into real and imaginary parts. The formal proof does not develop that
reduction or the soft limit.

[Miyadera, Loveridge and Busch](https://arxiv.org/abs/1510.02063),
Lemmas 4–5, already bound commutators of restricted observables
through channel variances for commuting lifts. The application here
keeps a nonzero allowed commutator and the individual endpoints.
No priority claim for the inequality. The obstruction concerns
instantaneous generator norms. It does not bound the final leakage
of a closed sequence in the same way.
