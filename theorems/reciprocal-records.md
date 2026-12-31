# T81 · Which quantum comparisons admit Lorentzian coordinates?

**R1k/R3k under [A84](../assumptions/).** No position, speed, momentum, spatial direction or common time coordinate enters this calculation. Start with positive, repeatable records and compare how each observer scores the others. We ask whether different units can make those readings reciprocal, and how that condition behaves when references are combined. The distinction between a geometry of readings and one of actual motion is tested in [T82](collision-kinematics.md).

**Results.** A reciprocal table with a suitable composite comparison law has one positive direction after quotienting out undetectable labels. A concrete quantum comparison protocol admits a finite test for this structure. With full control of an ordinary complex register it selects a qubit among nontrivial sizes. A restricted four-level register can instead give five transverse directions. Two independent qubits can already spoil the comparison by classical mixing. None of these results forces a physical spacetime dimension.

## 1 · A theorem about batches of standards

Let $G_{ij}$ be the reading of observer $i$ on standard $j$ after choosing units, with $G_{ii}=1$, $G_{ij}=G_{ji}\ge1$. An observer gives the smallest reading to its own standard. For positive batches $x,y$ of copies, the bilinear raw score is $B(x,y)=x^T G y$. Test the following extra operation.

* Every batch with each entry a positive integer can be used as a comparison reference. Its measured ratios on targets agree with summing the member scores, up to one unknown gain for that reference. Thus $r(x,y)/r(x,x)=B(x,y)/B(x,x)$.
* Cross comparisons obey $r(x,y)r(y,x)\ge r(x,x)r(y,y)$. Equivalently the product of the two ratios is at least one. This follows if independently normalized batches each get their lowest score against themselves. Arbitrary quantum devices need not meet either requirement.

It follows that
$$
 B(x,y)^2\ge B(x,x)B(y,y)
$$
on positive batches. This is the reverse Cauchy–Schwarz inequality on the positive cone. It already encodes substantial geometric content. The benefit of the batch formulation is that it only invokes preparations with positive multiplicities.

**Proof of signature.** Fix a strictly positive integer $a$. For any signed integer $w$ choose $n$ large enough that $na+w$ is strictly positive. Testing against $a$ cancels both powers of $n$, leaving
$$
 B(a,w)^2-B(a,a)B(w,w)\ge0.
$$
Clear denominators and use continuity to get the result for real $w$. Hence $B$ is negative semidefinite perpendicular to $a$. Remove its radical, the labels invisible to all readings. Since $B(a,a)>0$, the remaining signature is $(1,r-1)$ for $r=\mathrm{rank}\,G$. Conversely, future unit vectors of any one-positive form have the stated property on all positive sums by the ordinary Cauchy–Schwarz inequality on their transverse components. The theorem is a test for such a representation, not an independent explanation of why the inequality holds.

At a unit anchor 0 the matrix $K_{ij}=G_{0i}G_{0j}-G_{ij}$ is positive semidefinite. Factor $K$ as a Euclidean Gram matrix of vectors $z_i$. The coordinates $(G_{0i},z_i)$ have norm one under $(E,z)^2=E^2-\|z\|^2$. A change of orthonormal basis preserving this form and future orientation is a Lorentz transformation. The data do not force a transitive physical group of changes of observer or a clock trajectory. A synthetic check with seven records recovers rank four and centered rank three. Those data were generated from that model.

**Small counterexample.** Three perfectly reciprocal standards with
$$
 G=\begin{pmatrix}1&2&8\\2&1&2\\8&2&1\end{pmatrix}
$$
pass all individual minimum tests. A batch of the two outside labels compared with the middle gives squared cross reading 16 against product 18. Even $(1,1,1)$ and $(1,2,1)$ give $32^2-27\cdot38=-2$. Pairwise agreement is too weak. [Lean](../formal-proofs/ObserverGravity/RelationalMotion.lean) proves the integer reduction, signed extension, strict negativity modulo invisible directions, examples and gap identities.

## 2 · A physical comparison with no assigned direction

Represent a stream of records by a positive definite $d\times d$ intensity matrix $A$. Each arrival has state $A/\mathrm{Tr}A$ and the expected number in a common preparation batch is proportional to $\mathrm{Tr}A$. Independent streams add as matrices. Choosing an atomic record register, these preparations and a common comparison procedure are inputs.

An observer adjusts **one successful Kraus operator** $F_A$ until its own transmitted record is maximally mixed. Then $F_A A F_A^\dagger=\lambda I$ implies $F_A^\dagger F_A=\lambda A^{-1}$, with $0<\lambda\le\lambda_{\min}(A)$. The transmitted counts on target $B$ relative to its own are
$$
 R(A,B)=\tau(A^{-1}B),\qquad \tau=\mathrm{Tr}/d .
$$
The self success probability is $d\lambda/\mathrm{Tr}A$. This gives a finite instrument by adding a failed branch with Kraus operator $(I-F_A^\dagger F_A)^{1/2}$ and a flag. State calibration, matched input intensities, a phase convention for noncommuting settings, fresh preparations and postselection are resources. A depolarizing channel can whiten every input without this law. The single invertible success branch matters. This is an experiment with count ratios. Nothing yet identifies them with physical energy.

**Reciprocity test.** Is there one positive scale $s_A$ for each reference such that $g(A,B)=(s_B/s_A)R(A,B)$ is symmetric? Exactly when every triangle satisfies
$$
 R(A,B)R(B,C)R(C,A)=R(A,C)R(C,B)R(B,A).
$$
Multiplication proves necessity. For sufficiency choose a base $I$, $s_I=1$, and $s_A^2=R(A,I)/R(I,A)$. The triangle through $I$ gives the result on every pair. This cycle argument is elementary detailed balance. Product one on the cycle is invariant to unknown changes in stream intensity. A single pair is never enough to falsify it.

## 3 · Finite test and quantitative obstruction

Let $W$ be a real linear subspace of Hermitian matrices containing $I$. Assume all positive definite points of this section are available. Take a traceless $X\in W$, $A_t=I+tX$, $F_t=\tau(A_t^{-1})$, $q_t=(1-1/F_t)/t^2$ for nonzero $t$. The observable signed triangle defect, normalized by the two returns, is
$$
 D(t,s)=\frac{R(A_t,A_s)}{F_t}-\frac{R(A_s,A_t)}{F_s}
       =ts(q_s-q_t).
$$
Indeed $R(I,A_t)=1$ and $R(A_t,A_s)=F_t+(s/t)(1-F_t)$.

**Two triangles suffice on each line.** Choose $h>0$ with $3h\Lambda<1$, $\Lambda=\|X\|_{\rm op}$. If $D(h,2h)=D(2h,3h)=0$, then
$$
 X^2=\tau(X^2) I .
$$
To prove this, view matrices as a Hilbert space with inner product $\tau(Y^\dagger Z)$. Split off the unit vector $I$ and let $C$ be left multiplication by $X$ compressed to its orthogonal complement. It is self-adjoint with norm at most $\Lambda$. Left multiplication by $A_t$ has blocks $1,tX^\dagger_{\rm vec},tX_{\rm vec},I+tC$ in this decomposition, where the off-diagonal entries use the **vector** $X$. The upper left inverse entry is $F_t$. The Schur complement gives
$$
 q_t=\langle X,(I+tC)^{-1}X\rangle .
$$
For an eigenvalue $c$ of $C$ the second difference of the resolvent at $h,2h,3h$ is
$$
 \frac{2h^2 c^2}{(1+hc)(1+2hc)(1+3hc)} .
$$
Every denominator is positive. The second difference can vanish only if $CX=X^2-\tau(X^2)I=0$. More quantitatively, if both absolute defects are at most $\eta$, the upper bound on the second difference is $\eta/(6h^2)+\eta/(2h^2)$. Hence
$$
 \boxed{\|X^2-\tau(X^2)I\|_{2,\tau}^2
 \le \frac{\eta}{3h^4}\prod_{j=1}^3(1+jh\Lambda)} .
$$
The left side is a variance in the normalized trace. Small contrasts cost precision. A symmetric comparison alone can miss the obstruction. For $X=\mathrm{diag}(1,-1,0)$ the $-h,h$ triangle passes, while at $h=1/8$ the two positive-step defects are $3/8977$ and $5/2867$ and the variance is $2/9$.

For finite data the bound requires errors on **ratios**. On the lines above trace-normalized inputs all have the same intensity. Choose $\lambda=1-3h\Lambda$ for both nonidentity filters. Then $F_t\ge1$ by convexity and each return probability is at least $\lambda$. With empirical error $\epsilon<\lambda/2$ on each probability, any measured ratio of probabilities differs by at most $2\epsilon/\lambda+2\epsilon/\lambda^2$. Add twice this allowance to each measured defect, assuming exact preparations. For $M$ probabilities estimated from $n$ independent trials each, the union failure bound is $2M e^{-2n\epsilon^2}$. The bound does not cover systematic miscalibration.

## 4 · Classification and the composition trap

Apply §3 on each traceless basis direction $X_i$ of $W$ and each $X_i+X_j$. These $m(m+1)/2$ lines for $m=\dim W-1$ suffice by polarization. In a trace-orthonormal basis,
$$
 X_iX_j+X_jX_i=2\delta_{ij}I .
$$
Conversely, this Clifford relation makes every element $A=a I+x\cdot X$ satisfy
$$
 A^{-1}=\frac{aI-x\cdot X}{a^2-\|x\|^2},\qquad
 M_A=\sqrt{a^2-\|x\|^2},\qquad s_A=1/M_A
$$
for positive definite $A$, since traceless nonzero combinations have both eigenvalues $\pm\|x\|$. Thus
$$
 g(A,B)=\frac{ab-x\cdot y}{M_A M_B}\ge1 .
$$
All triangles close, and positive batches of rescaled inputs are again in the cone. For a batch of unit standards write $M_x=\sqrt{B(x,x)}$. Its own-normalized raw ratio is $B(x,y)/B(x,x)$, whereas the symmetric reading on normalized batches is $B(x,y)/(M_x M_y)$. Their crossed products agree as required in §1. At the identity, $a=\tau(A)$ can be fixed by total intensity. For arbitrary normalized observer $U$, the target score $M_A g(U,A)$ is linear in $A$. These are the familiar spin factors. The new test proposed here uses finite transmission comparisons to diagnose membership. We have not proved an approximate representation theorem for noisy Clifford generators.

**Dimension.** For the entire complex Hermitian space, a qubit has the three Pauli matrices and passes. The scalar case is trivial. For every $d\ge3$ take $I$, $\mathrm{diag}(2,1,\ldots)$, $\mathrm{diag}(4,1,\ldots)$. The forward/reverse cycle ratio is
$$
 \frac{(d+1)^2(4d-3)}{(d+3)(2d-1)^2}.
$$
The denominator minus numerator is $3(d-1)(d-2)$. Already a classical diagonal triple at $d=3$ yields $24/25$. Some pair must retain absolute log imbalance at least $\log(25/24)/3$ under every choice of scales. Restricting preparations changes the answer. A four-level system with generators
$$
 X\otimes I,\ Y\otimes I,\ Z\otimes X,\ Z\otimes Y,\ Z\otimes Z
$$
for Pauli $X,Y,Z$ passes in **five** transverse directions.

**Two local qubits.** Purely product references have factorized raw ratios, hence pass all reciprocal cycles on product inputs. Permit classical mixtures on the four-level space. Then $I_4,I_4+P\otimes P,I_4+3P\otimes P$ with $P=|0\rangle\langle0|$ give $325/343$. These are full-rank separable intensities. Even a linear section containing independent infinitesimal controls $Z\otimes I$ and $I\otimes Z$ fails the section test, since their sum squares to $2I+2Z\otimes Z$. An explicit way around this is to treat the two systems as successive emissions on the **same** qubit record algebra and pool intensities there. The price is erasing information about which system carried the record and losing joint correlations. A principle for selecting such a common algebra remains missing.

## 5 · What this buys

The comparisons can be computed with every probe in a single laboratory. They can give a future hyperboloid with three transverse coordinates even when the records never travel. A normalized congruence of qubit intensities induces a Lorentz transformation up to scale. Physically implementing an active nonunitary filter can fail. Passive changes of reference, selected experimental outcomes and freely moving observers must be distinguished. [T82](collision-kinematics.md) tries to attach this geometry to exchange dynamics.

[reference_cone.py](../simulations/reference_cone.py) checks exact rational and complex matrices, both sections and the failed composites. [FilterMotion.lean](../formal-proofs/ObserverGravity/FilterMotion.lean) checks cycle necessity, the cleared diagonal identity and the zero-defect scalar implication given the estimate. No operator inversion is formalized.

**Prior work.** [Verstraete, Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0011111) connect local filters to Lorentz transformations. [Höhn and Müller](https://arxiv.org/abs/1412.8462) obtain Lorentz transformations up to scale operationally from quantum communication under different assumptions. See also [the local quantum Mach principle](https://arxiv.org/abs/1811.02555), [Jordan composites](https://arxiv.org/abs/1606.09331) and [hyperbolic distance matrices](https://arxiv.org/abs/2005.08672). Neither Lorentzian coordinates from qubits nor the signature test as abstract mathematics are claimed new. The finite two-triangle bound, its comparison model and the collision falsifiers are the narrower contributions to review.
