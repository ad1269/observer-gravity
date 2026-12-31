# T82 · Which comparison coordinates really follow the particles?

**P09d.13 and R1k/R3k under [A85](../assumptions/).** Suppose observer readings have the one-positive geometry of [T81](reciprocal-records.md). Does agreement on conserved balances then force the relativistic dispersion relation? A Galilean quantum scattering model passes both tests. One more physical condition changes the answer in the continuum. A reaction changing the sum of rest energies removes a spurious direction.

## 1 · State the gap precisely

At an anchor, assign an excitation on branch $i$ at mode $k$ a reading vector $Q_i(k)=(E_i(k),z_i(k))$. Every reference $U$ scores it by $U^0 E_i-U^\perp\cdot z_i$. In T81 reference units $E,z$ both have energy units. Operationally require all of the following.

1. The anchor's first reading is the actual free packet energy including internal energy. Independent readings span the comparison space and their totals are conserved by scattering. Additivity applies on separated carriers including the reference. Any retained heat, recoil or apparatus change must appear among the legs.
2. The same species on **sharp modes** has a fixed comparison norm, and the reference modes of all species are aligned. Thus $Q_i(0)=(m_i,0)$ with $m_i=E_i(0)>0$ and $E_i^2-\|z_i\|^2=m_i^2$. This is a **mass-shell hypothesis in reading space**. It constrains the sizes of the vectors, not their dependence on $k$. It requires calibration across the internal states as well as across different particles. Its validity does not follow from agreement on classical records. A normalized positive mixture of two distinct future vectors of equal positive mass has strictly larger norm by reverse Cauchy–Schwarz. Do not impose this test on packet means without correcting for their spread.
3. A separate experiment has identified a common one-parameter translation of the interaction pattern. Its additive mode label is $k$, for example the phase under one step around a recovered cycle as in [T80](record-cuts.md). The continuum test uses an unwrapped open interval and additive $k$ with no reciprocal-lattice transfers. This is spatial input, though neither a metric nor the identification of $z$ with momentum has been specified. The finite ring in [T79](ramsey-motion.md) does not itself satisfy this continuum premise.

Here $m_i$ denotes rest **energy**. We use units $\hbar=1$. These assumptions are stronger than the output of T81. In particular a complete family of conserved observer readings is substantial. A positive theorem under them is a consistency test on candidate models.

## 2 · A false positive with real scattering

Take a continuum channel with incoming rest parameters $2,1$ and outgoing $1,1,1$. Let $T_i=k^2/(2m_i)$ and
$$
 E_i=m_i+T_i,\qquad z_i=(k,T_i),\qquad
 Q_i^{\rm mat}=E_i I+k\sigma_x+T_i\sigma_z .
$$
The numerical units here identify one unit of wave number with one unit of energy. Each matrix is positive with determinant $m_i^2$. The T81 qubit filters are reciprocal on all these inputs and arbitrary positive sums. **Every** comparison is conserved on every allowed process: total $k$ and total $E$ are conserved, and so is the sum of the rest parameters by construction. This automatically conserves kinetic energy. The extra coordinate measures that kinetic energy. Nevertheless the bands are quadratic with unbounded group speeds.

To see the comparison on a genuine quantum transition, work at fixed total label $P$. In each two- or three-particle channel use relative momenta and let $T_{\rm rel}=\sum T_i-P^2/6$. It is a positive definite quadratic in shifted relative coordinates. Use normalized form factors proportional to $\exp(-T_{\rm rel}/2)$ in each channel and couple them by $g=1/2$ plus the adjoint. This is a bounded rank-two perturbation in each fiber. It is translation invariant and has a finite width in relative position, with tails. It is not an onsite lattice vertex. The interaction preserves the common total label, and the scattering operator commutes with the free energy. The amplitude between the nonvanishing form factors is nonzero at every regular positive relative energy by the same argument as [T75](mobile-junction.md).

For example $(2,-2)\to(\sqrt3,-\sqrt3,0)$ has total label zero and total reading matrix $6I+3\sigma_z$ on each side. The relative energy is 3. The two normalized spectral densities at relative energy $t>0$ are $e^{-t}/\sqrt{\pi t}$ and $e^{-t}$ by changing the two positive quadratic forms to radial coordinates of dimensions one and two. With the T75 resolvent convention their principal values are $2\,\mathrm{Dawson}(\sqrt t)/\sqrt t$ and $e^{-t}\mathrm{Ei}(t)$ respectively, by the Gaussian Hilbert transform and exponential integral. One incident direction has total conversion probability about .00441228. Equality of the reading vectors holds on the full scattering continuum, independently of this numerical illustration. This is a possible assignment of asymptotic records. A physical nondisturbing instrument writing those matrices has not been derived.

## 3 · Changing the sum of rest energies

**Conditional theorem.** Assume §1. The five functions $E_i,z_i$ (one set per leg) are real analytic on connected mode intervals through zero, with nonconstant energy derivatives. A channel $1+2\leftrightarrow3+4+5$ connects an open set of incident pairs of unequal velocities to a relatively open piece of each regular outgoing shell with nonzero amplitude. Assume the support includes a neighborhood in the joint conservation manifold. If
$$
 \Delta m=m_1+m_2-m_3-m_4-m_5\ne0 ,
$$
then on these branches, for one common nonzero vector $b$,
$$
 \boxed{z_i(k)=b k,\qquad E_i(k)^2=m_i^2+\|b\|^2k^2.}
$$
Overlapping open channels propagate the coefficient. There is no assumption of energy-current conservation, parity of the inferred coordinates, or a fixed number of transverse components. The theorem allows the two incoming and three outgoing branches to be distinct. It does not force branches that never participate.

**Proof.** For any component $f_i$ of $z_i$, conservation follows by taking linear combinations of the spanning observer readings. The incoming sum of energy and label is locally a coordinate system since the two energy derivatives differ. Hence the outgoing momenta range over an open set in three variables, and holding their total energy and label fixed holds the incident pair locally fixed. Tangency gives
$$
 \det\begin{pmatrix}1&1&1\\E'_3&E'_4&E'_5\\f'_3&f'_4&f'_5\end{pmatrix}=0 .
$$
Work on a product box. Fix two legs at distinct energy derivatives. The third graph lies on their line. Vary either fixed leg using two distinct points from the other graphs to get the very same line on all three. Analytic continuation and integration give $f_i=aE_i+b_f k+c_i$. Substitution into the incident product neighborhood makes each incident $f_i-aE_i-b_f k$ independently constant. Continue to zero and use $f_i(0)=0$, hence $c_i=-a m_i$. Conservation on one open channel now says $a\Delta m=0$. With the stated defect every such $a$ vanishes. Stack the $b_f$ and use the fixed norm to finish. A zero vector would give constant positive energies.

This recovers a common relativistic **free dispersion**. The first energy-moment current of a packet now obeys $E_i E'_i=\|b\|^2k$. [T77](energy-current.md) imposed conservation of that current. Here it follows, at the cost of other assumptions. Wave labels can be rescaled together, so the numerical speed has no absolute meaning yet. The units and physical accessibility of the mode translations matter.

**Sharpness and robustness.** The false positive in §2 has $\Delta m=0$. If the affine reduction holds exactly but the total transverse reading fails conservation by at most $\epsilon$, its spurious coefficient has norm at most $\epsilon/|\Delta m|$. If each leg instead differs from $a(E_i-m_i)+b k$ by at most $\delta$ in vector norm, replace the numerator by $\epsilon+5\delta$. This is not a stability theorem deriving the affine form from a finite sampled collision set. Taking a low-momentum limit in which the conversion closes does not meet the open-channel hypothesis.

## 4 · Confront the actual device and a relativistic control

The releasing A channel in [T78](releasing.md) has incoming rest sum 2 and outgoing rest sum $13/4$. Its conversion is open with unequal incoming velocities. Its cosine dispersions violate §3 even locally by analyticity. More strongly, T75 applied to the surviving A block shows that every bounded additive scalar component conserved on full periodic scattering data is affine in energy on each participating band. A nonconstant affine segment cannot have constant positive norm in one-positive geometry. Its endpoints and midpoint would have equal norm, forcing equal future vectors by reverse Cauchy–Schwarz. Thus one cannot encode these bands into conserved fixed-mass timelike records just by choosing different units, dimension or a nonlinear name for momentum.

An explicit failed encoding uses $Q_i=E_i I+\mathrm{sgn}(k)\sqrt{E_i^2-m_i^2}\,\sigma_z$. The X and Z labels of the Pauli matrices are internal axes, not positions. At the two mirror outcomes of T78 the anchor reads 4, exactly as on the input. With normalized reference $\mathrm{diag}(2,1/2)$ the incoming reading is 4.12006 and the two outgoing readings are 5.09116 and 4.90884. All three obey the filter reciprocity law. They fail to describe the same conserved quantity in a second reference. Independently, T79 rejects a common squared dispersion for a bound composite and an empty head on a finite box without fixing either additive energy origin or a common mode scale.

**Even passing the theorem would leave relativity open.** Take all rest energies 1, $E_i=\sqrt{1+k^2}$, and one transverse component $k$. The process $(\sqrt{21}/2,-\sqrt{21}/2)\to(\sqrt3,-\sqrt3,0)$ has energy 5 and rest defect $-1$. Reuse a smooth rank-two conversion with nonzero Gaussian form factors and multiply its strength by a smooth function of total $P$ which is nonzero near zero and vanishes outside a bounded interval. All the charges are conserved on the free scattering data. Yet a sufficiently boosted copy of the same event has zero conversion amplitude, violating Lorentz covariance of the dynamics. This interaction has nonlocal tails. No locality or covariance theorem is being invoked. Even the physical identification of the observer records with active boosts remains to be proved.

[reference_cone.py](../simulations/reference_cone.py) reproduces the algebra, numerical conversion and second-meter discrepancy. [FilterMotion.lean](../formal-proofs/ObserverGravity/FilterMotion.lean) checks the Galilean identity, removal of the drift coefficient and a two-component dispersion identity after the shell reduction. See [RelationalMotion.lean](../formal-proofs/ObserverGravity/RelationalMotion.lean) for the midpoint step. The shell arguments are analytic and pending review. Related work includes [Spohn on collision invariants](https://arxiv.org/abs/math-ph/0605069), [Hertzberg, Litterer and Sandora on boosts and stress](https://arxiv.org/abs/2005.01744) and [Höhn and Müller on quantum communication](https://arxiv.org/abs/1412.8462). The proposed narrower result is the rest-sum test distinguishing a conserved internal reading from actual mode transport.

**Next falsifier.** Match two experiments by their *observed* reciprocal readings. Include preparation and inspection of the reference. Compare the transition probabilities with the required flux normalization after changing observer. If matched probabilities disagree even after including the apparatus, a Lorentzian table has still not become a relativity principle.
