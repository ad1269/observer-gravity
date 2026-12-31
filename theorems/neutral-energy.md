# T69 · Can a boundary be forced to register neutral energy?

**P09d.10 under [A72](../assumptions/).** Test three statements separately. Does more energy imply a different closed electric flux? Does it change any exterior measurement at one time? Can an observer detect the energy through a long sequence of interactions? **All three implications fail in general.** With a changed microscopic coupling a single boundary link can probe every mode. Even then, a localized neutral excitation can require exponentially long acquisition at bounded coupling. A separate exchange condition below would force a universal charge law for participating gaps. It is a physical premise to test, not a consequence of Gauss's law.

## 1 · An exact obstruction, including all exterior histories

Use the noncompact model of [T67](gauss-record.md), unit scales. The flux through a closed cut equals its enclosed charge. At fixed charge even an excited Maxwell mode returns the same bit in [T68](flux-reader.md). A decoupled interior oscillator trivially hides arbitrary energy. Can we eliminate that example by requiring a nonzero interaction?

Take $b$ an oriented interior plaquette boundary, $Db=0$, $\|b\|^2=4$, $B=b^TA$. First, $e^{-i\alpha B}$ applied to the field ground state raises its energy by $2\alpha^2$ and commutes with every disjoint equal-time exterior measurement. This is a field-only counterexample, with no extra matter. It can radiate later.

For a stationary test add a neutral oscillator of occupation $n$ and use

$$
H=H_M+\Omega n+U n^2+g n\, b^TE,\qquad U>2g^2,\quad \Omega>0 .
$$

Here $H_M$ is the full Maxwell Hamiltonian. All terms are gauge invariant. Define the interior unitary $W=\exp(i g n B)$. Since $W^\dagger E W=E+gn b$,

$$
H=W^\dagger H_M W+\Omega n+(U-2g^2)n^2 .
$$

This also defines the self-adjoint domain. In $W^\dagger|n,\mathrm{vac}\rangle$, using the charged field ground at any fixed external sources, excess electric energy is $2g^2 n^2$ and mean interaction energy is $-4g^2 n^2$. The net gap is $\Omega n+(U-2g^2)n^2$. The longitudinal field is orthogonal to the loop.

Any sequence of interventions confined to the exterior, including couplings to a clock and an adaptive apparatus, commutes at each insertion with $W$ and $n$. Transform to the undressed description. The neutral Hamiltonian factors out of the full protocol, so all outcome distributions coincide at all times for these preparations. This is stronger than equal means or an equal flux. It explicitly exploits a conserved occupation and a coupling removable by an interior change of variables. A nonzero interaction coefficient and real redistribution of energy alone do not suffice. The construction would be excluded by a requirement that every excited mode can exchange energy with the exterior.

## 2 · The obstruction to a literal boundary Hamiltonian

Let $P$ project onto a proposed physical code, with Hamiltonian $H_c$ on it. Suppose a Hermitian boundary observable $F$ approximates $H_c$ in compression, $\|PFP-H_c\|\le\epsilon$ on the code. Let $O$ be a bounded bulk operation, $[F,O]=0$. For two normalized energy eigenstates $i,j$ in the code,

$$
|E_i-E_j|\,|O_{ij}|
\le 2\epsilon\|O\|
+\|(1-P)O^\dagger i\|\,\|(1-P)Fj\|
+\|(1-P)Fi\|\,\|(1-P)Oj\|.
$$

Insert $P+(1-P)$ in the two products of the commutator and apply Cauchy–Schwarz. Assume the indicated vectors are in the domains or work in a finite regulator. If the boundary operator preserves the code, a unit-norm local transition of unit matrix element across gap $\Delta$ requires error at least $\Delta/2$. The same holds for a code-reducing bulk operation. Merely matching the compressed matrix allows leakage. [GaussRecord.lean](../formal-proofs/ObserverGravity/GaussRecord.lean) checks the exact integer matrix identity, a squared bound and a three-dimensional compression counterexample.

This is related to [Marolf's kinematic nonlocality argument](https://arxiv.org/abs/1409.2509), [gravitational dressing](https://arxiv.org/abs/1903.06160), and [T07](patch-energy.md). A genuine boundary generator in a dynamical theory would require changing the observable algebra, allowing a nonlocal dressing of what looks like an interior transition, or another explicit way around these premises. A history measurement avoids the equal-time commutation premise.

## 3 · A positive observability test with genuine energy exchange

Make a strip of $N$ square plaquettes with open edges and no charges. This is a separate finite geometry. In an oriented cycle basis $C$, write $E=C^T x$ and $\pi=-CA$. Then $[x_j,\pi_k]=i\delta_{jk}$ on reduced phase space. The magnetic term is $\pi^T\pi/2$ and $CC^T$ is tridiagonal with diagonal 4 and adjacent entries $-1$. Orient the left and right end meters to see $x_1,x_N$.

Add a neutral canonical mode $x_0,\pi_0$ beside the left end, with potential $(4+v)x_0^2/2$ and genuine local coupling $-x_0x_1$. The latter uses the left link's electric field, hence is gauge invariant. The whole Hamiltonian is

$$
H_v=\tfrac12\sum_{j=0}^N\pi_j^2+\tfrac12 x^T K_v x,\qquad
K_v=\operatorname{tridiag}(-1,4,-1)+v|0\rangle\langle0|,\quad v\ge0 .
$$

Its minimum stiffness exceeds 2. The neutral oscillator can transfer energy to the field. Total Gauss flux remains exactly zero.

Every mode has nonzero right amplitude. A zero end entry would recursively force the entire eigenvector to vanish. The same recurrence implies simple spectrum. More directly, writing $X(t)=x_N(t)$, recover $x_{N-1}=\ddot X+4X$ and then $x_{j-1}=\ddot x_j+4x_j-x_{j+1}$ down to $x_0$. First derivatives give all momenta. This is an operator identity for **free evolution**. It is not a prescription to measure incompatible quadratures sharply on one copy.

For a physical probe allow one qubit to apply an externally shaped force $h(t)|1\rangle\langle1|\,x_N$. If $\omega_k^2$ and $b_k$ are the eigenvalues and right entries of normalized real modes, the two arms differ in the interaction picture by a Weyl displacement, up to a known scalar phase,

$$
\alpha_k=-i\frac{b_k}{\sqrt{2\omega_k}}\int_0^T h(t)e^{i\omega_k t}\,dt .
$$

The higher time-ordering terms reduce to a scalar by the canonical commutator. Real sines and cosines of these distinct positive frequencies have an invertible Gram matrix on any open time interval. Thus any finite displacement is synthesizable given enough force. Prepared qubit coherence reads its characteristic function. On repeated identical preparations, second derivatives at zero determine the energy for finite second moments. This use of one-qubit oscillator tomography has [direct precedent](https://arxiv.org/abs/1109.2022). The geometry, Hamiltonian and phase reference are supplied. No time-independent boundary energy observable or autonomous single-copy calorimeter follows.

A falsifier is to replace $x_0$ by two identical oscillators coupled through $-(x_a+x_b)x_1/\sqrt2$. Each has nonzero microscopic coupling. The antisymmetric mode is exactly absent at the detector and can hold unlimited energy. Cyclicity of the end observable, meaning that its free time translates span all linear quadratures, was essential.

## 4 · An observable quantum that costs exponential time to see

Use $v>1$ fixed and large enough $N$. Compare the full vacuum and one quantum in the highest mode, all other modes in vacuum. The energy gap is order one. For a fixed sufficiently small desired detector trace distance and a fixed nonzero upper bound on the applied force, the necessary and sufficient interrogation time at the right end is

$$
\boxed{T_{\rm detect}=\Theta(v^N)} .
$$

This concerns one preparation and a detector coupled **linearly** through $x_N$. It does not cover probes of arbitrary strength, detectors initialized in correlation with the input, other contacts, or access to the whole strip.

**Spatial decay.** A solution above the band has components proportional to $(-r)^j(1-r^{2(N+1-j)})$, frequency squared $4+r+r^{-1}$, and

$$
v=\frac{1-r^{2N+4}}{r(1-r^{2N+2})},\qquad 0<r<1 .
$$

This solves the recurrence with zero continuation at $N+1$ and the defect equation at 0. Writing $r=e^{-\kappa}$ gives $\sinh((N+2)\kappa)/\sinh((N+1)\kappa)$, increasing from $(N+2)/(N+1)$ to infinity by monotonicity of $x\coth x$. For fixed $v>1$, $r\to1/v$ with exponentially small error by substitution, since $r$ stays bounded below one. Interlacing with the principal submatrix on sites $1,\ldots,N$ places all other modes below 6 in squared frequency. After normalization the highest mode has endpoint amplitude

$$
|b_*|\sim (1-v^{-2})^{3/2}v^{-N},\qquad
\omega_*^2\to 4+v+v^{-1}.
$$

With $v=0$ the corresponding end amplitude instead has magnitude $\sqrt{2/(N+2)}\sin(\pi/(N+2))$.

**Lower bound for general detector controls.** Let the apparatus interact via $x_N\otimes B(t)$ with $\|B(t)\|\le g$, with arbitrary apparatus-only evolution independent of the hypothesis. Assume well-defined unitary evolution, for instance piecewise smooth bounded controls and a finite apparatus. Remove just the target mode from the coupling. In this comparison evolution the detector states coincide and the target remains a free number state. Duhamel integration on the comparison vectors bounds the actual detector trace distance (half trace norm) by

$$
\frac{(1+\sqrt3)|b_*|}{\sqrt{2\omega_*}}\int_0^T\|B(t)\|\,dt .
$$

Indeed the target position has root mean square $\sqrt{(2m+1)/(2\omega_*)}$ for $m=0,1$. Pure-state norm error bounds trace distance after discarding the field. This proves the exponential lower bound without assuming weak dynamics in the other modes.

**Matching protocol.** Use the calibrated qubit probe of §3 in an equal arm superposition. Choose $h(t)=g'\cos(\omega_*t)$ at fixed sufficiently small $0<g'\le g$, with $T=4\sqrt{\omega_*}/(g'|b_*|)$. The resonant integral gives $|\alpha_*|=\sqrt2+O(g'|b_*|)$, including the counter-rotating correction. The other modes have $\sum_{k\ne *}|\alpha_k|^2=O((g')^2)$ uniformly by the frequency separation and $\sum b_k^2=1$. The vacuum and one-quantum displacement expectations differ by $|\alpha_*|^2 e^{-\sum_k|\alpha_k|^2/2}$. Thus the final qubit trace distance is

$$
\mathcal D=\tfrac12|\alpha_*|^2 e^{-\sum_k|\alpha_k|^2/2},
$$

close to $1/e$ for small gain. This is a nonvanishing advantage, not perfect detection. It requires accurate resonance over exponentially long times. At fixed time a bounded-force observer can lose the neutral signal even though it is present in the exact history algebra.

## 5 · What extra condition could force a flux law?

A possible additional axiom is **repeatable energy exchange with a common standard**. The following conditional test separates the conversion premise from conservation. Take a measured reference transition $(\epsilon,q_*)$, $\epsilon>0$, $q_*\ne0$, in energy and boundary charge units. For any candidate transition $(\Delta,q)$, $\Delta>0$, require that for arbitrarily large $n$ the energy of $n$ upper copies can be converted to $m_n$ reference excitations with sublinear net unaccounted energy $B_E(n)$. Include work, recoil, binding, preparation changes of the apparatus and all residual energy. Count energies and charges additively for independent modules or bound every nonadditive term explicitly. Suppose total port charge is conserved in the closed experiment and any net residual charge has magnitude at most $B_Q(n)$. Then

$$
|q-(q_*/\epsilon)\Delta|
\le [B_Q(n)+|q_*|B_E(n)/\epsilon]/n .
$$

This follows by eliminating $m_n$ from the two balances. A sublinear charge remainder would force the same coefficient for all participating gaps, including neutral degrees of freedom, even for irrational energy ratios. The simple balances alone are insufficient. A reservoir or a compensating charge can carry an extensive discrepancy.

**A sufficient physical bound on the remainder.** Start with an empty, neutral residual port. Confine the net residual charge $Q_{\rm rem}$ to a separate port of radius $r$ with no other charges out to $2r$. Bound its full positive field cost, including the longitudinal part, above the zero-charge vacuum by $W_{\rm rem}$, with offsets and binding priced separately. For a Maxwell port, Gauss and disjoint-cut Cauchy–Schwarz imply

$$
W_{\rm rem}\ \ge\ \frac{|Q_{\rm rem}|^2}{2}
\sum_{j=r}^{2r-1}\frac1{2d(2j+1)^{d-1}}
\ \gtrsim\ |Q_{\rm rem}|^2 r^{2-d}.
$$

For quantum states apply this to the mean field, whose classical energy is bounded by the vacuum-subtracted total quadratic field energy by displacing the means away. For an initially loaded port, apply the bound separately to both endpoint costs and use the triangle inequality for the charge change. A bound on their energy difference alone would not suffice. Thus $W_{\rm rem}=o(n)$ and $r^{d-2}=O(n)$ suffice for $B_Q=o(n)$, under the isolated-port assumption. For a neutral gap with $q=0$, the reference would require an extensive compensating flux, already costing order $n$ or more in that port. Under ordinary electric Gauss law the proposed conversion therefore **fails**. It does not make a photon electrically charged. A charge reservoir, larger disposal region, many separate residual ports, compensation inside the shell or an uncontrolled negative energy contribution can evade the test.

An important consistency check is to apply the same estimate to a proposed universal positive source $Q=\alpha E$. If the monopole cost is positive and bounded by a constant times the available energy, then $E\lesssim r^{d-2}/\alpha^2$ for an isolated source. In three dimensions this is a linear energy–radius restriction. It is not a horizon derivation. It cautions against packing arbitrarily many additive charged copies into one small carrier. General relativity does not grant a positive local Maxwell field-energy budget for its binding energy. Neither unrestricted exchange nor this budget follows from observer consistency.

## 6 · Reproduction and limits

Run **python3 check.py neutral_energy** with [neutral_energy.py](../simulations/neutral_energy.py). A six-loop displacement check compares trajectories under common end forces and retains gap 1.21875. The all-history result is the exact conjugation in §1. Direct diagonalization, an independent root equation and the forced-mode solution at $v=2,g'=.02$ give the following. Times are in inverse energy units.

| Strip length | Right amplitude magnitude | Probe duration | Detector trace distance |
|---:|---:|---:|---:|
| 4 | .0408509 | 7,817 | .36784 |
| 8 | .00253730 | 125,859 | .36781 |
| 12 | .000158574 | 2,013,846 | .36782 |
| 16 | .00000991087 | 32,221,546 | .36783 |

The script checks through length 28, an exactly hidden antisymmetric mode, a uniform-strip control and an irrational energy-ratio budget. These are deterministic checks, with analytic integration of the drive rather than time stepping. The derived timing law concerns a specific access model. Localized modes, charge superselection and oscillator tomography are known phenomena. See also [T24](charge-motion.md) and [T25](constraint-gain.md) on why the choice of generator matters. No claim of priority, gravity or a microscopic derivation of universality.
