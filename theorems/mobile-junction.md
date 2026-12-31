# T75 · A recoiling junction and its hidden charge

**P09d.12 under [A78](../assumptions/).** Conjecture to break. In one translation-invariant device with all three conversions open, a bounded real additive invariant must assign $aE_i$ to each carrier individually and $a(D+c\Delta)+r$ to the head. Counterexample below. The stronger positive part is a classification with one residual parameter. [T76](junction-clock.md) adds physical records. [T77](energy-current.md) asks whether a boost or a change in inertia follows.

## 1 · One Hamiltonian

Use unit spacing and $\hbar=1$. Put distinguishable hard-core species A, B, C on the same infinite line, and exactly one mobile head at $X$ with internal label $c=0,1$. Each has onsite energy $1+2t$ and nearest-neighbor hopping $-t$, with $t_A,t_B,t_C,u=(3/4,1,5/4,1/4)$ respectively. Write $E_i(k)=1+2t_i(1-\cos k)$ and $D(p)=1+2u(1-\cos p)$. The head costs an extra $c\Delta$. At its current site include all terms
$$
 V=g\sum_{X,i}|X,1\rangle\langle X,0|
 \otimes \sigma^-_{i,X}\sigma^+_{j,X}\sigma^+_{k,X}+\mathrm{h.c.}
$$
with $j,k$ the other species counted once per $i$. Use $g=1.65$ and $\Delta=1/4$ unless varied. The onsite transitions join disjoint basis pairs. The norm is $|g|$. Total energy includes $V$ even during the exchange. There is no setting register. A particle of type A has the same hopping operator whether incoming alone or outgoing with C. We **test** a common additive multiplier on those asymptotic excitations. An observer allowed to read the entire channel and redefine a particle's charge conditionally need not pass that test.

Particle number $N$ changes, but $N-c$ commutes with the full Hamiltonian. Work in $N-c=1$. For each incident species $i$ the exact block is a single with head 0, or one each of $j,k$ with head 1. Two identical daughters, when present in the larger sector, are free spectators outside these blocks. The three scattering blocks are invariant, with no particle truncation within them. The homogeneous model has discrete translations. The walls of the recorder in T76 break that symmetry.

## 2 · On-shell test and bound branches

At fixed total quasimomentum $P$ modulo $2\pi$, Fourier transform the coordinates relative to the head. The two free multipliers on normalized circles are
$$
 h_s(x)=E_i(x)+D(P-x),\qquad
 h_p(x,y)=E_j(x)+E_k(y)+D(P-x-y)+\Delta.
$$
The collision sends the constant function in each channel to $g$ times the constant in the other and vanishes on their orthogonal complements. Write $G_b(z)=\int(z-h_b)^{-1}$ and $\rho_b=-\mathrm{Im}\,G_b(E+i0)/\pi$. As in [T74 §2](band-junction.md), the perturbation is rank two **in each fiber**. Trace-class scattering gives complete wave operators on the absolutely continuous parts there. The stationary formula applies locally off the critical energies by smooth coarea charts on the compact tori. Take the direct integral. One does not apply a trace-class argument globally to an infinite line of junction positions.

In energy fibers the transition matrix between the constant vectors is
$$
 \frac{1}{1-g^2G_sG_p}
 \begin{pmatrix}g^2G_p & g\\g & g^2G_s\end{pmatrix}.
$$
The on-shell correction to the identity is $-2\pi i$ times this matrix inserted between the shell contact vectors of squared norms $\rho_s,\rho_p$. Both densities are positive on regular interior levels. The resolvents have negative imaginary part there and strict real sign outside their respective intervals. Hence no zero denominator on either open regular band, and the **diagonal** correction is nonzero across each entire band, even outside the overlap. Every accessible point of a shell participates in the constant vector. The orthogonal subspace has trivial scattering, but a conserved multiplier must also preserve the one-dimensional range of the correction. In particular its sum is constant almost everywhere on the **whole** shell, including disconnected pieces. Use both incident directions and arbitrary incoming pairs. Merely counting forward conversions would be insufficient.

The single relative band has two directions with equal weights. For **one** direction the conversion probability is
$$
 \mathcal P_i(P,E)=2\pi^2g^2\rho_s\rho_p/|1-g^2G_sG_p|^2 .
$$
The antisymmetric combination is dark. At $P=0$ the common lower pair threshold is $3+\Delta$ and the single upper edge is $2+4(t_i+u)$. All three have open overlap, also for $P$ near zero. For incident C at $E=5$, $\mathcal P$ changes from 0.32484009 to 0.28395336 as $\Delta$ goes from 0.25 to 1.4. Onset moves from 3.25 to 4.4. These are free asymptotic spectra with the timing probe off.

Outside the union of the free intervals, poles solve $g^2G_sG_p=1$. There is one below and one above for every $P$. Going from infinity toward an outer edge, both absolute resolvents increase strictly and at least one diverges. Near a smooth extremum the energy difference is at most quadratic in distance, so the integral diverges even in two relative dimensions. A gap between disjoint bands has opposite signs. The outer roots give normalizable states in relative coordinates by applying the two free resolvents to the contact vectors. There is no embedded eigenvector in these blocks. A nonzero constant source divided by $E-h$ fails to be square integrable near any point on the level set in dimensions one and two (even a Lipschitz estimate suffices). A zero source leaves no free eigenvector since these nonconstant analytic bands have null level sets.

For C at $P=0,\Delta=1/4$ the two energies are approximately 1.93812549 and 10.25014145. The upper pair edge is 10.25, using $1-\cos(x+y)\le(1/a+1/b)[a(1-\cos x)+b(1-\cos y)]$ with $a=t_A,b=t_B$ and $u<ab/(a+b)$ about $(\pi,\pi)$. On relative rings of length 32, 64, 128 the lowest energies are 1.93777117, 1.93812494, 1.93812549. The last state has pair weight 0.03436. These are **bound to the head**. A wave packet of the composite may move. A pure incoming scattering state cannot populate an exact bound eigenstate, and a stationary bound state cannot later decay under this Hamiltonian. A local preparation can have a persistent bound component. Data on scattering alone leave an independent function of $P$ on each outer branch undetermined. That extension need not be local or additive. This distinction matters for any claim about buried energy.

[recoil.py](../simulations/recoil.py) integrates out one momentum analytically and splits the remaining integral at the discriminant roots, with sine-squared substitution, quadrature target $2\times10^{-9}$ and a separate finite eigenvalue check. No certified numerical error bars. Take infinite volume before asymptotic time. Finite records do not have the continuum rigidity of this theorem.

## 3 · Classification, including one orientation

On freely separated particles test bounded measurable real multipliers $q_i(x)$ and $R_c(p)$, additive across the carriers and head, conserved as operators by scattering. Equal expectations on **every** input suffice. The clock and edge memories are absent for this classification. We omit operators mixing species or channels and charges defined only modulo a period.

**Triple shell.** For any orientation write $f=(q_j,q_k,R_1)$ and $\epsilon=(E_j,E_k,D+\Delta)$. The pair-to-pair argument gives, almost everywhere with respect to product Haar measure,
$$
 F=\sum_l f_l(x_l)=G\left(\sum_l\epsilon_l(x_l),\sum_l x_l\bmod 2\pi\right).
$$
Here $G$ can be the conditional expectation. Put $v_l=\epsilon_l'$. The smooth divergence-free vector field $V=(v_2-v_3,v_3-v_1,v_1-v_2)$ preserves both arguments. Its flow preserves Haar measure, so $V\cdot\nabla F=0$ distributionally, with no differentiability assumption on $G$. Average out coordinate 3. Periodicity kills both the mean velocity and the mean derivative of $f_3$. Hence
$$
 v_2(y) f_1'(x)=v_1(x) f_2'(y).
$$
Testing against $v_2$ gives $f_1'=a v_1$ since $\int v_2^2>0$. Substitution and cycling give $f_l=a\epsilon_l+b_l$. The recoil degree of freedom supplies a third independent variable **in one dimension**. Testing only one fixed value of $P$ would lose this proof.

**Two-body shell.** For a single orientation one still has to constrain $q_i,R_0$. At fixed $P$, the single dispersion is a constant minus $2|t+u e^{iP}|\cos(x-\theta)$, with $t=t_i$ and $\theta=\arg(t+u e^{iP})$. Elastic scattering makes $q_i(x)+R_0(P-x)$ even about $\theta$. For $n>0$, use Fourier coefficients $A=\widehat q_i(n), B=\widehat R_0(-n)$ in the expansion in $e^{inx}$. Reality of the centered coefficient gives the Laurent polynomial identity, $z=e^{iP}$,
$$
 (A+B z^{-n})(t+uz)^n=(\bar A+\bar B z^n)(t+u/z)^n.
$$
The top coefficient gives $A u^n=\bar B t^n$. For $n\ge2$ the next one gives $A t u^{n-1}=\bar B u t^{n-1}$, forcing zero since $t\ne u$. At $n=1$ the constant coefficient requires $t A+u B$ real, hence $A,B$ real and proportional to $(t,u)$. The two charges are affine in their energies with one slope. Equal hopping would allow arbitrary common functions of the exchanged momenta.

On any open conversion interval the two affine totals agree, so their slopes agree. With the same head in every experiment we obtain
$$
 q_i=aE_i+b_i,\quad R_c=a(D+c\Delta)+r+c d,\qquad b_i-b_j-b_k=d
$$
for each open orientation $i$. Conversely these conditions suffice. Testing only commutation with the two elastic blocks drops the cross equations. Do not equate unconnected slopes. Conditioning on return and renormalizing can bias the energy distribution even for a conserved charge.

| Tested open splits | Remaining offsets besides one constant $r$ per head |
|---|---|
| A | $b_A=b_B+b_C+d$ |
| A, B | $b_A=b_B,\ b_C=-d$ |
| A, B, C | $b_A=b_B=b_C=-d=b$ |

Thus $Q=aH_{\rm free}+r+b(N-c)$ asymptotically, and $aH+r+b(N-c)$ is an exact conserved extension. The last term is a **constant on this entire experimental sector**. This is a real ambiguity in assigning charge separately to head and particles, invisible even to a perfect total readout here. It is independent of the head constant on the full Hilbert space. Neither the sector nor its three incident species force a nonzero gain. With the clock attached its conserved branch label also permits arbitrary sector constants. Apply this argument separately within a branch with $\Delta$ replaced by the effective gap and the correct energy origin. Coherent comparison of sectors is additional data.

### Quantitative check on the triple step

Let $R=F-G$ for the conditional mean, $e_l=\epsilon_l-\langle\epsilon_l\rangle$, $\sigma_l=\|e_l\|_2$, $U_l=\|v_l\|_\infty$, and $a_2=\langle f_2,e_2\rangle/\sigma_2^2$. For $r_1=f_1-\langle f_1\rangle-a_2 e_1$,
$$
 \|r_1\|_2 \le (U_1+U_2+2U_3)\,\|R\|_2/\sigma_2 .
$$
Indeed take periodic zero-mean primitives $A_1'=r_1,A_2'=e_2$. Integration by parts in each variable gives $\langle R,V\cdot\nabla(A_1 A_2)\rangle=-\sigma_2^2\|r_1\|_2^2$. Use $\|A_i\|_2\le\|A_i'\|_2$ on the $2\pi$ circle and Cauchy–Schwarz. Approximation by smooth periodic functions justifies the test. Interchange 1 and 3 for $r_3$. For leg 2 interchange 1 and 2 and use optimality of its own fitted slope.

There is a cost for weak scattering. In the pair block write $S_{pp}=I+\tau|w\rangle\langle w|$ with normalized shell contact vector. Its commutator norm with $F$ is $|\tau|$ times the conditional standard deviation, by resolving $Fw$ parallel and orthogonal to $w$. For $\|F\|_\infty\le B$ and shell pushforward measure $\mu$,
$$
 \|R\|_2^2\le\eta^{-2}\int\|[S_{pp},F]\|^2\,d\mu+B^2\mu\{|\tau|<\eta\}
$$
for any $\eta>0$. The last measure tends to zero. This is a stability result for full triple data, without a uniform lower bound near thresholds. It gives no finite-sample estimate from single incident packets or stability of the entire two-body and conversion steps.

## 4 · Remove the ambiguity and keep the distance mark?

Change **one** vertex by adding a second route for A. Two alternatives give distinct physics.

* Let it split at $0\to0$. This adds $b_A-b_B-b_C=0$ and removes $b,d$. It spoils the parity record of [T76](junction-clock.md).
* Let it split at $1\to0$ **as well as** $0\to1$. This adds $b_A-b_B-b_C=-d$ and removes $b,d$ over the reals. It preserves $N-c$ modulo two, so it keeps the common parity record.

These are exact statements about reaction rows. Their determinants have magnitudes 4 and 8. In the first repair, if each original defect has magnitude at most $\eta$ and the new one at most $\epsilon$, then $|d|,|b_B|,|b_C|\le\eta+\epsilon$ and $|b_A|\le 2\eta+\epsilon$. Equality holds simultaneously at $(2\eta+\epsilon,\eta+\epsilon,\eta+\epsilon,-\eta-\epsilon)$. See [Lean](../formal-proofs/ObserverGravity/Junction.lean) and [integer and parity checks](../simulations/contact_marks.py).

**Microscopic theorem with restricted locality.** For either modified, clock-free Hamiltonian on the full many-body space consider a conserved operator of the form
$$
 Q=aH+\sum_i b_i N_i+\sum_X|X\rangle\langle X|\otimes L_X ,
$$
where $L_X$ may act arbitrarily on the head levels and the carriers within a fixed radius of $X$. The head hopping is independent of level. In the $X+1,X$ matrix element of $[H,Q]$, after subtracting $aH$, only $-u(L_X-L_{X+1})$ remains. Thus all $L_X$ coincide. Two well-separated neighborhoods are disjoint, leaving a head matrix times carrier identity. Its vacuum commutator with $\Delta c$ makes it diagonal for $\Delta\ne0$. Write it $r+d c$. Taking each local conversion matrix element gives precisely the rows above. Thus both repairs force $Q=aH+r$ in this class. This proof also applies on large periodic boxes. It leaves head-hopping corrections and decaying tails open.

**Limit.** Neither repair preserves the original $N-c=1$ block in general. The rank-two scattering proof cannot simply be reused. The first repair also defeats the simple clock stop on unchanged splits. With the opposite flip the norm of the contact remains $|g|$ for equal amplitudes. Since the free carriers cost at least one each, $\Pr(N\ge m)\le(\langle H\rangle-1+|g|)/m$ for positive gap without the clock. This uniform instantaneous tail estimate does not bound accumulated truncation error. A quantitative scattering and observer test of that repair remains open.

## Prior art and scope

[Spohn](https://arxiv.org/abs/math-ph/0605069) treats collisional invariants for pair collisions in dimension at least two. [Lukkarinen and Spohn](https://arxiv.org/abs/0704.1607) study a special one-dimensional phonon chain. [Fürst, Mendl and Spohn](https://arxiv.org/abs/1207.6926) give an important warning about extra kinetic invariants on a nearest-neighbor chain. [Nygaard, Piil and Mølmer](https://arxiv.org/abs/0802.3808) treat lattice two-channel scattering and bound dimers. [T74](band-junction.md) gives the scattering references. Candidate contribution here is the specific mobile three-body redistribution proof with its norm estimate and the distinction between real calibration and binary transport for the same reaction rows. No priority claim.
