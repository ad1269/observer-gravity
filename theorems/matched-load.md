# T63 · Equal energy and identical mean fields still permit a quantum record

**P09d.9 under [A66](../assumptions/).** On five sites the two branches of a qubit source can have exactly the same ground energy, integrated charge and mean field at **every** site. A detector acting only on the two unloaded endpoints can still distinguish them. The difference of its click probabilities is $t^2/20+O(t^3)$ for small positive load strength $t$. This excludes perfect instantaneous conversion by a unitary confined to the source region. The local transition amplitude remains close to one. A constant branch coupling can prepare the full other state to arbitrary accuracy at fixed volume given sufficient time.

## 1 · A translation control

Use [T62](removal-sum.md) with $u=\kappa=\hbar=1$ in fixed lattice and energy units, open path $-2,\ldots,2$, one boundary link at each end and a shared qubit. With $a_i=c_i-1$, the Hamiltonian and flux are

$$
H=a^\dagger L a+\sum_{i=-1}^1 c_i^\dagger c_i h_i,\qquad
\Phi=-\operatorname{Re}\langle a_{-2}+a_2\rangle .
$$

Here $L$ has diagonal two and adjacent entries $-1$. Start with the T62 projectors $Z=|0\rangle\langle0|$, $X=|+\rangle\langle+|$ on $-1,0$ and translate them one site to $0,1$. Reflection and a Hadamard on the spin intertwine these Hamiltonians, preserving energy and integrated flux exactly for corresponding ground vectors. The endpoint means can exchange places. An exterior signal could therefore be a simple difference of profiles. The next pair eliminates this explanation.

## 2 · Match all five means

Let $G=L^{-1}$. For $i=-1,0,1$ set

$$
h_i=t\begin{pmatrix}p_i&d_i\\d_i&p_i+1\end{pmatrix},
\quad
p_A=(1,1,1),\quad d_A=(1,-1,0),\qquad
p_B=(p_{-1},p_0,p_1),\quad d_B=r(1,0,-1).
$$

Extend source vectors by zero. Both triples are noncommuting, strictly positive on their support for $t>0$ near the choices below, and spatially inequivalent. Their spin sums at unit coupling have lower line $|0\rangle$ and gap 3. Write $q_i=-\langle a_i\rangle$ and $D=\Phi-E$. The real ground branch for small positive $t$ has

$$
q=t Gp+O(t^2),\qquad D=3t^3\|Gd\|^2+O(t^4).
$$

The linear term follows from $(Lq)_i=\langle h_i c_i\rangle$. The cubic term is [T62 §2](removal-sum.md) with the first-order upper-spin vector at site $j$ equal to $-(Gd)_j|1\rangle$. The fixed-volume analytic perturbation argument there also applies jointly in $t,p_B,r$ near the stated base point. The vacuum cluster is isolated at zero coupling. Dividing its effective matrix by $t$ gives a simple lower spin eigenvalue there. This continues the selected branch analytically through zero even though the ground label need not persist at negative $t$.

Use the three inner entries of $(q_B-q_A)/t$ and $(D_B-D_A)/t^3$ as four equations. These extend analytically to zero. There,

$$
Gd_A=(1,2,-3,-2,-1)^T/6,\qquad
Gd_B=r(1,2,0,-2,-1)^T/3 .
$$

The common zero is $p_B=p_A$, $r_0=\sqrt{19/40}$. The Jacobian is block diagonal with positive definite inner principal block of $G$ and scalar $6r_0(10/9)>0$. The implicit function theorem gives exact matching functions $p_B(t),r(t)$ for all sufficiently small positive $t$. At each unloaded endpoint $2q_{\rm end}=q_{\rm neighbor}$, so all means agree. Equal means give equal flux. Equal $D$ now gives equal energy. These functions tune the sources and do not prove any dynamical selection law.

## 3 · A surviving exterior bit and the optimal local amplitude

Mix the endpoints passively and count quanta in the difference mode $b=(c_{-2}-c_2)/\sqrt2$. This cancels the free background. The click is nonzero occupation. Both incoming preparations have the same coherent mean in this mode, of order $t^2$. The first-order field correction to the displaced vacuum with spin $|0\rangle$ is

$$
-t\sum_j a_j^\dagger|\Omega\rangle
\left((Gp_A)_j|0\rangle+(Gd)_j|1\rangle\right)
$$

up to a vacuum spin correction. Use $d_A$ or $d_B(r_0)$ here. The symmetric $Gp_A$ gives no difference-mode excitation. The upper spin gives click probabilities

$$
P_A=t^2/18+O(t^3),\quad
P_B=19t^2/180+O(t^3).
$$

This effect only requires relative alignment of the two input ports. It observes a fluctuation even after matching the classical fields.

Let exterior mean the two endpoint **oscillators**. The interior includes all three other oscillators and the spin. For pure ground vectors the supremum transition amplitude over interior contractions is the unsquared [Uhlmann fidelity](https://doi.org/10.1016/0034-4877(76)90060-4) $F=\|\sqrt{\rho_A}\sqrt{\rho_B}\|_1$ of the two exterior states. This follows by writing the real amplitude matrices with exterior rows as $A,B$. Trace norm duality gives $\|A^T B\|_1$ and polar decomposition gives the fidelity expression. The click already yields

$$
F\le \sqrt{P_A P_B}+\sqrt{(1-P_A)(1-P_B)}
=1-\tfrac12(1/\sqrt{18}-\sqrt{19/180})^2t^2+O(t^3).
$$

In fact the displayed loss coefficient is sharp. Choose real normalized branches with identical zeroth vector. An interior unitary differing from identity by $O(t)$ can align their first-order corrections in the sector with exterior vacuum. Explicitly send the zeroth interior vector to the difference of these corrections by a skew generator, using that both corrections are perpendicular to it, then exponentiate $t$ times the generator. In the one-exterior-quantum sector the lower-spin component is already common. The upper-spin components both point in the difference mode with the same sign. Their first-order norm difference is $|1/\sqrt{18}-\sqrt{19/180}|$. The squared norm distance after alignment gives the matching lower bound on the overlap through order two. This argument uses unrestricted interior unitaries without energy constraints.

## 4 · A finite controller and the role of time

Supply two orthogonal source labels selecting these Hamiltonians on the same Hilbert space. The mixer has no direct field term,

$$
H_{\epsilon}=
\begin{pmatrix}
H_A&\epsilon I\\
\epsilon I&H_B
\end{pmatrix}.
$$

Start with the first label and its prepared full ground vector. At any fixed sufficiently small $t>0$ the two unperturbed ground levels are degenerate and separated from higher levels by a gap $\delta>0$. Their bare ground-vector overlap $s=|\langle\Psi_A,\Psi_B\rangle|=1-O(t^2)$ is nonzero. The bounded mixer changes the doublet projection by $O(\epsilon/\delta)$ by resolvent expansion. Within the doublet the leading off-diagonal term has magnitude $\epsilon s$ and the remainder is $O(\epsilon^2/\delta)$ by eliminating the complement. At time $\pi/(2\epsilon s)$ the norm error in preparing the full second ground state up to phase is $O(\epsilon/(\delta s))$. This tends to zero at fixed volume. The field evolves during the protocol, so the instantaneous ceiling $F^2$ does not limit this probability.

The total Hamiltonian is time independent and conserves its own energy. The initial state has mean $E$ and energy uncertainty $|\epsilon|$. The preparation of the initial dressed state, the coherent boundary, the choice of couplings and the final readout time are supplied. Neither a uniform time bound in growing boxes nor a fully internal readout clock is established.

## 5 · Numerical checks

Run **python3 check.py matched_load** with [matched_load.py](../simulations/matched_load.py). Use total displaced boson cutoff 8, 10 and 12, seed 63 for the eigensolver and propagation norm estimator. The energy eigenpair residuals are below $10^{-10}$ in the truncated spaces. The nonlinear fit uses the four scaled equations in §2, rechecked with an independent starting vector. At $t=.1$ and cutoff 12 the fitted $p_B$ is approximately $(.91850539,1.04362464,1.02199627)$ and $r=.69296953$. The energy, flux and five means agree to $10^{-10}$. The analytic existence argument does not certify that .1 lies in its neighborhood.

| Comparison | $E$ | $\Phi$ | Bare overlap | Interior amplitude $F$ | Exterior trace distance |
|---|---:|---:|---:|---:|---:|
| Translated projectors | .181561 | .188982 | .983216 | .99900038 | .04223925 |
| Matched profiles | .223692 | .224015 | .998675 | .99998495 | .00025827 |

The script computes the norm of the interior transition matrix and the exterior fidelity independently. They agree within $10^{-9}$. The tabulated quantities change by less than $2\cdot10^{-8}$ between cutoffs 10 and 12. Matched click probabilities are .000181753 and .000349364. At cutoff 6 and $t=.01,.005,.0025,.00125$, their difference divided by $t^2$ rises from .04180 to .04878 towards the predicted .05. For $\epsilon=.025$, time 62.91522, the full-state preparation probability is .99997502, compared with instantaneous ceiling .99996989. Cutoffs 8 and 10 give probabilities agreeing within $10^{-8}$. These are convergence checks, not certified infinite-oscillator errors.

## 6 · Third order and spatial dimension

The same cubic mechanism for the two T62 projectors works on a chain. It is the third derivative in a **single coupling**, divided by $3!$, that gives the coefficient. Its size does depend on dimension. On a cubic torus with coherent pinning $m^2$ at every site replace $L$ by $\Delta+m^2$. At unit drive, take the cubic coefficient first, then infinite volume at fixed $m>0$. For adjacent projectors the coefficient is

$$
\frac{\sqrt2}{8\kappa^2}\|(\Delta+m^2)^{-1}(\delta_0-\delta_{e_1})\|^2
=\frac{\sqrt2}{8\kappa^2 d}\int_{[-\pi,\pi]^d}
\frac{\lambda(k)}{(\lambda(k)+m^2)^2}\frac{d^d k}{(2\pi)^d},
\qquad \lambda(k)=\sum_j(2-2\cos k_j).
$$

The equality averages the squared first-difference symbol over equivalent axes. As $m\downarrow0$, the integral diverges as $1/m$ in one dimension and logarithmically in two. It approaches the diagonal massless Green value in every $d>2$, by $\lambda(k)\asymp |k|^2$ near zero. Three is the first convergent integer dimension for this coefficient. Higher dimensions pass too. This does not select the spatial dimension or control the full perturbation series uniformly.

**Scope and context.** Exterior information in perturbative gravity has been studied via [gravitational splitting](https://arxiv.org/abs/1805.11095). [Stress fluctuations](https://arxiv.org/abs/gr-qc/0010019) already motivate looking beyond expectation values. This is a finite oscillator construction with a tensor factorization and supplied contacts. It does not test the gauge constraints of those theories. The analytic matching and the click coefficient are fixed-graph results. See [T64](regular-charge.md) for the separate long-distance question. No priority or Lean verification is claimed.
