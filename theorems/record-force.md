# T52 · Can the same records predict attraction and clock shifts?

**Gravity test under [A55](../assumptions/).** Hold probe excitations at separated contacts of the [T50](recoil-readout.md) medium. Its recoil amplitude fixes both a static interaction and a relative clock shift. Like kinetic charges attract at leading order. A bare transition can have the same frequency and zero response. In the original model binding energy fails a distant-source test. One additional response repairs the first missing term. [T52b](relative-beat.md) finds the next obstruction and an advantage for relative clocks.

## 1 · From a hopping to a held clock

Keep the source Hamiltonian of [T51](dressed-source.md) on a finite periodic lattice with one source per site, $J>0$ and gap $\Omega>0$. In units $\hbar=1$ write $P_i=(1-X_i)/2$,

$$
H_R=\Omega\sum_iP_i+J\sum_{\langle ij\rangle}(1-\mathrm{SWAP}_{ij}).
$$

Each test dimer has one excitation on two modes and hopping operator $K_i$ with eigenvalues $\pm h_i$. Retain **one endpoint contact** and isolate it from the rest of the free probe network. The Hamiltonian is

$$
H=H_R+\sum_i [M_i I+K_i(a I-bZ_i+dP_i)] .
$$

Rest costs of the uniformly occupied source are also understood. Choose $M_i>(a+|b|+|d|)h_i$, giving positive total probe cost in every sector. The dimer eigenvalues $k_i$ are conserved. Their sign is an internal bonding state, not the sign of the total energy. Pinning and preparing these sectors, including their interaction with the source, are resources. Kinetic energy of motion of the dimer centers is absent.

For the original uniform attenuation $f$, $d=0$, $a=(1+f)/2$, $b=(1-f)/2$. This is the same controlled transfer at the contact as in T50. The T50 statistics on the unmodified apparatus predict $b^2=m$ and $a=(1+\ell-2m)/2$ if its variance vanishes. The later $d$ term changes the Hamiltonian. It kills the ready source, preserving the initial contact column, but it can change the response on other source states. In particular it mixes the parked and active states.

## 2 · Mediated energy

Subtract the constant rest terms. Let $E(k)$ denote the lowest energy of the source at fixed signs and strengths, $\Delta$ the positive graph Laplacian, and $G=(\Omega I+J\Delta)^{-1}$. For small $k$,

$$
E(k)=a\sum_i k_i-b^2 k^T Gk+db^2\sum_i k_i(Gk)_i^2+O(\|k\|^4).
$$

**Derivation.** Remove the scalar term exactly. The unperturbed unique ground state is all $+X$. Only $-b Z_i$ creates one defect there. A single $-X$ defect moves with Hamiltonian $\Omega I+J\Delta$, since a SWAP exchanges its position with a neighbor. The resolvent on that sector is $G$. The second-order ground energy is the negative quadratic form displayed above. At third order the first and last insertions must flip. A middle flip returns to zero defects or produces two, neither allowed between the two one-defect vectors. The diagonal insertion $dP_i$ gives the displayed cubic. Equivalently expand the Schur complement about the isolated vacuum. All remainders here are at fixed volume and positive gap.

For two probes of charges $s,t$ at $x,y$ the part remaining after subtracting the two isolated energies begins with

$$
U_{xy}=-2 b^2 s t G_{xy}.
$$

The heat kernel representation $G=\int_0^\infty e^{-\Omega u}e^{-Ju\Delta}du$ gives strict positivity on connected graphs. The sign can reverse at equal positive rest costs. At positive gap, path expansion of the cubic lattice resolvent gives the upper bound $\Omega^{-1}[6J/(\Omega+6J)]^{d_{\rm hop}}$. This is a screened attraction for like charges. It is a static energy calculation. Free fall and acceleration of unpinned probes have not been computed.

**Order of limits.** Take the weak-source derivatives first. Then the bulk limit at fixed gap, then $\Omega\downarrow0$ in three dimensions, then large separation $r$ in lattice units. The Fourier symbol is $\Omega+4J\sum_i\sin^2(p_i/2)$, so the limiting Green function has leading term $1/(4\pi Jr)$. See [Michta and Slade](https://arxiv.org/abs/2101.04717). Consequently the leading energy is proportional to $-1/r$ for equal-sign probes. The dimension, lattice, exchange term and gap limit are inputs. Setting the gap to zero in a finite box makes the vacuum degenerate. Neither a finite-strength limit nor a relativistic mediator follows. In fact the one-defect dispersion at zero gap starts quadratically.

## 3 · What a clock reads

Use an equal superposition of the two signs $\pm h$ at $y$, with a static charge $s$ at $x$. Supply the corresponding dressed source ground state on each branch. During time-independent evolution their relative phase advances at the difference of the two branch energies. Its contrast is the absolute overlap of the two source states if the source is discarded. Comparing with a spectator transition of gap $2ah$ gives

$$
\frac{E(s,h)-E(s,-h)}{2ah}
=1-\frac{2m}{a}sG_{xy}+O((|s|+|h|)^2).
$$

The first-order fractional change is independent of the clock's hopping strength, at fixed $a,b$. A different transition made from an uncoupled internal gap of exactly the same size keeps ratio one. Thus even a successful comparison across many kinetic clocks fails to imply universal redshift. Phase preparation, contrast and local detection are distinct requirements. T52b makes a comparison between two coupled clocks.

More generally let a field perturb stationary levels by diagonal shifts $q_i$. Identical fractional frequency shift $\gamma$ on a connected set of allowed transitions forces $q_i=\gamma E_i+C$ by telescoping along any path. Thus the four-level interaction contrast $q_{11}-q_{10}-q_{01}+q_{00}$ must equal $\gamma$ times the corresponding binding energy. The additive constant, disconnected sectors and off-diagonal matrix elements remain unconstrained. This derives a necessary test from a **postulated** clock universality, which the bare clock already violates.

## 4 · Does the binding energy itself source the response?

Within the kinetic sector use the isolated **linear** energies $a k_i$. The inferred pair gain in energy units is $\gamma=2b^2/a^2$ in $U_{ij}=-\gamma (a k_i)(a k_j)G_{ij}$. Place a third test at $z$ very far from the fixed pair $x,y$ in the limit of §2. Write $G_R\sim G_{xz}\sim G_{yz}$.

If the same gain acts on the induced pair energy, the coefficient of $k_x k_y k_z$ at leading distance must be $4b^4G_{xy}G_R/a$. The computed coefficient is

$$
2db^2(G_{xy}G_{xz}+G_{xy}G_{yz}+G_{xz}G_{yz})
\sim 4db^2 G_{xy}G_R
$$

for nonzero $d$. At $d=0$ the exact source energy after removing the linear term is even under simultaneous sign reversal, by conjugating with $\prod_i X_i$. Its odd mixed coefficient vanishes. The original mechanism therefore misses binding at the first possible order.

**Change one coupling.** Give a contact a different price when its local source is excited, the $dP_i$ term. At $a>0,b\ne0$ the distant test now fixes exactly

$$
\boxed{d=b^2/a.}
$$

For $f=1/2$ this is $1/12$. This value is selected by imposing the binding test. It does not emerge from energy conservation. The three-propagator products above are compared only to leading order at large distance. At finite separation the term with two distant factors also matters. [The next test](relative-beat.md) excludes extending this repair to a universal energy law even in the restricted kinetic sector.

## 5 · Verification and scope

Run **python check.py record_force**. [Script](../simulations/record_force.py). Complete diagonalization on all 64 source states of a six-site ring. At $\Omega=1,J=1/2,f=1/2,d=0$, $s=h=0.2$ the three binding energies at distances 1, 2, 3 are $-0.00077523,-0.00022155,-0.00011077$. The adjacent clock ratio is 0.99483084 with contrast 0.99807260. Other runs include the T51 gap and a disabled coupling. Two-step extrapolations at steps 0.02 and 0.01 reproduce the energy and clock coefficients to absolute $3\cdot10^{-9}$. Three-contact signed differences at 0.04 and 0.02 verify the cubic coefficient at $d=0,1/12,1/6$ to $10^{-9}$. The ring checks algebra, not the 3D limit.

For $J=1$ the infinite cubic axis heat kernel is $e^{-6u}I_r(2u)I_0(2u)^2$. Numerical integration gives $4\pi r G$ at $r=80$ of 1.00003908 in the zero-gap limit and 0.00033670 at gap 0.01. Quadrature error estimates below $2\cdot10^{-12}$ for $G$ are numerical. The positive-gap omitted tail is bounded by $e^{-60}/\Omega$. [Lean](../formal-proofs/ObserverGravity/ClockCharge.lean) verifies the connected comparison, interaction contrast, sign cancellation and scalar matching on cleared integers. No spectral perturbation or limit is formalized.

Related precedents include [induced forces in condensates](https://arxiv.org/abs/2303.01916), [short-range analogue gravity](https://arxiv.org/abs/0807.4910), [composition-dependent scalar charges](https://arxiv.org/abs/1007.2790) and [binding in Nordström gravity](https://arxiv.org/abs/1104.4608). An inverse-distance susceptibility or a binding test alone cannot identify Einstein gravity. The particular combined diagnostic here is a candidate for independent replication.
