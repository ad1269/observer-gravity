# T57 · Can a finite clock actually reach both dressed alternatives?

**R1d/R3d under [A60](../assumptions/).** In [T53](harmonic-binding.md) the condition on interference was imposed on already prepared states. Here a finite controller flips only local labels. For a specified tolerance, a nontrivial, energy-neutral dressed contact can be prepared from the empty medium in time bounded as the gap closes **iff** $ad=b^2$, within the class below. A three-position autonomous clock turns a relative phase into a bit and returns the medium to its starting state to arbitrary accuracy. The key restriction is a coupled energy reserve. An isolated compensating battery breaks the selection inference.

## 1 · Quantifiers and costs

Use T53 with $a,J>0$, $b\ne0$, fixed real $d$, lattice spacing one and $\hbar=1$. Work on finite cubic tori, take the bulk limit at each $\Omega>0$, then $\Omega\downarrow0$. A fixed finite set of neighboring sites carries bounded, weak, signed contact changes $k$. Require $S_k=L+dK\ge cL$ with $c>0$ independent of gap. This holds for small signed loads because $|u_i|^2\le G_{ii}u^*Lu$ and the bulk diagonal of $G=L^{-1}$ stays bounded in three dimensions. Signed changes describe release from a charged reserve as well as loading. Add a common rest energy to each contact so the finite menu of bare levels is nonnegative.

A finite controller selects a contact pattern in each orthogonal label $j$. The free block is $H(k_j)$ including both the linear force and the frequency shift. Allow bounded bare label energies and time-independent label-only hopping $V$, supported on the same fixed neighborhood. The number of labels, hopping norm, bare terms and initial energy above the block minima are bounded independently of gap. No label hop touches the oscillators directly. One may encode the labels by a single excitation in a finite set of modes. This conserves that excitation. The contact coefficients are calibrated conditional interactions, not a separately conserved particle count.

The selection test requires a branch with $E(k)=0$ relative to vacuum, **before** any independent label offset, and $k$ tending to a nonzero finite pattern. The initial medium is empty. Success requires an amplitude bounded below for the specified label **and its dressed ground state** at a bounded time. A clock-only click does not qualify. A weak-coupling family can choose its duration for a desired accuracy, uniformly at small gap. Cost of implementing the calibrated contacts and identifying the branch is assumed. No claim is made that all observers need this operation.

## 2 · A finite-speed obstruction in mode space

Take the initial cloud $\alpha_A=bh_A$ (zero for vacuum), target $\alpha_B=bh_B$ and assume distinct limiting $Q_A,Q_B$. Let $F$ project on the cube $|p_i|\le\sqrt{\Omega/(3J)}$. Its normalized momentum volume $\rho$ is of order $\Omega^{3/2}$. Throughout it the free symbol lies in $[\Omega,2\Omega]$. Fixed support makes the difference of the two Fourier sources uniformly bounded away from zero on this cube, hence

$$
D=\|F(\alpha_B-\alpha_A)\|\ge c_1\Omega^{-1/4}.
$$

On the evolving state $\Psi(t)$ the norm of each local annihilator is bounded uniformly. Indeed, after subtracting each block minimum the positive energy is $(c-\alpha_j)^\dagger S_j(c-\alpha_j)$ in block $j$ (here $c$ also denotes the column of annihilators). Its total expectation is bounded by conservation and bounded label terms. The same diagonal Green bound as in §1 controls each shifted annihilator. The local $\alpha_j$ are bounded as well.

The Heisenberg equation for the column $c(t)-\alpha_A$ has homogeneous part $L$ and a forcing supported on the contacts, consisting of $L\alpha_A=b q_A$ and the evolved $dKc-bk$. Each entry applied to the initial vector has bounded norm. Projecting a single-site vector onto $F$ costs $\sqrt\rho$ in norm. Since the shifted annihilators kill the initial cloud, integrating the equation gives

$$
\|F(c-\alpha_A)\Psi(t)\|\le B\Omega^{3/4}t.
$$

Choose the normalized mode along the projected displacement. Its creation operator on the target coherent state differs from multiplication by the conjugate target amplitude by a unit vector. Cauchy–Schwarz therefore bounds the absolute target overlap $f$ by

$$
D f\le B\Omega^{3/4}t+1.
$$

Nonvanishing success requires at least order $1/\Omega$ time. This applies with an independent compensating battery too. The bound concerns preparing a global dressed branch, not a light cone or an arbitrary local observable.

For $A$ empty and $E_B=0$, T53 gives $-a Q_B=(ad-b^2)k_B^T S_B^{-1}k_B$. The last quadratic form stays positive for a nonvanishing pattern since $\|S_B\|$ is bounded. Thus bounded-time success forces $ad=b^2$. This requirement has genuine content even away from tuning. A small positive load can be balanced to zero energy by varying a second signed contact, since $\partial_i E(0)=a$. Such balancing generally leaves an infrared charge.

## 3 · A resonant pair with its own energy reserve

Conversely, take $ad=b^2$ and prescribe $q$ with zero sum. Put $h=Gq$, $k_i=q_i/(1-dh_i)$. The exact dressed energy vanishes. On three adjacent sites in a line take

$$
q_0=(s,0,-s),\qquad q_1=(s/2,s/2,-s)
$$

for small fixed positive $s$. The negative contact pays for the positive ones including the change in binding. Its bare setting can differ between arms. These are distinct redistributions. At quadratic order their binding forms differ since the first pattern is a dipole over two links and the second is the mean of that dipole and the last single-link dipole. In the infinite cubic lattice the two-link dipole has strictly larger Green norm than a one-link dipole. The positive heat kernel integrated in time decreases strictly along a coordinate axis (equivalently, the one-dimensional kernel differences satisfy a positivity-preserving heat equation on the half-line with initial difference at zero). Strict convexity gives the claim. A simpler two-site exchange $q_0=(s,-s)=-q_1$ tests identical binding.

Both arms are resonant with the vacuum by their contact energies alone. A different version starts with a preloaded positive reference $A$ and compares $A$ with another dressed branch of the same $E$. It has a common nonzero $Q$ at tuning. In that case the initial cloud can require diverging occupation. The following construction works for either version with equal $Q$ at every gap.

## 4 · Readout dynamics

Use clock $m=0,1,2$, bit $z=0,1$ and a locked three-level battery at $2-m$. Clock and battery jointly cost $2\epsilon$ at spacing $\epsilon>0$. Only simultaneous opposite shifts occur. On cuts 0 and 2 use reference cloud $A$ in both bit sectors. On cut 1 use the two alternatives $B_z$. All six dressed block minima coincide. In a separate cold positive-load control an extra two-level battery lends energy $E>0$ to cut 1 and takes it back, with empty endpoints. Its gap is the full dressed shift.

Let $P$ project on the six labeled coherent minima, $w_z=\exp(-\|\alpha_{B_z}-\alpha_A\|^2/2)$ and $W=\mathrm{diag}(w_z)$. With Hadamard $U$ and phase $Z_\theta=\mathrm{diag}(1,e^{i\theta})$, use the two **bare** forward couplings

$$
V_{10}=g W^{-1} Z_\theta U,\qquad V_{21}=g U W^{-1}
$$

and their adjoints, tensored with the medium identity. Their combined norm is $v=\sqrt{2}g/\min w_z$. One may add $v I$ so the hopping contribution is nonnegative. The ready interaction mean including this offset is $v$. The phase is encoded in the static coupler, or selected by a degenerate program register. The gains require calibrated overlaps. The reader tests access to the two dressed arms, **not** an independent determination of unknown overlap.

On projection, the overlaps cancel the gain factors. The resulting chain with unitary links has ideal completion time $T=\pi/(\sqrt2 g)$. Starting at $00$, the middle cut at $T/2$ has weight $1/2$ with normalized arm vector $Z_\theta U|0\rangle$ in the labeled dressed basis. At $T$ the reference cloud returns and the probabilities of $20,21$ are $\cos^2(\theta/2),\sin^2(\theta/2)$. The clock can be checked with the bit. This is a reversible completion window. It still assumes an evolution parameter and readiness, with no perpetual storage or reset.

## 5 · Why the projected answer survives in the full model

Subtract the common energy, write $H=H_0+V$, $R=I-P$, $A_*=PVP$ on the code and $Y=(H_0+g)^{-1}RVP$. Direct multiplication gives

$$
H(P-Y)-(P-Y)A_*=gY-VY+YA_*.
$$

Duhamel's formula bounds the norm error of the code evolution by $[2+t(g+2v)]\|Y\|$. For fixed gap $\|Y\|\le v/(c\Omega)$ suffices. In the cold positive-load control $w_z$ can vanish as the gap closes, so this estimate gives no uniform speed.

For the equal-charge versions all $w_z$ stay bounded away from zero because the Fourier source difference is $O(|p|)$ and $\int d^3p/|p|^2$ is finite in the infrared. A bare hop into block $j$ puts a coherent displacement $u=\alpha_i-\alpha_j$ above that block's vacuum. In its normal modes, each nonempty occupation vector $n$ obeys

$$
\frac{1}{(g+\sum n_l\omega_l)^2}\le\frac1g\sum_l\frac{n_l}{g+\omega_l}.
$$

Taking Poisson means and removing the vacuum bounds the squared resolvent norm on this vector by $g^{-1}u^*(S_j+gI)^{-1}u$. By $S_j\ge cL$ and the dipole numerator, the latter quadratic form without $g^{-1}$ is bounded by a constant times

$$
1+\int_0^1\frac{p^4\,dp}{(\Omega+p^2)^2(g+p^2)}=O(g^{-1/2}).
$$

Take the volume limit first. The finite number of hop amplitudes are $O(g)$, giving $\|Y\|=O(g^{1/4})$. Thus a fixed target error admits a time bounded independently of the gap. A compact displacement difference improves the norm estimate to $O(g^{1/2})$ by the integrability of $1/|p|^2$. No spectral gap was assumed uniform. Compare [adiabatic transitions for moving classical sources](https://arxiv.org/abs/1204.0344) for related infrared issues in a different dynamical model.

## 6 · Finite local occupation and controls

Let $N$ count total quanta, $M$ be a ceiling per site and $\Pi$ the product cutoff. For a vacuum start set $F(t)=\langle(N+1)^4\rangle$, $f_*=|b|\max_j\|k_j\|$. Only the linear force changes number. Its raising block has norm at most $f_*\sqrt{n+1}$. The difference of consecutive fourth powers is at most $15(n+1)^3$, so summing adjacent-sector products gives $|F'|\le30f_*F^{7/8}$. Consequently $F(t)^{1/8}\le1+15 f_* t/4$. One can first impose a total number cutoff and pass to the limit.

For a volume-independent constant $C$ the shifted Hamiltonian satisfies $\|H\xi\|\le C\|(N+1)\xi\|$ by bounded one-particle matrices and finite forces. The discarded space has $N>M$. Comparing the projected solution with evolution by $\Pi H\Pi$ gives norm error at most

$$
(1+Ct)(1+15 f_* t/4)^4/(M+2)
$$

including the lost tail. For fixed tolerance choose $g$ first then $M$. The neutral target clouds also have bounded Poisson means. This is a loose existence estimate. It does not make the whole infinite medium finite. The lower bound of §2 refers to the untruncated model, or approximations independently controlled through the relevant times.

**Checks.** [Python](../simulations/local_reader.py), **python check.py local_reader**. Exact matrix construction and numerical diagonalization for a two-site link, $\Omega=.55$, $J=.25$, $a=.75$, $b=.5$, $d=1/3$. At ceiling 9, $g=.003$, the unconditional probability for the correct final bit at phases 0 and $\pi$ exceeds .99999 for neutral exchange, positive exchange and preloaded positive redistribution. It exceeds .9999 for cold positive redistribution. The phase $\pi/2$ tests both outputs within .002 of one half. The neutral two-site run uses opposite effective dipoles of strength .5. Separate bulk quadratures check the dipole resolvent scaling and the charged low-mode norm. The three-site redistribution and infrared estimates are analytic.

**Boundary.** The existence criterion assumes that net energy is balanced through the contacts, with identical other costs. A bypass level can instead pay for a neutral pattern at any $d$ by canceling the residual $E$. The same clock then works without selecting $d$. Conversely it can pay for nonzero charge without making the dressed state quickly accessible. This leaves open why all physical batteries should participate. The next test should replace the programmed signed contact strengths by actual mobile energy carriers and ask whether balancing survives changes in the hardware.
