# T33 · A clock that transfers reference slots

**P09d.2, microscopic construction.** Can a clock move its own spatial reference so that exchanging two clock operations looks like a displacement? Count only relative records. In this model the reference current can have the right normalization. A second reading of a **single relative count** rules out exact closure at nonzero recoil on rings of at least four sites, even after removing common translations. [T34](material-reference.md) changes the reference and tests local relabelings.

**Falsifiable hypothesis.** In [A33 and A35](../assumptions/), try positive slot prices and gaps, possibly dependent on resolution, such that the reference current gain tends to one and the mixed error is $o(K)$ on all prepared records of [T31](slot-reference.md) extended to spin-polarized probes. Test a uniform clock against a varying displacement as well as the other order of profiles. A nonzero change in an invariant reading counts as failure. Test cyclic translations separately from shifts of the slot allocation. They are different operations.

## 1 · Give the clock actual transport

Keep T31's encoding and contact. Set $\hbar=1$, use T31's bare velocity as unit, and write $\mathcal B(A,B)=i[A,B]$. On $J$ open cells with only internal links, let $e=(j,j+1)$, $\delta f_e=f_{j+1}-f_j$, $y_e=\bar f_e=(f_j+f_{j+1})/2$. With zero exterior $X$,

$$
N_j=n+X_{j-1}-X_j,\quad C_j=N_j/n,\qquad
H_m=m\sigma_z+\sigma_x C^{-1/2}S C^{-1/2}.
$$

Here $S_{j,j+1}=1/(2ia)$ with Hermitian conjugate reverse entry. Use a programmable local charge $\mu$ per active slot and the splitting $\Delta$ between symmetric and antisymmetric superpositions of the two allocations. This is ordinary coherent tunneling in the $X$ basis, including T31's bright-state remapping. Split each tunnel energy equally between its two owners. A uniform run is time independent. Profiles are programmable controls.

$$
R[f]=\mu\sum_j f_j N_j+\frac{\Delta}{2}\sum_e y_e(1-Z_e),\qquad
Q[f]=\tfrac12\{f,H_m\}+R[f].
$$

In the uniform drift the first term is the constant $\mu nJ$. Profiling individual owners makes it $\mu n\sum f+\mu\sum\delta f X$. Thus the allocation of local energy is independently testable and **cannot be inferred from the uniform Hamiltonian**. Taking the same constant per cell regardless of active count gives exactly the same drift and zero reference current from this mechanism. This is related to the energy partition ambiguity in [Kapustin and Spodyneiko, Appendix C](https://arxiv.org/abs/2105.01626).

Keep the flux calibration
$D[v]=d[v]+b\sum v_eY_e$, $b=n/(2a)$, $d[v]_{j,j+1}=v_e/(2ia)$.
For a cell command take its edge average. On the ready state $\Omega=|0_z\rangle^{\otimes(J-1)}$ the response of $X_e$ is $2bv_e$. Also $\mathcal B(Q[1],X_e)=\Delta Y_e$ exactly. The new clock can change a slot. For the isolated link algebra $X,Z$ have only scalar joint commutant. No claim of controllability of the coupled chain follows.

## 2 · Two clock rates

With $W_e=(f_jg_{j+1}-g_jf_{j+1})/a$, direct Pauli multiplication gives

$$
\mathcal B(R[f],R[g])=\mu\Delta a\sum_e W_eY_e
=c_R^2 D_R[W],\qquad c_R^2=\frac{2a^2\mu\Delta}{n}.
$$

This coefficient has units of velocity squared. Compare the independent parameters before setting it to one. Equal gain is a tuning. In the coupled problem the price commutes with the matter clock. The two gap–hopping terms are odd in spin ($\sigma_x$) and have zero ready-to-ready block. Thus a spin-up input measures the stated allocation response exactly, even with the contact. This equality of responses does not identify the full outgoing vector.

For the matter block the mass terms cancel by the symmetric splitting. At fixed $X$, the only forward entry of the matter loop is

$$
-\frac{i(\bar f_j\bar g_{j+1}-\bar g_j\bar f_{j+1})}
{4a^2\sqrt{C_j}\, C_{j+1}\sqrt{C_{j+2}}}
\quad\text{from column }j+2\text{ to row }j .
$$

Take the conjugate for the reverse entry. Average this expression over ready allocations to get the compressed full loop. The shift hops one cell. The loop hops two. On an occupancy patch $P$, the derivative is the expectation of $\mathcal B(L,P)$ for the tested generator $L$. This counts only matrix entries crossing the cut, with no wraparound or exterior current. A short-chain mismatch need not survive a packet limit.

For $J=n=4$, $a=1/2$, $m=1$, $\mu=4$, $\Delta=2$, take $f=(0,1,1/2,0)$, $g=(1,-1/4,3/4,-1/2)$. Reference gain is exactly one. Use spin up and normalized waves $e^{\pm ija}$, then their normalized sum with relative phase $i$. The two signs have opposite loop means and equal occupancy rates. Values below are finite numerics.

| Patch | Loop, either sign | Shift, either sign | Loop, sum | Shift, sum |
|---|---:|---:|---:|---:|
| 0,1 | 0.03953 | −0.76788 | 0.06779 | −1.11387 |
| 1,2 | −0.05929 | −0.65819 | −0.10379 | −0.67075 |

## 3 · Gap softening cannot repair the mixed action

Set $s_j=(f_{j+1}-f_{j-1})/(2a)$, exterior cells zero, and $E=\mathcal B(D[1],Q[f])-Q[s]$. In the reference part the scalar on the ready column is exactly $\mu n(f_{J-1}-f_0)/(2a)$ after subtracting the target. It is the difference between the telescoped internal flux and the sum of the centered derivatives. Keep this endpoint term when the profile reaches the ends. The **entire spin-up one-flip projection** on spin-up ready input has coefficients

$$
r_e=b\Delta y_e-\mu\delta s_e
=b\Delta y_e-\mu a(\nabla^2 y)_e .
$$

Indeed the gap creates the first flip, the target price creates the second. All hopping terms flip spin and the mass creates no link flip. Here $\nabla^2$ is the negative-semidefinite centered Laplacian with denominator $a^2$ for zero exterior data. The actual exterior averages are $f_0/2,f_{J-1}/2$.

**Take both end cells zero.** Sum squares with $\nabla$ the first difference divided by $a$, including both exterior differences. With counting norms,

$$
\|r\|^2=\|b\Delta y+\mu a\nabla^2 y\|^2+
4b\Delta\mu a\|\nabla y\|^2
\ \ge\ 4 b^2 c_R^2\|\nabla y\|^2 .
$$

This is summation by parts. Equality occurs for $f=(0,1,-1,0)$, $\mu=b/\sqrt2$, $\Delta=\sqrt2/a$. Merely setting the two endpoints equal fails. At $(a,b,\mu,\Delta)=(1/2,4,4,2)$, $f=(2,-1,2)$ gives $r=0$ and zero scalar. The exterior averages are one.

**With both end cells again zero**, the bounded internal quadrature $O_y=\sum y_eY_e/\|y\|_1$ commutes with every $D[v]$. For nonzero $y$ the residual changes it by

$$
\langle\mathcal B(E,O_y)\rangle
=-2\frac{b\Delta\|y\|^2+\mu a\|\nabla y\|^2}{\|y\|_1}.
$$

The magnitude is at least $4b c_R\|y\|\|\nabla y\|/\|y\|_1$ for positive parameters. Thus even a common allocation rotation cannot erase the error in this readout. For $a=K$, $n=K^{-4}$ and a fixed nonconstant smooth compact profile in $Kx$ in the bulk, $\|y\|\asymp K^{-1}$ and $\|\nabla y\|\asymp1$. Unit limiting gain forces a vector error at least of order $K^{-5}$ and a quadrature derivative of order $K^{-4}$ or larger. These are derivatives, never probabilities. The spin-up test is stronger than the previous positive-band packet test. Also $[D_R[v],D_R[w]]=0$ still holds. No choice here produces the full shift algebra.

## 4 · Remove the origin, read only a neighbor count

The previous profiles have labels. Test the reverse mixed leg using **only a physical marker and relative measurements**. Close the line into a $J$-site ring ($J\ge3$). All links now have two neighbors. Add a marker with states $|j\rangle$, cyclic step $T$ and kinetic energy $\tau(2-T-T^\dagger)$, $\tau\ge0$. Let $U$ shift the walker and all links together by one step. Identify common translations by restricting to the invariant subspace of $T\otimes U$. The exact isometry onto it and the lift of a relative operation are

$$
W_0\psi=J^{-1/2}\sum_j |j\rangle U^j\psi,\qquad
\Gamma(O)=\sum_j |j\rangle\langle j|\otimes U^jOU^{-j}.
$$

Invariance fixes successive coefficients recursively. $\Gamma(O) W_0=W_0 O$, including for products. The marker needs $J$ positions and relative address control. On this quotient the full uniform clock is

$$
H=Q[1]+\tau(2-U-U^\dagger).
$$

The second term is the marker kinetic energy expressed in the relative frame. A marker-only translation-invariant addition to the shift commutes with the uniform clock. A compensating interaction with the apparatus is outside this model. For finite internal frames compare [Höhn, Krumm and Müller](https://arxiv.org/abs/2107.07545).

Use $v=(1,-1,0,\ldots)$ on links, $X(v)=\sum v_eX_e$ and similarly for $Y$. The single cell count one step from the marker is $C_1=1+X(v)/n$. It calibrates $\langle\mathcal B(D[v],C_1)\rangle=4b/n$. The proposed reverse bracket is zero. Put

$$
B=\mathcal B(D[v],H),\quad S_1=\mathcal B(H,C_1),\quad
\psi=|\uparrow\rangle\,z\otimes\Omega
$$

for an arbitrary normalized walker state $z$. The first-order count response to $B$ vanishes. **Read the count again after free drift**, estimating the slope from fresh trials to avoid measurement backaction. $S_1\psi$ lies in the spin-up one-flip space. In that projection $B\psi=-ibn S_1\psi$. The spin-changing contact drops out, and the walker shift against recoil has no link flip. Consequently

$$
\langle\mathcal B(B,S_1)\rangle=-2bn\|S_1\psi\|^2 .
$$

To evaluate it, decompose $z$ into normalized Fourier amplitudes $\hat z_\theta$, $\theta=2\pi j/J$. The flip vector in $S_1\psi$ at angle $\theta$ is $i M_\theta v/n$ times the walker amplitude, where $T$ now denotes the same step on link coefficients,

$$
M_\theta=(\Delta+2\tau\cos\theta)I
-\tau(e^{-i\theta}T+e^{i\theta}T^\dagger).
$$

This follows by commuting the two translations through $X(v)$ on $\Omega$. For $J\ge4$, $v\cdot Tv=-1$, $v\cdot T^2v=0$. The result is

$$
-\frac{4b}{n}\sum_\theta |\hat z_\theta|^2
\left[(\Delta+3\tau\cos\theta)^2+\tau^2(2-\cos^2\theta)\right]
\ \le\ -\frac{4b\tau^2}{n}.
$$

At fixed resolution it survives any gap tuning at nonzero recoil. This diagnostic alone need not persist in a limit. For example $a=K$, $\tau,\Delta=o(K)$ give slope response $o(K)$ even at unit gain with growing price. Section 3 tests that escape separately. At $J=3,\theta=0$ the answer is instead $-4b(\Delta+3\tau)^2/n$, which vanishes for a signed detuning. The probe with $\tau=0$ isolates the gap. If the loop advances **only** the source while the slope uses total drift, at $\theta=0$ one gets $-4b\Delta(\Delta+3\tau)/n$. The signal at $\Delta=0$ in the total-clock test is entirely recoil. This quotient removes rigid cyclic translations. It does not identify arbitrary local relabelings or require all spin-up packets to be in a low-energy code.

### A rank check with no external origin

For $J=4,n=3,a=m=\Delta=1,\mu=3/2,\tau=1/3$ use the walker $(1,i,0,0)/\sqrt2$. In the order marker–walker coincidence, relative count, count slope, the matrix of responses to $(H,D[v],B)$ is numerically $\operatorname{diag}(-1/3,2,-10/3)$. Thus three operations are physically distinguishable on this finite apparatus. This does not count first-class constraints. On the uniform walker the slope signal is $-74/9$. A four-gate loop with pulse area $\epsilon$ followed by a centered free-drift difference gives absolute errors $0.01630,0.00408,0.00102$ or less at $\epsilon=0.02,0.01,0.005$.

### Reproduction and limits

Run **python check.py mobile_clock**. [Source](../simulations/mobile_clock.py) checks the full lift, all links, overlapping patches, zero gap, altered price, flat contact, endpoints, saturation, recoil and the signed negative control. A negative splitting leaves each ready qubit in the excited state of its isolated gap. Direct pulse exponentials assume reversible calibrated commands, including inverse drift for centered differencing. A forward difference with fresh starts has the same derivative limit. These are response tests. At bounded signal range fixed absolute derivative precision by direct independent sampling of the order-$\epsilon^3$ difference can cost $O(\epsilon^{-6})$ shots. No autonomous reset or uniform preparation efficiency follows.

Each open link uses one logical qubit plus T31's slot access, each cell needs $n+2$ slots. For unit-bounded profiles a triangle bound on the clock norm is $\mu nJ+|\Delta|(J-1)+|m|+1/[a(1-2/n)]$ for positive price. The shift costs at most $b(J-1)+1/a$. On the ring use $J$ links and add at most $4\tau$ for marker drift. The unprofiled scalar offset can be stripped from pulses. The programmable price cannot be discarded in a local test.

[Mobile.lean](../formal-proofs/ObserverGravity/Mobile.lean) verifies the isolated qubit loop and a finite-chain square bound. [Relational.lean](../formal-proofs/ObserverGravity/Relational.lean) checks the four-site zero-momentum sum of squares on an integer grid. The tensor, gauge and limiting arguments are analytic. The candidate contribution is the combined calibrated obstruction and relative count diagnostic, with no priority claim.
