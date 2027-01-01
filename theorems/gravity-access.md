# T107 · A conditional gravitational ceiling and its inverse

**R6h.1 · [A110](../assumptions/).** Can a fixed region support arbitrarily large IIT 4.0 scores? [T105](integration-budget.md) rules out a bound based solely on the energy norm and the clock tick in an unrestricted model. Here the additional assumption concerns the cost of the **counterfactual states** used in the intervention table. We give a sufficient condition and two ways it can fail.

## One shared encoding

Choose the $N\ge2$ binary units of a fixed candidate. Prepare independent uniform intervention bits $X_1,\ldots,X_N$. The preparation produces states $\rho_x$ on the **same** received algebra $Q$ before a decoder index is supplied. For each $i$ allow a different measurement of $Q$ with average bit error $\epsilon_i\le\epsilon<1/2$, without correlated side information. Measurements may be incompatible. There is no need for a simultaneous read of every bit.

This is additional physics. For example, if the outputs of the COPY cycle are localized in $Q$ under every preparation, reading the successor site decodes any requested input. If the experiment supplies only one selected output at a time after hearing the question, one transmitted bit can answer any of arbitrarily many questions. This fails the common-encoding premise. Equally, a reheated record at a later time, a distributed controller or an inaccessible register may not fit on the proposed surface. The comparator error from [T104](calibration-drift.md) concerns a different task.

In bits set $\alpha=1-h_2(\epsilon)>0$ using binary entropy. Write $\bar\rho$ for the ensemble mean. Data processing and binary Fano give $I(X_i:Q)\ge\alpha$. Independence, the chain rule and strong subadditivity give

$$
 N\alpha \le \sum_i I(X_i:Q)
 \le \sum_i I(X_i:Q\,|\,X_{<i})
 = I(X:Q)=\chi=S(\bar\rho)-\mathbb E_x S(\rho_x).
$$

Indeed $I(X_i:Q\,|\,X_{<i})=I(X_i:QX_{<i})$ here. This is the random access coding argument, compare [Nayak (1999)](https://arxiv.org/abs/quant-ph/9904093). The qubit control uses pure states with Bloch coordinates $(\pm1,0,\pm1)/\sqrt 2$. Choosing the corresponding measurement axis gives $\epsilon=(1-1/\sqrt2)/2$ and $2\alpha\simeq0.79825$ bits against $\chi=1$ bit.

## Where gravity enters

Use a common reference $\sigma$ and write $\Delta S(\rho)=S(\rho)-S(\sigma)$ with a common regulator or a justified finite limit. If $\Delta S(\bar\rho)\le C$ and $\mathbb E_x\Delta S(\rho_x)\ge-\delta$ for a known $\delta\ge0$, then

$$
 N\alpha\le\chi=\Delta S(\bar\rho)-\mathbb E_x\Delta S(\rho_x)\le C+\delta.
$$

**Why retain the deficit?** Two equally likely orthogonal pure states have a maximally mixed mean. Taking that mean as reference gives zero excess entropy for the ensemble and one bit of Holevo information. This is a finite algebra control for the subtraction, without claiming that these are vacuum restrictions in gravity. See [Bousso, Universal Limit on Communication, Eqs. 14, 19–20](https://arxiv.org/pdf/1611.05821). If $\delta$ is unknown and can grow with $N$, the proposed bound can be empty.

Two alternative choices of $C$ illustrate the required assumptions.

1. **Common nonexpanding light-sheet.** In the regime of the [quantum Bousso bound of Bousso, Casini, Fisher and Maldacena](https://arxiv.org/abs/1404.5635), use the vacuum-subtracted entropy on a null segment for free fields with weak gravitational backreaction. Require the received algebra and all preparations to admit the same comparison, with area loss for the ensemble. Then $C=(A_i-A_f)/(4\ell_P^2\ln 2)$. The area difference is a focusing budget. An arbitrary spatial surface around an observer, or the area of a stationary horizon, is not automatically such a budget.
2. **Flat-space conformal field theory in a ball.** Positivity of relative entropy with the vacuum gives $\Delta S\le\Delta\langle K\rangle/\ln 2$ for a modular Hamiltonian in natural units. With the [ball generator, Eq. 2.20](https://arxiv.org/pdf/1102.0440) and [Casini's relative entropy argument](https://arxiv.org/abs/0804.2182), use
   $$
   C=\frac{2\pi}{\hbar c\ln2}\int_{B_R}\frac{R^2-r^2}{2R}\,
        \Delta\langle T_{00}\rangle_{\bar\rho}\,d^d x
      \le\frac{\pi E R}{\hbar c\ln2}.
   $$
   The last inequality assumes pointwise nonnegative excess energy density with total excess $E$ inside the ball. This includes a conformal interval in one spatial dimension. It supplies a field-theory size–energy condition, independently of a gravitational light-sheet.

Use a cap only for its own algebra and ensemble. Count whatever preparation, control, reference and support energy actually enters the comparison. No regulator-independent realization for the finite controller or the classical intervention table is supplied.

## Forward and inverse

Let $b=\lfloor(C+\delta)/\alpha\rfloor$. Then $N\le b$. For $b<2$ no such multi-unit candidate fits. Otherwise [T105](integration-budget.md) gives

$$
 P=\varphi_s\le b(b-1),\qquad \Phi\le F(b),\qquad
 F(b)=b^2\big[(2^b-1)+(2^{2^b-1}-1)\big].
$$

The first bound concerns system integration. Only the second applies to the whole structure under the stated binary assumptions. It is extremely loose. Neither translates directly into an amount of phenomenological experience without extra commitments. Even granting IIT, the substrate, tick, exclusion and coding premises require justification.

Conversely $P>0$ requires $n_P=\lceil(1+\sqrt{1+4P})/2\rceil$ or more binary units. On a light-sheet,

$$
 A_i-A_f\ge 4\ell_P^2\ln2\;[\alpha n_P-\delta]_+ .
$$

For a given $\Phi$ replace $n_P$ by the smallest $n\ge2$ with $F(n)\ge\Phi$. For the uniform COPY cycle with $N\ge3$ the exact calculation $\Phi=3N/2$ replaces $n_P$ by $2\Phi/3$. This gives a **linear** area-loss requirement within that family. In the ball case the corresponding bound is $E R\ge(\hbar c\ln2/\pi)[\alpha n_P-\delta]_+$ under the sign assumption.

For $P=42$ we need at least seven units. With zero deficit the area losses in units of $\ell_P^2$ must be at least 19.4081, 17.8401 and 10.3058 at errors 0, 0.01 and 0.1, respectively (rounded). These are dimensionless substitutions into a necessary inequality. They do not establish a viable Planck-scale device. With $C=6.4$ bits, $\delta=0$ and 1% error, $b=6$ so $P\le30$.

## Adding causal distance makes the bound stronger

Combine the same units and budget with [T106](integration-geometry.md). In a static optical metric let $L$ be the distance between two chosen sites and $k=\lceil L/(c\tau)\rceil$. For $P>0$ a path must join them. At minimum, $N\ge\max(n_P,k+1)$. For $k\ge3$ we can improve this.

Form the undirected graph of pairs within $c\tau$, including pairs that might never actually interact. Each endpoint has degree at least $d=\lceil P/N\rceil$ by the singleton cut. The two closed neighborhoods are disjoint because $L>2c\tau$. A shortest path in this graph has at least $k$ edges. Apart from the endpoints and their first neighbors on the path, at least $k-3$ further vertices are outside both neighborhoods. Otherwise there is a shortcut. Thus

$$
 N\ge2(d+1)+k-3,\qquad
 \boxed{\displaystyle P\le b\left\lfloor\frac{b+1-k}{2}\right\rfloor}.
$$

A positive score is impossible for $b<k+1$. To invert the joint bound use the least $n\ge k+1$ satisfying $P\le n\lfloor(n+1-k)/2\rfloor$ in the area inequality. The predicted cap is necessary only. A device exceeding it while all hypotheses held would falsify the calculation.

For the Schwarzschild exterior example of T106, $1.1r_s$ to $2r_s$ with $c\tau=r_s$ gives $k=4$. **If** the same observer also has the six-unit budget above, it needs at least five units and has $P\le6$, down from 30 using the information budget alone. The optical geometry does not imply a 6.4-bit cap. This joint example stipulates the two premises independently. It does not apply the flat-space ball formula in a black-hole geometry.

## Checks and remaining obstruction

**python3 check.py gravity_access** runs [the controls](../simulations/gravity_access.py) and tests integer thresholds for $N=2,\ldots,32$, errors 0, 0.01, 0.1 and 0.2 and deficits 0 and 0.05 bits at offsets of $10^{-8}$ squared Planck lengths. Qubit matrices and entropy use floating point with tolerances $10^{-14}$ and $10^{-12}$. It checks endpoint packing exactly on 87,157 lines of 4–9 sites with gaps of one to four quarter-ticks and $k\ge3$. No sampling is used.

[Lean](../formal-proofs/ObserverGravity/GravityAccess.lean) proves the subtraction, summation, forward and inverse inequalities and endpoint arithmetic for scaled integer certificates, including the examples. Conservative rounding of the bit rate down to 0.919 at 1% is external. The coding theorem, continuum entropy bounds, metric assumptions and physical encoding are outside Lean. The next test is to supply the code on the same local substrate as the update and measure its preparation and readout costs, including any branch deficit.
