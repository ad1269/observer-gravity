# T70 · A flux reader with current through the cut

**R1i under [A73](../assumptions/).** Can a finite autonomous instrument return two charge readings while a quantum carrier crosses between its link contacts? We test the initial and final enclosed charge bits, including the return of the apparatus in the success event. There are two different answers.

* With an independently active crossing term, an exactly returned, decoupled initial record is impossible in the model below. Joint success is bounded above by a coin flip plus an error vanishing with the clock's end couplings.
* Change one premise. Let a common finite clock drive both charge motion and contacts. Then two endpoint records are exact. Measuring *which clock step* carried the charge has a sharp interference cost. Fixed contrast in adjacent instantaneous comparisons costs quadratic rail length, even though recording the slot index takes only linear length.

The lattice, Hamiltonian and ready state are supplied. This experiment measures order relative to a physical controller. It does not derive a time parameter.

## 1 · The charged square and energy accounting

Use the oriented square $A,B,C,D$ of [T68](flux-reader.md), with $A,B$ inside. A single carrier with unit charge is at $B$ if $q=1$ and at $C$ if $q=0$. A static negative charge stays at $C$. In lattice units with $\hbar=1$, use the physical basis

$$
(E_{AB},E_{BC},E_{CD},E_{DA})=(\lambda,\lambda+q,\lambda,\lambda),
\qquad \lambda\in\{-1,0,1\}.
$$

Divergence is $(0,q,-q,0)$. This is a finite rotor regulator on the loop, allowing $E_{BC}=2$. The unitary $X$ flips $q$ at fixed $\lambda$, a gauge-invariant matter exchange with the required change of electric field on $BC$. Let $S$ raise $\lambda$ by one with zero extension at the top. A magnetic hop translates all four links. Give the carrier internal energy $\epsilon>0$ at either site. Use the common idle Hamiltonian

$$
H_{\rm idle}=\tfrac12\sum_e E_e^2+1-\tfrac12(S+S^\dagger)
-q E_{BC}+q/2+\epsilon(n_B+n_C)=H_\lambda+\epsilon ,
\quad H_\lambda=2\lambda^2+1-\tfrac12(S+S^\dagger).
$$

Here $n_B=q$ and $n_C=1-q$ refer to the mobile particle. The interaction on $BC$ is tuned. On entry the bare electric contribution changes by $\lambda+1/2$ and this interaction by its negative, operator by operator. Both are on the cut. There is no excess in their sum even for a superposition of loops. Assigning them together, the change in interior carrier energy is $\epsilon(q_f-q_i)$ and the exterior change is opposite. A larger cut enclosing both sites has zero net transfer. Compare intrinsic loop evolution to the same freely evolving loop. Two different $\epsilon$ give exactly the same charge and timing outcomes in this fixed-particle sector. Charge readout alone cannot calibrate the transported energy.

## 2 · Why a persistent current obstructs a returned record

First allow an independent hopping term $gX$, $g\ne0$. Take **any** time-independent finite Hamiltonian $\mathcal H$ with the following end conditions.

1. Embed the two possible initial charges by an isometry $V$, with one loop eigenstate, clock at the start and fixed ready registers. Require $V^\dagger\mathcal H V=cI+gX$ and $\|(1-VV^\dagger)\mathcal H V\|\le b_i$.
2. At the returned clock position let $P_0,P_1$ be the orthogonal memory sectors reporting initial charge, summing to the return projection $P$. Assume $P_0\mathcal H P_1=0$ and $\|(1-P)\mathcal H P\|\le b_f$. Arbitrary source states and further records are allowed on return.

Exact return with both initial bits correct is impossible. The initial off-diagonal matrix element of energy is $g$. Evolution preserves that matrix element, whereas two successful outputs have zero mutual energy matrix element. This applies even to a destructive measurement. A memory with a mixing term at return or an additional prepared reference can change the test.

**Uniform time bound.** For $U=e^{-it\mathcal H}$ and equal priors,

$$
p_{\rm return,correct}\le \tfrac12+\frac{2b_i+b_f}{4|g|}.
$$

Indeed $D=P_0-P_1$ has $\|[\mathcal H,D]\|\le b_f$ by the off-diagonal block form. The same holds for $Y=U^\dagger D U$. Compressing the commutator into $V$ gives $\|[gX,V^\dagger Y V]\|\le b_f+2b_i$ by inserting $VV^\dagger$ and bounding the two leakage terms. The off-diagonal entry is $g$ times the difference of the two diagonal readings. The mean success is the mean return probability divided by two plus one quarter of the signed difference. This proves the claim without postselection. For the spin clock below with persistent hopping and otherwise idle ends, $b_i=b_f=J/\sqrt M$. For fixed nonzero $g$ a longer rail at fixed $J$ eventually spoils this sharp initial reading.

This is a conservation-law restriction in the spirit of [Ozawa's quantitative measurement bounds](https://arxiv.org/abs/quant-ph/0210046). The estimate here uses the full autonomous Hamiltonian and its two endpoint blocks. There is no general exclusion of current measurements.

## 3 · A programmed current with exact endpoint records

Remove the persistent $gX$ and implement exchanges on clock hops. A degenerate route register in the source takes values $s=1,\ldots,K$ or a no-transfer value. It controls which of $K\ge2$ slots triggers $X$. A coherent superposition of slots is allowed. No detector gate uses this register. The detector has two blank bits and a $K$-state timing memory. Each involution $R$ on these memories admits a two-contact scan, possibly with a crossing **between** contacts,

$$
R^{E_{BC}},\quad X\ {\rm if\ selected},\quad R^{-E_{DA}} .
$$

Powers are by integer parity. Since the hop preserves $\lambda$, the pair applies $R^{q_{\rm before}}$ with the charge present at the first contact, factoring out the exchange. Measuring $DA$ first and $BC$ last instead reads the charge after that exchange with the same magnetic compensation. A sequential scan with current therefore needs an explicit convention.

For slot 1 use a flip of the initial bit. In slots $r+1$ for $1\le r<K$ use the transposition $R=(r,K)$ of timing states. Finish with a no-crossing scan flipping the final bit. There are $M=3K+2$ hops. All gates and interactions fit on a single square. The local dimension grows with $K$.

**Joint dynamics.** As in T68 lock rail position $j$ to battery level $M-j$ with spacing $W/M>0$. Clock and battery energy sum to $W$. Let $U_j$ be the above step at $j\to j+1$. Between the two contacts of a scan set $R_j$ to its involution, including both sides of a possible exchange. At every other position set $R_j=I$. In the locked subspace take

$$
\begin{aligned}
\mathcal H={}& W+J+
\sum_{j=0}^M |j\rangle\langle j|\otimes
\big[2\lambda^2+1+\epsilon-(S+S^\dagger)R_j/2\big] \\
&+\sum_{j=0}^{M-1}\frac{J\sqrt{(j+1)(M-j)}}{M}
\left(|j+1\rangle\langle j|\otimes U_j+\mathrm{h.c.}\right).
\end{aligned}
$$

Let $L_j$ be the ordered prefix of gates through arrival at $j$. Every completed scan acts independently of $\lambda$. A partial one contributes $R_j^\lambda$ times a loop-independent transformation, since the exchange commutes with that factor. Thus $L_j S L_j^\dagger=S R_j$. This proves the magnetic adjustment exactly, including the cutoff endpoints. Without this adjustment the loop evolves during the scan and the inference can fail. The change in magnetic operator has norm at most 2 here.

Conjugation by the block diagonal prefixes reduces the dynamics to the idle loop and a [perfect transfer chain](https://arxiv.org/abs/quant-ph/0309131), with hopping $(2J/M)S_x$ in spin $M/2$. Starting at zero, position is binomial with $M$ trials and probability $p=\sin^2(Jt/M)$, as follows by rotating $M$ symmetric spins. At $T=\pi M/(2J)$ the battery of capacity $W$ is empty and the clock has its full energy. The output is $L_M$ applied after free loop evolution, up to common phase. Initial mean energy is $W+J+\epsilon+\langle H_\lambda\rangle$, variance $\operatorname{Var}H_\lambda+J^2/M$. Hopping has zero mean at either sharp endpoint. At intermediate positions the compensated magnetic term carries the free magnetic expectation in each occupied block. This budget grants static control hardware, coherent routing, and an initialized clock, with eventual recurrence.

For a sharp pair of endpoint charges the two bits therefore return exactly, even when the crossing slot is indefinite. With uniform timing memory the transpositions act trivially and the entire source and field output coincides with the **same programmed motion with all detector actions removed**. For a superposition of different endpoint pairs tracing out the records dephases those alternatives. The comparison does not replace the programmed motion by an independent hopping Hamiltonian.

## 4 · The interference price of timing

Fix $q_i=0$, $q_f=1$. For a uniform superposition of the $K$ slots, consider any reader attaching unit detector states $m_s$ to the otherwise undisturbed alternatives. Let $F=\|\bar m\|^2$, $\bar m=K^{-1}\sum_s m_s$, be the return probability into the original coherent route superposition. Let $P_{\rm guess}$ be the probability to guess $s$ from the detector alone on equally likely single-slot preparations. Then

$$
\sqrt{K P_{\rm guess}}\le\sqrt F+\sqrt{(K-1)(1-F)} .
$$

To see this, put $\delta_s=m_s-\bar m$ and let $A_s$ be the positive operators of a decision measurement summing to identity. Apply the triangle inequality to the direct sum of $\sqrt{A_s} m_s$. The mean part has norm $\sqrt F$. For the rest use $\sum_t\delta_t=0$ to write
$\sqrt{A_s}\delta_s=\sum_t(\mathbf1_{s=t}-1/K)\sqrt{A_s}\delta_t$. Cauchy–Schwarz gives
$\sum_s\|\sqrt{A_s}\delta_s\|^2\le (1-1/K)\sum_t\|\delta_t\|^2=(K-1)(1-F)$.

**Attainment using the two link contacts.** Write $u=K^{-1/2}\sum_r|r\rangle$. Prepare the timing memory in $m_K$ from

$$
m_s=\sqrt F\,u+\sqrt{\frac{K(1-F)}{K-1}}\,(|s\rangle-u/\sqrt K),\qquad 1/K\le F\le1 .
$$

On branch $s$, transposition $(r,K)$ acts exactly when $s\le r$. At the first such step it sends the distinguished component from $K$ to $s$. Later swaps leave $s$ fixed. When $s=K$ none acts. Thus the output is $m_s$ in all cases. Reading in the slot basis attains equality. For these tags, the off-diagonal route coherences are multiplied by $(KF-1)/(K-1)$, and the trace distance of the reduced route from the uniform pure input is $1-F$. At $F=1$ no slot information is obtained. Perfect timing leaves only $1/K$ probability of coherent return. Endpoint accuracy stays one throughout.

This is an implementation of established multipath complementarity. Compare [Bagan et al., Theorem 2](https://arxiv.org/abs/1708.03968) on phase and path games with symmetric tags. Here $F$ uses one fixed recombination test. The interest lies in attaining the tradeoff with the moving Gauss charge and a common clock. See also [Zohar](https://arxiv.org/abs/1911.11156) on local manipulation of gauge observables.

## 5 · A clock step is not a sharp arrival time

Consider two specified neighboring slots. In separate runs with one slot selected, measure just the instantaneous inside charge at one freely chosen common external time. This grants an ideal synchronized probe for comparison. An exchange at hop $j_s$ has inside probability $\Pr\{B\ge j_s\}$ where $B\sim\operatorname{Bin}(M,p)$, since the forward prefixes on opposite sides have different $q$. Thus the best contrast and equal-prior success are

$$
c_s=\max_{0\le p\le1}\Pr\{j_s\le B<j_{s+1}\},
\qquad p_{\rm correct}=(1+c_s)/2 .
$$

On the short rail $j_s=3s-1$, central slots give $c_s=\Theta(M^{-1/2})$ by Stirling's estimate on three consecutive masses, using $p=j_s/M$ for a lower bound. The final memory can still identify the slot perfectly.

**Cost of fixed instantaneous contrast.** Allow padding by idle hops. Making every $c_s$ at least some fixed $\delta\in(0,1)$ requires and suffices with rail length of order $K^2$, with constants depending on $\delta$. For necessity the adjacent intervals are disjoint. Sum their separately optimized probabilities,

$$
(K-1)\delta\le\sum_s c_s\le
\sum_{j=0}^M\max_p \Pr(B=j)=O(\sqrt M).
$$

Each interior maximum occurs at $p=j/M$. Stirling bounds it by $C\sqrt{M/[j(M-j)]}$, whose sum is $O(\sqrt M)$ by splitting at the middle. Each endpoint adds one. Conversely pad to $M=2aK^2$ and put $j_s=(2s-1)aK$ for integer $a\ge1$ large enough to fit all contacts. Choose the binomial mean midway between the two hops. Hoeffding's inequality gives $c_s\ge 1-2e^{-a}$. The clock spacing becomes $W/M$ and duration grows as $M/J$. This is a bound for the specific spin rail, individually optimized pairwise snapshots and no access to the route. It gives no general requirement on clock designs or spacetime.

## 6 · Verification

Run **python3 check.py moving_cut**. [moving_cut.py](../simulations/moving_cut.py) constructs the sparse joint Hamiltonian and exponentiates it for $K=2,3,4$, $J=1,W=1.5$, $\epsilon=.75$ or $2$. The initial loop is $(|-1\rangle+i|0\rangle)/\sqrt2$. It checks the coherent input, a reverse transfer and no transfer, including total energy to $10^{-8}$, complete returned vectors to $10^{-9}$ and the half-time position law. No randomness or continuum extrapolation is involved.

For two slots and $F=.75$, timing success is .933013 at either cargo energy. Joint target fidelity is one within numerical tolerance. Removing the magnetic adjustment at $\epsilon=.75$ reduces it to .784299. The snapshot calculation uses the exact maximizing binomial parameter from equality of the two tail derivatives. For $K=16,64,256,1024$ minimum contrasts are .32844, .17047, .08608, .04315 on the short rail and approximately .9545 at $M=4K^2$.

[Transfer.lean](../formal-proofs/ObserverGravity/Transfer.lean) checks the finite electric cancellation, contact involution and slot-index induction, plus a binary real tag identity. The quantum dynamics, commutator bound, statistical estimates and optimality argument above remain analytic. No priority claim. A next test is to detach the transport clock from the reader, using finite reference states with explicit energy spread to challenge §2.
