# T39 · One state, two clock tests and a route for a quantum record

**R1/R3 · [A42](../assumptions/).** Can a commutator of modular generators on overlapping factors move the whole observable algebra of one factor to another? Can the **same** state relate this action to its intrinsic clock? Yes in a restricted three-qubit family. Even knowing all the pair density matrices leaves the direction of the whole-system flow undetermined.

Use $K_X=-\log\rho_X$, $U_X(t)=\rho_X^{it}$ on named factors, identity elsewhere. No position, length, energy or external time is used. We assume a tensor decomposition and can compare internal qubit bases. We separate three tests.

* **Relational reading** uses joint probabilities in a stationary state, as in [T38](modular-clock.md).
* **Transport as an algebraic action** means intertwining every single-factor operation, including on states entangled with a spectator.
* **Active transfer** requires the ability to apply specified marginal modular unitaries to a message. We calibrate on the reference once. Recomputing the generators after each intervention defines a different problem. No autonomous implementation follows from taking logarithms.

## 1 · What forces a route?

A nonzero $J=i[K_{AB},K_{BC}]$ need not involve both endpoints. For $\rho=\rho_{AB}\otimes\rho_C$, $J=i[K_{AB},K_B]$ can act only on $AB$ and can be nonzero. See [T40](modular-defect.md) for an explicit failure. Even in general $\mathrm{Tr}_B J=0$ by expanding both operators into simple tensors. Thus a probe with an independent maximally mixed $B$ has zero first-order reduced $AC$ response to $J$. A finite action needs testing.

Now impose **internal** symmetry. Suppose the two pair marginals are faithful, nonscalar and invariant under applying the same arbitrary qubit rotation to both factors. No exchange symmetry of the total state or order of sites is needed. The pair splits into the irreducible triplet and singlet. If their respective per-vector weights are $t_X,s_X$, then

$$
K_{AB}=c_A I+\kappa_A P,\quad K_{BC}=c_C I+\kappa_C Q,\quad
\kappa_X=\tfrac12\log(s_X/t_X)
$$

where $P,Q$ swap $AB,BC$ and the subscript on $\kappa$ denotes the outer port. Set $R=PQ$ (rightmost first), $D=i(R-R^\dagger)/\sqrt3$. It follows that

$$
J=\sqrt3\kappa_A\kappa_C D,\quad R^3=I,\quad
D^3=D,\quad e^{-i(2\pi/3)D}=R.
$$

Check each cube root of unity. For example $R|a,b,c\rangle=|c,a,b\rangle$, so $R O_A R^\dagger=O_B$ and $R^{-1} O_A R=O_C$ for every matrix $O$. Thus an active rotation by $J$ of signed parameter $2\pi/(3\sqrt3\kappa_A\kappa_C)$ implements the forward cycle and its inverse sends $A$ to $C$. This is a finite routing property, not a claim that $J$ generates an infinitesimal geometric translation. The internal symmetry is strong. It already gives each pair a swap action at $t_X^*=\pi/(2|\kappa_X|)$.

**Cost under the pulse rule.** A finite group commutator of the two swap pulses is $PQPQ=R^{-1}$, with absolute modular length $2(t_A^*+t_C^*)$. Two pulses alone suffice if only the endpoint is requested. Alternatively a small loop $U_{BC}(a)U_{AB}(a)U_{BC}(-a)U_{AB}(-a)$ is $I-ia^2J+O(a^3)$. For fixed generators and positive target area $\tau$, repeating $n$ loops of width $\sqrt{\tau/n}$ gives $O(\tau^{3/2}/\sqrt n)$ operator error by Taylor expansion and telescoping, at length $4\sqrt{n\tau}$. Reverse the order for the other sign. These are mathematical budgets for signed pulses. [T40b](modular-words.md) proves separate lower bounds under near conditional independence.

## 2 · When do the total and relative generators agree?

Ask for **continuous** alignment $K_{ABC}=c_0 I+\lambda J$ with a nonzero real calibration, in the preceding class. This is a test of the state. It is stronger than matching at one angle and is not imposed on the controls.

**Classification.** Such a state must be of the form

$$
\rho_h=e^{-hD}/Z,\qquad Z=4(1+\cosh h),\qquad h\ne0 .
$$

This follows by exponentiating the required equality. Conversely write $c=\cosh h$, $S=\mathrm{SWAP}_{AC}$. For qubits the $\{0,+1,-1\}$ multiplicities of $D$ are $4,2,2$ (the two nonconstant bit-string orbits have length three). The vanishing three-qubit antisymmetrizer gives $D^2=I-(P+Q+S)/3$. Thus

$$
Z\rho_h=I+(c-1)D^2-\sinh(h)D .
$$

Every pair has singlet weight $s=c/[2(1+c)]$ and triplet weight per vector $(1-s)/3$, by partial trace. Both marginal logarithms give

$$
\kappa=\tfrac12\log\frac{3c}{2+c}>0,\qquad
K_{ABC}=\log Z\, I+\frac{h}{\sqrt3\,\kappa^2}J .
$$

No extra generator was fitted to the conditional states. However selecting this family selects a three-body handed correlation. An antiunitary symmetry preserving the state and the individual factors sends $J$ to $-J$ and fixes $K_{ABC}$. It would forbid nontrivial alignment. The equations also exhibit a potential problem for gravity. Here the commutator is parallel to the total generator, so it supplies **no additional independent spatial direction** relative to that flow.

## 3 · Can anybody read it?

**Two readings without an added clock.** Choose any common spin axis. Measure $C$ in this basis. On $AB$ flag the subspace with one excitation, in ordered basis $|10\rangle,|01\rangle$, without resolving which. The probability of the flag is $(1+2c)/(3(1+c))$. Conditioned on acceptance the two $C$ labels are equiprobable. Their $AB$ states have diagonal $1/2$ and upper off-diagonal

$$
\frac{1-c\ \pm i\sqrt3\sinh h}{2(1+2c)} .
$$

The swap exchanges them. Their average is the normalized restriction of $\rho_{AB}$, so the step of its own modular flow at $\pi/(2\kappa)$ does just that. The restricted generator differs only by a scalar from the restricted full-pair generator. Measuring the imaginary coherence (Pauli $Y$ in the indicated basis) predicts the other reading with optimal success

$$
P_2=\tfrac12+\frac{\sqrt3|\sinh h|}{2(1+2c)} .
$$

The two signs need opposite label conventions. Without the flag the raw conditional states have unequal aligned populations and generally fail swap covariance. A fair guess on rejection gives unconditional success $1/2+\Pr(\mathrm{flag})(P_2-1/2)$. This protocol requires a two-qubit interference measurement, access to $C$ for comparison and repeated preparations to estimate the correlation. The same calculation works on cyclically relabeled triples. It does not establish simultaneous non-disturbing access to different pair clocks.

**Three readings with an internal purifying reference.** Now allow an additional factor carrying a canonical purification of $\rho_h$. The marginal of $ABC$ remains unchanged. For $h>0$ let $\delta=2\pi/(3h)$. Then $U_{ABC}(\delta)$ is $R$ up to phase. Restrict to the one-excitation block with probability $(1+2c)/Z$. Write $r$ for its normalized state and label the basis by the occupied port. The purification on this block has coefficient matrix $\sqrt r$. Reading the reference port $j$ leaves the normalized system vector $\sqrt{3}\sqrt r\,|j\rangle$, since $r_{jj}=1/3$. These vectors are related by the modular step because $\sqrt r$ commutes with $R$. The block projection commutes with the whole-system generator. Pair generators throughout are those of the unconditioned reference.

Read the occupied system port to predict the reference label. The three eigenvalues of $r$ are proportional to $e^h,1,e^{-h}$, and $\sqrt r$ has constant diagonal. Hence

$$
P_3=\frac{(1+2\cosh(h/2))^2}{3(1+2c)}.
$$

This saturates [T38](modular-clock.md). A reference of dimension eight suffices before selection. This experiment tests the conditional relation and uses no active pulses. It does supply a particular extension of the state and matched reference basis. Neither the availability of that extension nor a sequence of observed clicks is implied by $\rho_{ABC}$.

| $h$ | Pair success | Three-label success | Three-label acceptance | Pair swap step | $J$ cycle area |
|---:|---:|---:|---:|---:|---:|
| .1 | .528820 | .998337 | .375312 | 944.834 | 437490.685 |
| 1 | .749073 | .864435 | .401694 | 11.749 | 67.647 |
| 4 | .924942 | .435514 | .491169 | 3.056 | 4.578 |

As $h\downarrow0$, $1-P_3\sim h^2/6$, $P_2-1/2\sim h/(2\sqrt3)$ and $\kappa\sim h^2/6$. Thus the most accurate three-label examples lose the binary signal and require a divergent modular pulse length. At zero all generators are scalar. A narrow conditional packet is poor evidence of an autonomously moving record.

## 4 · Same overlaps, opposite or absent motion

At fixed $c>1$ consider the whole family

$$
\omega_x=[I+(c-1)D^2+xD]/Z,\qquad |x|<c .
$$

Every pair marginal, every associated modular pulse and $J$ itself are fixed. The choices $x=\mp\sinh h$ give opposite whole-system flows. The midpoint $x=0$ cannot yield either cycle at any modular parameter because it acts with the same phase on both nontrivial eigenspaces of $R$. It also loses the binary contrast. Intermediate nonzero $x$ gives binary contrast proportional to $|x|$ but continuous alignment requires $(c+x)(c-x)=1$ by taking the log on the three eigenspaces.

**Information that pair tomography misses.** The midpoint uniquely maximizes entropy among *all* states with the given pairs. Indeed its log is in the span of identity and pair observables, so the entropy gap equals relative entropy to the midpoint. Fix also $\langle D\rangle=4x/Z$. Then $\log\omega_x$ is in the span of $I,D^2,D$ and the same argument proves its optimality. Therefore for any such extension $\sigma$, the least possible excess of conditional mutual information above the pair-only maximum entropy completion is

$$
I(A:C\mid B)_\sigma-I(A:C\mid B)_{\omega_0}
\ \ge\ \frac{2}{Z}\left[(c+x)\log(1+x/c)+(c-x)\log(1-x/c)\right].
$$

Equality holds precisely at $\omega_x$. Thus one extra three-body statistic together with maximum entropy suffices in this experiment. Neither handedness nor the entropy prescription is selected by the pair data. Pair tomography on separate copies differs from measuring products of overlapping pair operators on the same copy, which can detect $D$.

## 5 · Reproduction and scope

[Simulation](../simulations/modular_route.py) checks logarithms, all local matrix units, conditional probabilities, additional entropy, and the two pulse controls of [T40b](modular-words.md). At $h=1$ the small-loop operator errors at 64, 256, 1024, 4096 repetitions are .118992, .059515, .029759, .014880. [Lean](../formal-proofs/ObserverGravity/ModularRoute.lean) verifies permutations, intertwining with a spectator and the cleared cubic and exponential polynomial identities. Logarithms, state discrimination and limits are analytic.

The qubit chirality operator and the two-swap realization of its special angle are known, see [Reascos et al., Fig. 1 and Eqs. 1–6](https://arxiv.org/abs/2306.14804). See also [Eggeling and Werner](https://arxiv.org/abs/quant-ph/0010096) on invariant triples and [Kim et al.](https://arxiv.org/abs/2110.10400) on the expectation of a modular commutator. The self-consistency test, conditional readings, controls at fixed pairs and [overlap tests](modular-gluing.md) are the claims to scrutinize here. No priority claim. The labels have neither a metric nor a physical embedding. A permutation routing an algebra is far short of a derived space.
