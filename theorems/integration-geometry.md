# T106 · Inferring spatial constraints from integrated systems

**[A109](../assumptions/) · Inverse problem.** Fix a candidate of $N\ge2$ binary units, its intervention alphabet, spatial locations, update time $\tau$ and a strict speed limit $v$. How many potential links must fit across each spatial separation if its IIT 4.0 system score is $P=\varphi_s$? A gap with no possible influence in one direction rules out a positive joint score. Near-maximal integration is more restrictive. Even maximal integration does not identify geometry unless other physical inputs fix scales.

Here $P$ is the unnormalized loss at the partition selected by IIT, distinct from the structured information $\Phi$. We use classical conditionally independent updates given the intervened state, independent fair replacements on cut inputs and [IIT 4.0, Eqs. 14–23](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011465). No black-box readout, prior over paths or estimation protocol is inferred. The causal model is supplied. The claims are necessary conditions on a chosen candidate. Exclusion among overlapping candidates, spatial units and temporal grains is a separate calculation.

## The cut inequality

Let $G$ contain $i\to j$ if changing input $i$ with the others held fixed can change the next-state distribution of $j$. Use the union of relevant dependencies if the two sides have different background conditions. Edges refer to the **whole tick**, allowing intermediate gates. Count only distinct pairs. For a nonempty proper subset $A$ let $B$ be its complement, $m=|A||B|$, and write $e(A,B)$ for the number of directed edges from $A$ to $B$.

The directional partition cutting just $A\to B$ is admissible. At target $j$, suppose $k_j$ cut inputs matter. The original assignment of those inputs is included with weight $2^{-k_j}$ in the noise average. The partitioned probability for the selected output is therefore at least $2^{-k_j}$ times its intact probability. By conditional independence the joint likelihood ratio is at most $2^{\sum k_j}$. This applies to the forward likelihoods in both the cause and effect losses. Multiplying a positive log ratio by selectivity at most one cannot increase it. The raw loss $L$ across this directional cut is at most $e(A,B)$ ibits.

Write $M$ for the number of **potential** directed links cut by the chosen minimum partition. The order of operations matters. Minimize normalized loss and break ties by greatest raw loss, then report the raw value. With $C=N(N-1)$,

$$
 \frac{P}{C}\le \frac{P}{M}\le \frac{L}{m}\le \frac{e(A,B)}{m}.
$$

Thus **every** directed cut must have at least $\lceil P|A||B|/C\rceil$ actual influences. A bound using the smallest *raw* cut in place of this ratio could fail even on two SWAP registers, whose one-way cut costs 1 while the pair score is 2. See [T101](causal-pair.md) and [T105](integration-budget.md).

* At $P>0$ every proper nonempty subset has an outgoing edge. The set reachable from any vertex cannot be proper, so $G$ is strongly connected. Positive integration alone does not imply direct pairwise influence.
* Each unit must have at least $\lceil P/N\rceil$ distinct incoming neighbors and as many outgoing neighbors. At $P=C$ every possible directed edge is required.
* The converse fails even for complete support. Apply three reversible updates in order, $a\gets a\oplus bc$, $b\gets b\oplus ac$, $c\gets c\oplus ab$, using the updated values. Every input can alter either other output. Yet 000 is fixed and replacing $a$ alone on its outward cut always leaves $b,c$ zero at that state. This cut has zero effect loss and $P=0$.

## From dependencies to distance

Assume an intervention on a unit is local, each unit lies at a fixed site and a causal path of duration $\tau$ can span at most $\ell=v\tau$. Common causes and correlated readouts are insufficient evidence. The speed bound must hold for **interventional** dependencies. Approximate light cones with exponentially small tails need a separate noise analysis.

Every pair must be at distance at most $(N-1)\ell$ when $P>0$, by a simple directed path. At saturation every pair lies within $\ell$. If the physics separately requires Euclidean separation **at least** $\ell>0$ for distinct units, the points form a regular simplex. Translate one point to the origin. The remaining $N-1$ vectors have squared norm $\ell^2$ and pairwise inner products $\ell^2/2$. Their Gram matrix is $(\ell^2/2)(I+\mathbf 1\mathbf 1^T)$ with positive determinant $N(\ell^2/2)^{N-1}$. Hence dimension at least $N-1$. Four such units would require at least three spatial dimensions. The lower separation is doing essential work.

Without that extra scale, finitely many arbitrarily close sites on a line fit the complete range constraint. Repeated positions for distinct physical registers permit even zero separation. Repeated labels for the **same** register violate the independent-intervention premise. In the max norm four corners of a unit square are all equally separated in two dimensions. Neither Euclidean geometry nor three spatial dimensions follow from IIT.

## A one-dimensional upper bound independent of length

Place the sites on a line, spaced at least $a>0$ apart. Put $q=\lfloor\ell/a\rfloor$. Split after $j=\lfloor N/2\rfloor$ sites. At index difference $r$ there are at most $r$ pairs crossing from left to right. Only $1\le r\le q$ can matter, so

$$
 P\le \frac{N(N-1)}{j(N-j)}\frac{q(q+1)}{2}
 < 2q(q+1) \qquad(q\ge1).
$$

For $q=0$ the score vanishes. For eight sites the caps are 3.5 ibits at range one and 10.5 at range two. In particular a verified score of at least 4 at range one falsifies some assumption of the model. This is a bound on $\varphi_s$. [T105](integration-budget.md) gives long one-dimensional networks with a small system score and growing structured information. A change in the grain can alter **both** the score and the allowed range.

## A conditional area bound and its inverse

On a filled $d$-dimensional cubic array of **even** side length $s$ sites, $N=s^d$, split across a middle coordinate plane. At normal index difference $r\le q$, there are at most $r$ choices of the normal index on the left, $s^{d-1}$ tangential positions there and at most $(2q+1)^{d-1}$ tangential offsets on the right. This overcounts Euclidean neighbors, so it is safe for an upper bound. Now $m=N^2/4$ and $C/m<4$. For $q\ge1$,

$$
 P < 2q(q+1)(2q+1)^{d-1}N^{1-1/d}.
$$

At fixed range, the cap grows like the interface area in lattice units. For an unbounded family satisfying the same hypotheses, an observed lower bound $P\ge c_0 N^\alpha$ with $c_0>0$ independent of size and $0\le\alpha<1$ forces $d\ge1/(1-\alpha)$. For example a persistent $N^{2/3}$ lower bound would exclude dimensions one and two in this class. Neither that growth law nor a populated Euclidean lattice follows from IIT. This uses neither gravity nor an entropy bound. The exponent need not constrain $\Phi$.

## When causal influences have small tails

Exact zeros are unnecessary for a weaker test. Set $h_{ij}$ to the supremum change in the effect probability of a 1 at $j$ when flipping input $i$ with all other inputs held fixed. For the selected effect of the intact candidate let $p$ and $p_\theta$ be the intact and cut likelihoods. With $m=|A||B|$, $p_\theta\ge2^{-m}p$ by the same averaging argument. For binary outputs,

$$
 \delta=(p-p_\theta)_+\le\tfrac12\sum_{i\in A,j\in B}h_{ij}.
$$

Indeed each replaced input differs from the original bit with probability one half. Telescope first over changed inputs for a single output probability, then over factors in the joint likelihood. For $p>p_\theta$ set $z=p/p_\theta$. The effect loss is $\delta z\log_2(z)/(z-1)$, whose coefficient increases on $1<z\le 2^m$ since $z-1\ge\ln z$. Otherwise the effect loss is zero. The partition loss cannot exceed the effect loss, so

$$
 P\le \frac{C\delta}{1-2^{-m}}\le
 \frac{C}{2(1-2^{-m})}\sum_{i\in A,j\in B}h_{ij}.
$$

For $N=8$ and a four-against-four cut, if all 16 directed effects in even **one** direction are bounded by 0.001 then $P<0.449$ ibits. A one-ibit score would refute those bounds. This is a statement about worst-case intervention sensitivity, not an average over naturally occurring histories. Finite samples would require simultaneous confidence bounds. A concrete approximate light cone must justify the values of $h_{ij}$ independently.

## A gravitational specialization

Assume a static radial metric $ds^2=-A(x)^2c^2dt^2+B(x)^2dx^2$, $A,B>0$, and a shared coordinate interval $\tau$. The optical distance between two static sites is $\int (B/A)\,dx$. Causality requires this to be at most $c\tau$ along each directed link, provided the radial route is fastest. On a line, positive integration requires **each** successive optical gap to fit this budget. In a Schwarzschild exterior with $r_s=2GM/c^2$, $A^2=B^{-2}=1-r_s/r$, the resulting necessary condition is

$$
 r_{\rm out}-r_{\rm in}+r_s\log\!\frac{r_{\rm out}-r_s}{r_{\rm in}-r_s}
 \le (N-1)c\tau .
$$

Replace $N-1$ by 1 at saturation. This is the standard radial light-travel formula in [Tong, General Relativity §6](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html) combined with the cut condition. For endpoints at $1.1r_s$ and $2r_s$ with $c\tau=r_s$, the coordinate gap is just $0.9r_s$, while the optical span is $(0.9+\ln 10)r_s\simeq3.203r_s$. At least five static units including the endpoints are necessary for a positive score. Even five cannot attain the maximal system score at this grain on that span. No sufficiency claim follows.

The time coordinate here is normalized at infinity. Static proper times differ by the lapse. No static observer on the horizon is assumed. The metric is an input, support costs and backreaction are omitted, and the inference does not select a field equation. More generally, any genuine one-way causal barrier between parts of the candidate rules out positive integration **across** that split. It says nothing about separate systems on either side.

## Checks and open test

**python3 check.py integration_geometry** runs [exact finite controls](../simulations/integration_geometry.py) over all 4,164 directed support graphs on two through four labeled vertices without self-edges, a complete but dormant gate example, uniform lines through 64 sites, and Gram ranks through $N=12$. The array check covers dimensions 1–3, sides 2, 4 and 6 and ranges 1–3. Two noisy SWAP outputs, each copying with independent success probability $(1+h)/2$, check the sensitivity inequality at $h=0.01,0.02,\ldots,1$ with absolute slack $10^{-14}$. The optical example checks the closed form at relative tolerance $10^{-14}$. No random seed is needed.

[Lean](../formal-proofs/ObserverGravity/IntegrationGeometry.lean) checks the cross-multiplied normalized comparison and its positive and saturated consequences, graph reachability from crossings, triangular sum, balanced-split inequality and strict line bound given its crossing count, integer-scaled gap summation and the dormant gate. The likelihood bound, actual metric embedding, Gram proof and optical integral remain on paper. A next test is to estimate simultaneous sensitivity bounds on explicit local dynamics, including the cost of preparing the interventions.
