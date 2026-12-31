# T84 · A contact reads a relative clock and can lose it under recoil

**R1l under [A87](../assumptions/).** Can a single local analyzer identify opposite wave labels by comparing the two ways of loading a pair of heads? For the actual [T75](mobile-junction.md) bound branch, yes between two specified alternatives. For bare internal tags with equal hopping, the very same phase criterion fails. An inverse pair can record a relative delay with high conditional accuracy, but roughly nine launches in ten fail. The record survives in scattering channels without choosing an inspection time. An infinite escape line, a finite shared coherence and a prepared input packet are resources.

## 1 · One event, one load

Work in two distinguishable copies on the infinite T75 line. A head in vacuum has dispersion $a(k)=1+(1-\cos k)/2$. The loaded copy includes A plus its ground head, coupled to B,C plus its excited head at contact with strength $g=1.65$. Call the lower bound energy $b(k)$ and the weight of the A-at-head basis vector in this bound state $Z(k)$. The loaded copy has the whole T75 block, including breakup. The two input channels L and R specify which copy carries the load. A bare control uses a tag with $b=a+.93$ and $Z=1$. The control replaces the input dynamics and uses the same meter. Its constant offset is chosen to fit inside the meter passband at the tested momenta.

Give the device two output channels with identical dispersions. Each has two tagged heads with rest energy 1.45 each and hopping .01125 each. A sign bit distinguishes the channels. At each site act only when **both heads and A** are there (both heads and the tag in the control). Convert these local input states to the two tagged heads at that site by
$$
 V_{\rm out,in}=\lambda H_2,\qquad
 H_2=\frac{1}{\sqrt 2}\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad
 \lambda=.14 .
$$
Include the adjoint. All other configurations have zero new coupling. This is a bounded contact of norm $.14$ in the stated sectors. The bit can be carried on one tagged head, or identically on both by using correlated tags in the two output channels. The conversion consumes the incident load on success. It allows the inverse process. Full energy including the interaction and total translation label $P$ are conserved.

At each ordered pair of input labels $(k,P-k)$ supply the same mechanical wave function in the two arms and a single finite relative phase $(|L\rangle+|R\rangle)/\sqrt2$. In each loaded copy the source vector puts A at its own head. This is a local insertion with a coherent choice of copy. The insertions may be far apart, so a shared one-excitation state or earlier common source is required. No assumption of independent local generation of that state is made. The momentum envelope, relative phase convention, spatial separation and source are supplied **in the incoming comparison dynamics**. These are scattering inputs via the incoming wave operator. No finite circuit preparing the incoming Møller state is claimed. In particular a head with A suddenly created nearby at a finite launch time is a different initial-value problem.

The unwanted spectral weight of this insertion cannot masquerade as a success. With the other head present, every breakup energy is at least 3. The stop band is contained in $[2.90,2.99]$. The local A source has weight $Z$ on the desired pole, with all other weight above the stop band for the labels here. Thus no projector onto a dressed mode is required in the meter. The unconverted and wrongly prepared sectors are included in the failure probability.

## 2 · Scattering law

Fix total label $P$ and a regular energy $E<3$ in the stop band. Use normalized angular measures. For the input contact Green function write
$$
 D(q,e)=1/G_s(q,e)-g^2G_p(q,e),\qquad
 G(P,E)=\int\frac{dq}{2\pi}\frac{1}{D(q,E+i0-a(P-q))},
$$
where $G_s,G_p$ are the T75 free resolvents for the single and pair in the loaded copy. This follows by eliminating its pair channel. At the lower pole $D(q,b(q))=0$ and $Z=1/\partial_e D$. For the control use $D=e-b(q)$. Either input contact has the same $G$ by exchange of copies. The output resolvent in the open band is
$$
 J=-i\left[(.045\cos(P/2))^2-(E-2.945)^2\right]^{-1/2}.
$$
By the stationary finite-rank argument in T75, the transition matrix from the two input contacts to the output contacts is $\lambda H_2/(1-\lambda^2 GJ)$. The initial label $q$ here denotes the **loaded** momentum. A regular root of $F(q)=D(q,E-a(P-q))$ contributes
$$
 w_q=\frac1{|F'(q)|}=\frac{Z(q)}{|b'(q)-a'(P-q)|},\qquad
 -2\operatorname{Im}G=\sum_q w_q .
$$
This includes the recoil of the other head. The shell component along the contact converts with probability
$$
 C=\frac{4\lambda^2\operatorname{Im}G\operatorname{Im}J}{|1-\lambda^2GJ|^2}.
$$
A single incident direction has bright fraction $w_q/\sum w$. Its total stopped probability **per local insertion** is $r(q)=Z(q)Cw_q/\sum w$. The other directions and reflected waves cannot be counted as successful. Polarization mixing by $H_2$ does not change the summed rate.

**What the phase diagnoses.** For the same ordered momenta the arm energy difference is
$$
 [b(k)-a(k)]-[b(P-k)-a(P-k)] .
$$
At $P=0$ reflection makes the output amplitudes identical at each $k$ before the Hadamard, for incidence on one relative direction and a common input phase. Only plus clicks. With disjoint total-energy support there is no cross term, so half of all clicks are minus. This is a sharp-label test for equal gaps. It identifies inverses on opposing beams only if the gap is injective in magnitude on the tested interval. A constant gap gives perfect phase agreement at **every** $P$. Without the direction restriction, equal labels also have equal gaps. With independent random source phases both hypotheses have equal plus and minus rates. Even a phase-sensitive meter thus needs a physical calibration of its input family.

## 3 · Numbers, including misses

Use $k=.27$. Compare reference labels $-.27$ and $-.10$. Take total-label width to zero before relative width. This is an ordered limit of packets, since a sharp total momentum is not normalizable. At $P=.17$ the loaded arm energies are 2.94576715 and 2.95027983. The split exceeds .0045. On the inverse pair the common energy is 2.96138379, the binding projection weight .25006083 and the conditional conversion probability .43937316.

| Source | $P$ | Plus | Minus | Failure |
|---|---:|---:|---:|---:|
| Bare tag | 0 | .455380 | 0 | .544620 |
| Bare tag | .17 | .414945 | 0 | .585055 |
| Bound | 0 | .109870 | 0 | .890130 |
| Bound | .17 | .059502 | .059502 | .880996 |

For equally probable sharp alternatives with stopped rates $p,q$ and the ideal phase pattern in the last two rows, the Bayes score from the three outcomes is $(1+\max(p-q/2,q/2))/2$ by summing the larger probability in each column. This gives **.529751** per launch. Guess mismatch on any minus among 100 independent launches. In this limit the false alarm probability is zero and the conditional miss probability is $(1-q/2)^{100}=.002167$. Even the bare control has some information in the yield. Its **sign** never falsifies the mismatched assignment.

**Timing.** Let only the first copy advance freely by $\tau$ in preparation. This includes its mechanical motion. No control occurs at the meeting. The relative phase at $P=0$ changes by $-[b(k)-a(k)]\tau$, giving the usual periodic clock ambiguity. A common time shift has no effect on any output probability. On the measured sector both outcomes are fixed asymptotically, including the possibility that an inverse conversion unwrites an earlier provisional record. No persistence at all times on a closed finite ring follows. An observer receiving a tagged head needs no deadline. Counting all failures requires access to the other outgoing channels or a separate deadline. Silence alone cannot declare failure.

For normalizable packets take $P$ uniform within .00025 of its center. At each $P$ use a wave function proportional to $e^{2500ik}\cos(\pi u/2)$ on $|u|<1$, $u=(k-.27)/.0015$. The phase specifies a relative displacement in the free comparison state. On the two incident directions used here write $k'$ for the left-head momentum in R matching the L energy at $k$. It solves $a(k')+b(P-k')=b(k)+a(P-k)$. Use the root in the prepared interval if present. With $\psi$ normalized in $dk$, the signed probability at fixed $P$ is the real part of
$$
 \int dk\,\psi(k)\overline{\psi(k')}\sqrt{r(k)r(P-k')|dk'/dk|}
 \,e^{-i[b(k)-a(k')]\tau}.
$$
Both amplitudes share the same on-shell complex phase. The square-root Jacobian converts between the two flux measures. The sum of signs' probabilities is the mean of the two arm rates averaged on the supplied packet. In the finite-width inverse case the plus and minus rates at delay zero are .109753 and .000118. At $\tau=\pi/.93$ they are .000125 and .109745. With equal delay priors the sign identifies the delay with **.998895 conditional accuracy** and **.109749 joint probability** per launch. At the mismatched center both delays give .059502 per sign. For the finite inverse packet a minus is no longer an impossible false alarm.

**Cost.** On each stopped branch the original load is gone and the relative coherence is converted to the tagged output. For the loaded inverse trial this spends a load on about .110 of all launches. Other branches can retain the load, including unbound A or daughter configurations. A supply of independent trials must replace or recover those source states too. Reading the sign as a classical bit discards relative output coherence. Tracing out which copy was loaded *before* comparison erases the entire timing signal. The phase resource has dimension two, while the spatial wave function and escape channels use the infinite line. This measures a relative preparation delay. It does not explain why time advances.

**Checks and scope.** Run **python3 check.py local_clock**. [Code](../simulations/local_clock.py) checks bright-block unitarity and computes principal values by subtracting $\tfrac12\cot((q-q_j)/2)/F'(q_j)$ for each detected simple root. Doubling the inner angular grid 64 to 128 and changing the outer one 257 to 503 moves sharp rates by less than $10^{-7}$. The packet check uses 48 and 191 angular points, increasing both packet quadrature orders from 8 to 13 changes rates by less than $10^{-6}$. These are convergence checks without certified errors or a global root count. Interference of degenerate collision pathways is well established, see [Gong and Brumer](https://arxiv.org/abs/1002.1438) and [Devolder, Brumer and Tscherbul](https://doi.org/10.1103/PhysRevLett.126.153403). The narrower calculation here is a local meter for the T75 pole with recoil, source leakage and a bare false positive. No priority claim.

**Next.** Generate the shared excitation from a common local source, let the two heads separate and encounter each other again, and prove a finite launch-distance and readout error bound. This test replaces the comparison gate in [T79](ramsey-motion.md) for the gap difference only. It does not yet read its independent sum setting or certify the determinant.
