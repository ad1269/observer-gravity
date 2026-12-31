# T62b · When does an equal-energy difference become a permanent record?

**P09d.8 and R1f/R3f under [A65](../assumptions/).** Take the [T62 §4](removal-sum.md) ground preparations at $u=1$, $\kappa=40$. On **any prescribed mask** of $N$ sites in $[R,2R)\times[0,R)^2$, the optimal single-snapshot error for equal priors tends to zero **if and only if**

$$
N/R^2\longrightarrow\infty .
$$

Take $R\to\infty$ and box radius $L_{\rm box}/R\to\infty$. Passive collection and a binary function of one number operator suffice. With T60's local links and deadline $T$, the equivalent condition with all reachable sites offered is $m^3/R^2\to\infty$, where $m=\min(R,\max(0,T-R+1))$. The best instantaneous transition matrix element acting in any fixed source region tends to zero. Permanent here means that a bounded local operation cannot erase the exterior distinction in this limit. No irreversibility theorem for time evolution is implied.

The operator preparation can be any normalized ground vector. Tune the scalar comparator to the same total energy in each box. Neither a difference of means nor the fixed success advantage in T62 implies this result. The field samples need not be independent.

## 1 · A one-sided bound on low-energy vectors

Use $E=E(1)$ for the operator branch, $Y=H(1)-E$ and $F=\sum_i h_i c_i$. Keep this branch separate from the comparator. The lower bound $u\Phi-E(u)\ge d_0=10^{-9}$ in T62 §3 holds throughout $1\le u\le1.01$. Indeed $E(u)\le u^2 e$, the leakage estimate uses $t(x/u^2)\le t(x)$, and the site error is $u\beta$. Divide the estimate on $f_Z$ by $u$. The only enlarged loss is the high tail, at most 1.01 times the old one since the energy bound on $w$ gains $u^2$. The remaining norm still exceeds .12.

Integrate $(E(u)/u^2)'\ge2d_0/u^3$ in finite volume, using local absolute continuity as in T62 §5. Thus $E(1+s)\ge E+(2s+s^2)(E+d_0)$ for $0<s\le.01$. In common displaced coordinates the change of Hamiltonian is $2s\,\operatorname{Re}F+s^2\sum_i h_i$. Choose fixed $s>0$ with $s\sum_i\|h_i\|\le d_0$. Every form vector $\xi$ obeys

$$
\operatorname{Re}\langle\xi,F\xi\rangle
\ge (E+d_0/2)\|\xi\|^2-\langle\xi,Y\xi\rangle/(2s).
$$

This includes nearly degenerate states. No differentiability of a bulk energy or uniform gap is required.

## 2 · Conditioning on a distant reading costs little energy

Let nonnegative weights $w$ of sum one be supported within $o(R)$ of any site $x_0$ in the collection box. Define

$$
A_w=\sum_x w_x a_x,\quad B_w=-R(A_w+A_w^\dagger)/2,\quad
K_i(y)=R\sum_x w_x[(\kappa L+y)^{-1}]_{xi},\quad K_*=\frac{R}{4\pi\kappa |x_0|}.
$$

The equation in T62 gives $-R A_w\Psi=\sum_i K_i(Y)f_i$ with $f_i=h_i c_i\Psi$ of bounded norm on the two source sites. Three kernel facts hold uniformly.

1. $K_i(0)=K_*+o(1)$ and $0\le K_i(y)\le C$ for $y\ge0$. Replacing a Dirichlet resolvent by the infinite one costs $O(R/L_{\rm box})$ by the maximum principle since the massive kernel is bounded by the massless one.
2. For any two such weights near the same $x_0$, or neighboring source sites, the two $K$ functions differ uniformly by $o(1)$. On the infinite lattice Fourier transform the two transverse directions. At longitudinal separation $n\asymp R$ the integrand apart from transverse phase is $e^{-n\theta}/(2\kappa\sinh\theta)$ with $2(\cosh\theta-1)=y/\kappa+4\sum_{j=2,3}\sin^2(p_j/2)$. One lattice difference introduces a factor bounded by $C\sinh\theta$ taking the smaller longitudinal separation. Since $\theta\ge c|p|$, integration bounds each difference by $C/R^2$, uniformly in $y$. Sum along a path of length $o(R)$.
3. $|K_i(y)-K_i(0)|\le C R\sqrt y$. Integrate the Dirichlet heat kernel against $1-e^{-ty}$. Its entries are bounded by the infinite free diagonal $C(1+t)^{-3/2}$ by killing and Fourier integration. Split at $1/y$.

First take an auxiliary cube of side $\ell=\lfloor R^{9/10}\rfloor$ near $x_0$ with weights from a nonzero smooth nonnegative bump inside the unit cube, rescaled and normalized after sampling. Then $\|w\|^2=O(\ell^{-3})$, $w^TLw=O(\ell^{-5})$. Write $B=B_w$. For smooth real compactly supported $g$, the ground double commutator gives

$$
\langle g(B)\Psi,Yg(B)\Psi\rangle
=\tfrac12\langle[g(B),[H,g(B)]]\rangle
=\frac{\kappa R^2}{4}(w^TLw)\langle |g'(B)|^2\rangle .
$$

Matter commutes with $B$. Use $[a_x,B]=-Rw_x/2$ and the product rule on oscillator Schwartz vectors, extending by the form bound. Thus the unnormalized energy cost is $O(R^2/\ell^5)=o(R^{-2})$. By fact 3 the action of $K_i(Y)$ on $g(B)^2\Psi$ can be replaced by $K_i(0)$ with norm error $O(R^2/\ell^{5/2})=o(1)$.

Pair the annihilation equation with $g(B)^2\Psi$ and take real parts. Moving the annihilator past the cutoff when symmetrizing costs at most $C R^2\|w\|^2=o(1)$ by the same commutator. The force commutes with the cutoff. Hence

$$
\langle g(B)^2 B\rangle
= K_*\operatorname{Re}\langle g(B)\Psi,Fg(B)\Psi\rangle+o(1)
\ge K_*(E+d_0/2)\langle g(B)^2\rangle-o(1).
$$

Take $0\le g\le1$ equal to one near $K_*E$, supported within radius $K_*d_0/4$. This family has uniformly bounded derivatives since $K_*$ stays bounded away from zero. The left side is at most $K_*(E+d_0/4)\langle g(B)^2\rangle$. Therefore the probability of this effect vanishes. In the scalar branch the field is coherent with mean reading $K_*E+o(1)$ and variance $R^2\|w\|^2/4=o(1)$. Its probability tends to one. The same argument with limiting energy as center covers the fixed asymptotically matched comparator.

## 3 · Arbitrary masks and a number-only bit

If $N/R^2\to\infty$, partition the collection box into $k^3$ nearly equal cubes, $k=\lfloor(N/R^2)^{1/6}\rfloor$. The fullest has $n\ge N/k^3\gg R^2$ sampled sites in diameter $o(R)$. Let $x_0$ lie in this cube. Only its sampled sites are used in the actual measurement. Use uniform weights $v$ there. Fact 2 and the annihilation equation give $R\|(A_v-A_w)\Psi\|=o(1)$ in either preparation. For the adjoint the squared norm after scaling adds $R^2\|v-w\|^2=o(1)$. The two quadratures commute, so the Lipschitz bound in their joint spectral measure transfers the §2 probabilities to $B_v$.

Collect the mode $b_*=\sum_x c_x/\sqrt n$ over those samples by the passive tree in [T60](deadline.md). Consider the coherent-state measurement with density $|z\rangle\langle z|/\pi$ in the complex plane. Use the effect with response

$$
g\!\left(R(1-|z|/\sqrt n)\right)^2 .
$$

This is diagonal in number after angular integration. It requires just a binary randomized function of number. To see the readout error, its real coordinate has the quadrature law of $(b_*+b_*^\dagger)/2$ convolved with Gaussian noise of variance $1/4$ by integrating the coherent Gaussian wave functions over the imaginary coordinate. Thus using the real part in place of the radius adds vanishing scaled noise. Also

$$
\mathbb E|z-\sqrt n|^2=1+\|(b_*-\sqrt n)\Psi\|^2=O(1+n/R^2)
$$

by the one-site norm estimate in T62 §4. The event $\operatorname{Re}z<\sqrt n/2$ has vanishing probability. Off that event the difference between radius and real part is at most $2|\operatorname{Im}z|^2/\sqrt n$. Its scaled contribution is $O(R/n+1/R)=o(1)$. Thus the radial bit has the same limiting success. It needs no external phase measurement, but uses the coherent background and known comparator calibration.

## 4 · Why a bounded multiple of the area cannot suffice

Take a subsequence with $N\le C R^2$. Give every measured site a distinct unobserved partner within $O(R^{9/10})$, possible by partitioning into cubes of that scale with more than $2N$ sites each. In the proof displace both preparations by the scalar comparator profile on all these sites, so the scalar state becomes vacuum there. Write $d_x=c_x-\langle c_x\rangle_{\rm scalar}$. The norm $\|d_x\Psi\|$ is $O(1/R)$ for the operator state. Fact 2 applied to two point weights gives $\|(d_x-d_y)\Psi\|=o(1/R)$ uniformly within each pair, using the same estimate for differences of scalar means.

Rotate each pair into its symmetric and antisymmetric modes. Total expected antisymmetric number is $o(1)$, whereas total symmetric number is $O(1)$. Project all antisymmetric modes to vacuum and normalize. This changes the vector by $o(1)$ and leaves the symmetric number bounded in expectation since it commutes with the projection. Undo the rotations and discard the partners. This is half transmission into each measured port with vacuum at the other input. The probability that all measured modes are vacuum is now $\langle 2^{-\hat N_{\rm sym}}\rangle\ge2^{-\langle\hat N_{\rm sym}\rangle}$ by the binomial splitting law and Jensen's inequality. The probability stays bounded away from zero in the original displaced operator state. Its trace distance to vacuum cannot tend to one, even with unrestricted joint detection.

The returning mask in T60 contains a cube of side at least $m/3$ when $m>0$ and is contained in a cube of side $m$. This proves the deadline criterion. With whole swaps of selected sites, the same proof requires and suffices with mean capture budget $W/R^2\to\infty$ **and** $m^3/R^2\to\infty$ since each swap costs order one. Hard battery ceilings, disturbance during sequential capture and preparation costs remain open.

## 5 · A local change cannot erase the record

For pure preparations $\Psi,\Xi$ and any contraction $U$ supported away from the selected detector sites, let $P$ be the distant bit effect accepting $\Xi$. Splitting the matrix element with $P+(1-P)$ and commuting the square roots through $U$ gives

$$
|\langle\Xi,U\Psi\rangle|
\le\sqrt{p_\Xi p_\Psi}+\sqrt{(1-p_\Xi)(1-p_\Psi)}\ \longrightarrow\ 0 .
$$

This is uniform in the local operation. It includes a branch-changing operator on a common source register. Arbitrary long-range control and success conditioned on vanishing postselection probability require separate analysis. The result **does not** impose a physical law requiring equal-energy alternatives to be coherently convertible. It states the cost of violating such a premise in this particular medium.

## 6 · A time bound for controlled conversion

Strengthen the test from an instantaneous matrix element to actual evolution. Use a finite controller that selects positive loads on a fixed cluster with uniformly bounded norms, with bounded label-only controls and total energy that bounds $\langle\kappa a^\dagger L a\rangle$ uniformly throughout the evolution. A time-independent controller with bounded initial energy and bounded negative terms suffices. There is no detector acting during preparation. The target is the full dressed state, not a bare label. Then nonvanishing transition amplitude from the scalar to the operator branch requires time at least of order $L_{\rm box}^2$.

First use the smooth test in §2 on a full cube of side $R$ rather than $R^{9/10}$. In that proof use $K_*=\sum_x w_x R/(4\pi\kappa |x|)$, still bounded above and below. Facts 1 and 3 hold by averaging, and only the neighboring-source comparison of fact 2 is required. Therefore the bit still distinguishes the two states. The smooth weights also obey $\|(1+R^2 L)^2 w\|=O(R^{-3/2})$ by finite differences. For every site $i$ and time $t$,

$$
|\langle w,e^{-it\kappa L}\delta_i\rangle|
\le \|(1+R^2 L)^2 w\|\ \|(1+R^2 L)^{-2}\delta_i\|
=O(R^{-3}).
$$

For the last factor integrate the diagonal heat kernel against $s^3 e^{-s}/6$ at time $sR^2$ to get squared norm $O(R^{-3})$.

Let $\alpha$ be the scalar initial coherent amplitude of $a$. In Heisenberg coordinates $a(t)-\alpha$ satisfies the free linear equation with forcing $\kappa L\alpha+(h_i c_i)(t)$ supported in its **site index** on the cluster. The components on the initial vector have bounded norm by the site estimate of T62 §3 and the assumed energy budget. The homogeneous solution annihilates the initial vector. Duhamel integration and the last display give

$$
\|(A_w(t)-w^T\alpha)\Psi_{\rm initial}\|\le C t/R^3 .
$$

For the adjoint add at most $\|w\|$ by the canonical commutator. Thus the distant quadrature stays within root-mean-square error $O(t/R^2+R^{-1/2})$ of its scalar mean. For $t=o(R^2)$ the evolved state passes the scalar bit with probability tending to one, forcing zero limiting amplitude on the operator target by §5's probability inequality with the identity. If $t=o(L_{\rm box}^2)$ along a subsequence, choose $1+\sqrt t\ll R\ll L_{\rm box}$ there, a contradiction to success bounded below. This proves the claimed necessary time scale. It supplies neither an upper bound nor a causal speed. The controller may change a bare local bit much faster.

**Evidence and scope.** Analytic proof using the finite-volume bound in [T62](removal-sum.md). The four-site check there illustrates finite contrast only. No large-volume numerical extrapolation or Lean verification is claimed. The infrared issue has precedents in [Hirokawa](https://arxiv.org/abs/math-ph/0211051). The additional calculation here combines a one-sided variational inequality, conditional energy and a sharp mask-size test for this pair. Independent replication remains open. The threshold counts sites for one binary discrimination in a supplied three-dimensional lattice. It gives no black-hole entropy, spacetime horizon or dimension selection.
