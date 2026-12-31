# T41b · How many clocks can share one pair?

**R1/R3 to R2 · [A44](../assumptions/).** Fix two qubits $B,C$ and $m\ge2$ distinct outer qubits $A_i$. Require each ordered triple $A_iBC$ to have exactly the same $\rho_h$ of [T39](modular-route.md). The question is existence of **one** positive trace-one state with these marginals. The full state can be mixed and need not initially be symmetric. This is a marginal problem for a pair shared by many observers. No graph of physical locations is assumed. [T41](modular-gluing.md) also covers two opposite signs.

Put $d=-\tanh(h/2)$, $r=d^2$, $s=(1+r)/4$, $t=1-s$ and $\alpha=m/(m+2)$. Thus $d$ is mean chirality and $s$ is the singlet probability of each specified pair.

**Exact criterion.** A joint state exists if and only if

$$
\boxed{12\alpha^2r\le(1+r)(3-r-4\alpha r).}
$$

For $m=2$ this is $r^2+r\le1$. For arbitrarily many copies it becomes $r\le1/5$, or $\cosh h\le3/2$. For example $r=1/2$ allows exactly two outer qubits at most. There is no finite upper bound at low enough contrast. A fixed orientation also matters. Using the opposite sign on one outer qubit can evade the two-copy bound.

## 1 · Necessity

Write $j=m/2$, $\mathbf J=\sum_i\mathbf S_{A_i}$ and $\mathbf S=\boldsymbol\sigma/2$. Two linear tests determined by the prescribed triples are

$$
X=\mathbf J\cdot(\mathbf S_B+\mathbf S_C),\qquad
L=\sum_i D_{A_iBC}=\frac4{\sqrt3}\mathbf J\cdot(\mathbf S_B\times\mathbf S_C),
\qquad \langle X\rangle=-jr,\quad \langle L\rangle=md .
$$

Indeed each outer-middle spin dot product is $1/4-s=-r/4$. The cross product follows by multiplying the two swaps.

Decompose the outer spin into irreducibles of spin $\ell\le j$, allowing repetitions. Let $M$ be the central singlet projector and let $P$ select central triplet with combined spin exactly $\ell$ in each outer block (empty if $\ell=0$). Write $p=\langle P\rangle$. On the triplet the possible combined spins $\ell-1,\ell,\ell+1$ give $X$ eigenvalues $-(\ell+1),-1,\ell$ where allowed. On the central singlet $X=0$. Consequently

$$
-(j+1)t+jp\le-jr\le jt-(j+1)p .
$$

$L$ preserves outer and combined spin, and flips central exchange parity. It only connects $M$ to $P$. On the singlet $M L^2 M=4\mathbf J^2 M/3$. To check the factor, the three components of $\mathbf S_B\times\mathbf S_C$ send the normalized singlet to orthogonal triplets of norm $1/2$ by Pauli multiplication. Thus $\|PLM\|\le a=\sqrt{4j(j+1)/3}$. Cauchy gives $m|d|\le 2a\sqrt{sp}$. Collecting the inequalities,

$$
3\alpha r\le4sp,\qquad \alpha p\le t-\alpha r,\qquad p\le\alpha(t+r).
$$

The first two imply the boxed criterion. At $p=3\alpha r/(4s)$ the last inequality follows from $t+r=3s$ and $4s^2-r=(2s-1)^2$.

## 2 · Sufficiency

Restrict the outer qubits to their symmetric spin $j$ space. Now $M$ and $P$ each have rank $2j+1$ and $L^2=a^2(M+P)$ because the singlet-to-triplet block is a scaled isometry between equal ranks. Write $T_-,T_+$ for the remaining triplet projectors of spin $j-1,j+1$. Set

$$
p=\frac{3\alpha r}{4s},\qquad
q=\frac{j(t+r)-(j+1)p}{2j+1},\qquad z=t-p-q.
$$

The two upper bounds on $p$ are precisely $q,z\ge0$. Take

$$
\Omega=\frac{sM+pP+mdL/(2a^2)}{2j+1}
+\frac{qT_-}{2j-1}+\frac{zT_+}{2j+3}.
$$

The coupled block is positive since $sp=(md/(2a))^2$. The trace is one, and direct evaluation gives the required $s,\langle X\rangle,\langle L\rangle$. Every outer factor is equivalent. The state is invariant under simultaneous spin rotations and under swapping $B,C$ followed by complex conjugation in the spin basis. The latter exchanges the two outer-middle pair expectations because $L$ changes sign under either operation separately.

These scalar tests fix each marginal. Indeed the invariant Hermitian operators on three qubits have real dimension five from the spin multiplicities one and two. Identity, the three pair swaps and $D$ are independent (expand in Pauli strings). Their means are fixed by the trace, the three pair correlations and the chirality. This proves that the proposed state has the actual required marginals, including all coherences.

## 3 · An infinite family and a limit on the binary clock

Taking $\alpha\uparrow1$ in the criterion gives $(1-5r)(3+r)\ge0$. There is also a **consistent** construction for every $m$ in this limit. Before averaging over common rotations, take every outer qubit spin-up. On $BC$ use a singlet and a zero-magnetic-number triplet with unnormalized coherent vector
$\sqrt{s}|S\rangle+i\sqrt{p}|T_0\rangle$, $p=3r/(4s)$, $|S\rangle=(|01\rangle-|10\rangle)/\sqrt2$.
Add incoherent populations $(t-p-r)/2$ and $(t-p+r)/2$ on $00$ and $11$. These are nonnegative precisely in the allowed limit. Directly $\langle S_B^z+S_C^z\rangle=-r$ and $\langle D_{A_iBC}\rangle=-2\sqrt{sp/3}=d$ for $h\ge0$. Reverse the phase for negative $h$. Averaging by the same spin rotation on every factor fixes the triple by the previous argument. Removing any outer qubit gives the smaller construction.

In terms of the conditional binary prediction probability of T39,

$$
P_2=\frac12+\frac{\sqrt{3r}}{3+r}.
$$

It increases on $[0,1]$. Arbitrary same-orientation sharing requires $P_2\le1/2+\sqrt{15}/16$ (about 74.2% on accepted trials). This is an operational tradeoff **within the aligned family**. It does not constrain arbitrary clocks. Below the threshold even a mixture of uncorrelated outer spins conditioned on a common orientation suffices. Above it, adding observers around one pair uses a limited quantum correlation. This bounds an incidence count in a specified motif. It does not choose a manifold, a coordination number for all models or three dimensions.

## 4 · Checks and literature

[modular_degree.py](../simulations/modular_degree.py) uses the collective spin matrix of dimension $m+1$. For $m=2,3,4,5,8,16,32$ it checks the coupling blocks, positivity at and below the boundary and loss of positivity of this candidate just above it. It reconstructs the three-qubit marginal via the first collective moments and checks the limiting construction using six signed directions (enough for the axially symmetric triple through third moments). [ModularDegree.lean](../formal-proofs/ObserverGravity/ModularDegree.lean) verifies the rational feasibility elimination and the two endpoint tests. Necessity in unrestricted spin sectors and existence of the quantum states are analytic arguments.

[Eggeling and Werner](https://arxiv.org/abs/quant-ph/0010096) analyze invariant three-party states and separability across cuts. Infinite extension lies in that established setting. [Johnson and Viola](https://arxiv.org/abs/1305.1342) and [Jakab, Solymos and Zimborás](https://arxiv.org/abs/2208.13743) address Werner-state compatibility and extensions. The specific finite question here fixes **triples**, including handed coherence. The finite threshold and its clock interpretation warrant independent review. No priority claim.
