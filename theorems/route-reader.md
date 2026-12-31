# T48 · A route is an event if it leaves a readable difference

**R1c and R3c under [A51](../assumptions/).** On the two-clock diamond of [T46](record-brackets.md), let the public tapes agree on both paths. Can a separate excitation move without making the schedule observable? The answer depends on later readers. Two binary tests suffice to remove the ambiguity on a two-site marker for all input states. A separate recorded event allows real transport at fixed original readings. It cannot fix the reverse mixed bracket.

## 1 · Delayed comparison

Let the two arms act by unitaries $A,B$ on one excitation shared between two sites. For every input density matrix, a later effect $E$ has the same statistics iff $W=AB^\dagger$ commutes with $E$. The accessible effects include the pullbacks of all allowed later protocols. Trace duality gives necessity. Identical probabilities for one prepared state would be weaker.

* With public tape only, any $W$ works. A local occupation copy into a blank bit adds $P=(I+Z)/2$, so $W$ must be diagonal. A SWAP of a localized marker is detected perfectly.
* Apply a balanced number-preserving mixer $(X+Z)/\sqrt2$ before the copy. The additional effect is $(I+X)/2$. The joint commutant on the marker is scalar. With equal additional hidden multiplicities the answer is $I_2\otimes V$. A phase flip on the equal superposition is invisible to occupation alone and perfectly visible with the mixer. This costs coherent exchange and a phase reference within the degenerate excitation sector.
* Up to phase write $W=aI+i(xX+yY+zZ)$ with real unit four-vector. The squared worst-input probability gaps are $\delta_Z^2=x^2+y^2$ and $\delta_X^2=y^2+z^2$ by squaring the effect commutators. Allowing any binary measurement gives $\delta_{\rm all}^2=x^2+y^2+z^2$, since the smallest possible absolute pure-state overlap is $|a|$. Thus $\delta_{\rm all}\le\sqrt2\max(\delta_Z,\delta_X)$, sharp for $y=0,|x|=|z|$. For one fixed pure preparation the three squared Pauli probability gaps sum to one minus squared overlap by Bloch coordinates.

A relative scalar phase is invisible in separate runs, yet can be visible when paths recombine. This distinction is familiar from [which-way information](https://doi.org/10.1103/PhysRevLett.77.2154).

## 2 · Two lags exclude cancellation

Allow a positive strength for each raise and an arbitrary unitary acting on the data. Keep the adjoint lowering. Include arbitrary cut-preserving additions in the site generators $Q_i$. Use $C=[Q_i,Q_j]$, $H=\sum Q_i$ and the flat cut $F$ as in T46. Write $aA,bB$ for the products from $F$ along $ji,ij$ respectively, including strengths. Here $a,b$ are path strengths.

From $F-e_j$ to $F+e_i+e_j$, strip the forced first $j$ raise by preparing the corresponding inverse image and dividing by its strength. Repeat with $i$ lagging. The two blocks of $[C,H]$ are

$$
L_j=2bB-aA,\qquad L_i=bB-2aA.
$$

The height gain three requires three raises. For the first input only $jji,jij$ survive, with coefficients $-1,2$ including the three hop signs. For the other only $iij,iji$ survive with coefficients $1,-2$. These entries come entirely from $[C,Q_j]$ and $[C,Q_i]$ respectively. A weighted sum of edge brackets simply multiplies the selected entries by the corresponding weight. This isolates the reverse uniform test and compares the two individual mixed profiles without an intermediate projection. A cut-preserving term cannot contribute.

For any unit vector $\psi$ at $F$, direct expansion gives

$$
\|L_j\psi\|^2+\|L_i\psi\|^2
=a^2+b^2+4\|(aA-bB)\psi\|^2.
$$

Even arbitrary relative phases and positive retuning cannot make both vanish. At unit strengths each squared norm is $1+2\|(A-B)\psi\|^2$. A delayed total variation signal $\delta$ implies the lower bound $5-4\sqrt{1-\delta^2}$ by the pure-state trace distance. The identity, localized SWAP and relative minus sign give 1, 5 and 9. These are strong tests on prepared sectors. Weak continuum closure and terms that change more than one clock are outside the obstruction.

## 3 · Change the physical event

Keep both old clocks fixed. Add a runner with three positions, a compensating battery with levels $2-h$, route bit $r$, right occupation $m$, parity bit $p$ and blank right record $o$. The first gate XORs $r$ into $m,p$, conserving the one excitation and $(-1)^{m+p}$. The second XORs $m$ into $o$. Starting at $(r,0,0,0)$ the final data are $(r,r,r,r)$. The route is now a physical input with a readable consequence.

For forward gate-labeled shift $T$ use $J(2I-T-T^\dagger)$ with $J>0$. A cut-controlled basis change gives the ordinary three-site chain, so the ready spectrum is $J(2-\sqrt2),2J,J(2+\sqrt2)$ with probabilities $1/4,1/2,1/4$ for either input. The final probability is $\sin^4(Jt/\sqrt2)$, one at $t=\pi/(\sqrt2 J)$, and every completed branch has the right bit. The bare cost is $2\epsilon$ in clock plus battery and the carrier gap, with other bits degenerate. The ready interaction mean is $2J$. Reset and durable storage are extra. The parity compensation is discrete. It supplies no continuous momentum balance. Mixing the encoded marker coherently may require access to the compensator.

**Verification.** [Python](../simulations/route_reader.py), **python check.py route_reader**, checks the exact 48-state runner, symbolic reader identities and 50 signed lag products, including cut-preserving terms. [Lean](../formal-proofs/ObserverGravity/RouteReader.lean) checks the block commutant and cleared scalar lag identities. Probability bounds, the runner and the support reduction are analytic. No claim of a gravitational displacement algebra.
