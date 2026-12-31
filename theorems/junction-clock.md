# T76 · A stopped clock and five marked contacts

**R1j and R3j under [A79](../assumptions/).** Give the [T75](mobile-junction.md) head an independent quantum clock. Can one launch leave a usable delay bit and the same contact count for unequal-speed carriers even when one becomes two? Yes, conditionally in a finite simulation. The common count requires the head to participate in transport. The clock changes the collision. Neither the arrival time nor the distance is exact on arbitrary inputs.

## 1 · A clock that pays for stopping

Add a qubit of the head with Hamiltonian $(1-c)\omega Z$. Its two branches $n=\pm1$ shift the incident head energy by $n\omega$. Start in an equal coherent superposition. The conversion stops the oscillator without an external pulse. The inverse conversion restarts it. The Hamiltonian is constant, with no clock shared by the source. Subtracting $n\omega$ from both channels within branch $n$ leaves effective gap $\Delta-n\omega$. Retain the subtracted phase when combining the branches. Total energy is conserved including the contact, recoil and clock. The clock has spectral width $2\omega$ when running and zero when stopped. At $\Delta=1/4,\ \omega=\pi/12$ the upper branch **supplies** about 0.01180 net internal energy on splitting. The other absorbs about 0.51180. A deterministic gap meter that also preserved the phase of the energy source would require another resource.

A fixed binary readout can be written at the event itself. Choose the desired basis of the stopped qubit before launch. Embed each basis vector into itself times a distinct degenerate memory bit. Replace the forward contact on the clock by that isometry and use its adjoint in reverse. Let pair hops act as identity on that code. In the incident channel the blank memory is invariant between collisions. This is exactly the original dynamics conjugated by an isometry on the accessible subspace. It costs one blank bit and a calibrated contact of the same norm. Recombination **unwrites** the event. Reading a branch prematurely or allowing an exterior copy that does not uncompute changes the dynamics. With the head still in level 0 there is no time certificate, even for a reflected packet. A surviving split is the success flag, not a count of how often the system visited the head.

**Exact delay test in scattering.** Let $K$ and $L$ be the free mechanical generators on the single and pair channels including head motion, with $\Delta$ in $L$. Let $B_n$ map incoming singles to outgoing pairs in clock branch $n$. Time-independent scattering intertwines $K+n\omega$ and $L$. Thus a delayed free input satisfies
$$
 B_n e^{iK\delta}\psi=e^{-in\omega\delta}e^{iL\delta}B_n\psi .
$$
Given a split, the clock's minus-plus coherence rotates by $2\omega\delta$ with visibility
$$
 v=\frac{2|\langle B_+\psi,B_-\psi\rangle|}
 {\|B_+\psi\|^2+\|B_-\psi\|^2}\le1.
$$
Tracing over mechanics removes the common evolution. With equal priors at delays 0 and $\delta$, optimum conditional accuracy is $(1+v|\sin\omega\delta|)/2$ by the two eigenvalues of the difference of clock states. This is a window of length $\pi/\omega$, with aliases thereafter. If the incident mechanical energy support is an interval narrower than $2\omega$, the two shifted output intervals are disjoint and $v=0$. Thus even a perfectly coherent clock can learn **nothing** about this delay. The clock needs energy bandwidth in the incident state. This argument uses free asymptotic delays, not assigned classical paths through an interaction.

At finite time an exact absorbing record is impossible in the finite closed box. A fixed readout probability is a finite exponential sum. An exact plateau on any nonempty time interval continues to time zero. For an approximate plateau the unnormalized pair component $b(t)$ obeys
$$
 \|b(T)-e^{-iL(T-t)}b(t)\|\le \int_t^T \|V_{ps}a(s)\|\,ds
$$
by variation of constants with $a$ the single component. This applies also to a late return. A true bound eigenstate in T75 stores energy indefinitely. A superposition with continuum support can give a transient local signal. For example an initially co-located pair and excited head has re-emission probability $g^2t^2+O(t^4)$ into the single channel for a real basis preparation, directly from the contact matrix element. Counting the early flag as permanent would fail. No spontaneous decay of an exact eigenstate is assumed.

## 2 · Which object keeps the distance bit?

Attach a blank degenerate two-state memory to each selected physical edge. Replace each carrier hopping by hopping times a local bit flip on that edge, in either direction. Do the same for the head **only when excited**. Internal waits and conversions do nothing to these memories. The coupling changes no absolute hopping strengths. The apparatus supplies these edges and the distinction between motion and a local change.

On a tree delete one marked edge and let $p(x)$ be the side bit. Define a configuration bit
$$
 F=\bigoplus_{\text{carriers }a}p(x_a)\ \oplus\ c\,p(X).
$$
Every hop toggles $F$ exactly when that memory flips. At a conversion all three legs meet at $X$. The two daughters cancel and the newly charged head replaces the parent's bit. The inverse also works. In fact, for a split from $c$ to $c'$ the rule holds iff $c\ne c'$ or $p(X)=0$. This is the mod-two version of the hidden count in T75. The opposite-flip repair retains it even after removing the real offset. The proof extends to arbitrary occupations by adding the spectator terms.

If the initial support is in a common bit sector $F_0$, the recorded bit is exactly $F_0\oplus F_{\rm final}$, and similarly for every selected edge. Appending these bits to each basis state defines an isometry $W$ with $H_{\rm marked}W=WH$. Consequently all endpoint and clock probabilities below can be computed in the smaller space. Indistinguishable paths to a given configuration still interfere. Tracing the bits dephases configurations with different marks. An incident superposition spanning different initial marks needs a correlated preparation or a restricted launch interval. [contact_marks.py](../simulations/contact_marks.py) checks a literal 24-state dilation and the failure on omitting excited head marks. [Lean](../formal-proofs/ObserverGravity/Junction.lean) checks the path identity.

When all charged endpoints emerge beyond the selected interval and the single input began before it, each edge fires. Counting active memories recovers the number of marked contacts. The same hardware measures either carrier or a split. No unique daughter's path, elapsed length including backtracks or metric in meters follows. Unequal endpoints can cancel in parity. A wait changes no mark. On a cycle the edge may not separate the graph. A balanced two-arm interferometer with one orthogonal path mark has dark-port probability $1/2$ instead of zero. Even on one edge an unchanged-controller split at one end and fusion at the other permits one crossing versus two at identical endpoints. No unmarked vertex can repair that discrepancy for an arbitrary switch. See [T71](nested-clock.md) for a different protocol using one traveling bit over repeated launches.

## 3 · Combined experiment

[junction_clock.py](../simulations/junction_clock.py) puts the same mobile Hamiltonian in open boxes. The head is in its lowest standing wave on $[-5,5]$. Carriers use $[-R,R]$. Mark the five links from $-7$ to $-2$. Prepare a single A or C with amplitude proportional to $\exp[-(x+16)^2/(4\cdot2.3^2)+i\pi x/2]$. Use equal priors. For the late packet apply inverse **free** evolution of six time units in preparation. The head is stationary up to phase. Restrict both packets to $x\le-7$ and normalize. Discarded squared norm is below $1.58\times10^{-5}$. This supplies two initial conditions at a common preparation epoch. No synchronized pulse drives the subsequent experiment. We infer relative delay. Set $\omega=\pi/12$ for a half-turn in six units.

At inspection time $T$ accept a stopped record on $c=1$. For joint certification require both daughters and the excited head at $x\ge-2$ as well. That selection requires access to endpoints. The table uses separately optimized binary readout bases for the two acceptance rules. For unnormalized early and late clock matrices $e,f$ on the event the yield is $\mathrm{tr}(e+f)/2$ and the conditional accuracy is $1/2+\|e-f\|_1/[2\,\mathrm{tr}(e+f)]$. Use the sign of $e-f$ as a **precalibrated** analyzer. The next control fixes a single analyzer across carriers.

| Carrier | $\Delta$ | $R,T$ | Split yield | Accuracy given split | Split and correct per launch | Joint yield | Accuracy given joint |
|---|---:|---:|---:|---:|---:|---:|---:|
| C | 0.25 | 55, 19 | .33875 | .90211 | .30560 | .11806 | .90696 |
| C | 0.25 | 63, 22 | .33847 | .90228 | .30539 | .10270 | .90695 |
| A | 0.25 | 63, 24 | .12823 | .69432 | .08904 | .08069 | .73684 |
| C | 1.40 | 55, 19 | .10474 | .85335 | .08938 | .06561 | .88390 |

**Keep one analyzer.** Fix the row-one split analyzer before any launch. Its joint accuracy is .89547 there, giving a correct joint record on .10572 of all launches. At matched $R=63,T=24,\Delta=1/4$ its split accuracies are .90233 on C and **.35680** on A. The joint accuracies are .90244 and .30191. It can systematically mislabel the slower packet, even though both species use the very same five marks. This is a control for inferring the **launch** label from a stopped clock. The propagation times differ and the analyzer is phase periodic. This does not rule out a better shared decoder or imply a change of fundamental time.

Every joint event certifies five flips under the specified initialization. The two maximum carrier speeds are 1.5 and 2.5. Increasing only the controller gap changes early C fringe phase from $-2.85884$ to $-2.78034$ radians at fixed radius and time. On the same local phase branch this is a shift of about 0.150 time units, with **no change** in certified contact count. Postselection changes the sample too. This is not a freely propagating ray delay.

**Failures and disturbance.** For early C in row one the single probabilities at $x\le-7$, $x\ge-2$ and in between are .14848, .51298 and .00012. For late C they are .13895, .51370 and .00826. These are finite spatial bins. Late A retains .07201 in the middle. Every single outcome is a timing failure. At $T=19$ the early C split probability changes only from .34450 to .33842 when the clock is attached, yet the squared fidelity with the pure clock-off mechanical state after dropping the clock is just .11481. Both arms include the same edge memories. The control removes the timing probe only, leaving the energetic head in place. Fidelity is sensitive to the relative phase between split and single. At $T=22$ it is .27635. Rates alone miss this disturbance.

**Resources.** One mobile two-level controller, one clock qubit with a ready phase, optionally a blank binary memory, and five blank link bits. The time unit, source envelope, initial phase, prior, readout window, walls and inspection of separated endpoints are external resources. Reuse must clear the stored gap, restore the clock's energy distribution and coherence, and return the head and carriers or supply replacements. Inverse evolution erases the record. Reset retaining two orthogonal outcomes elsewhere needs at least two orthogonal output states for that information. No cyclic autonomous refresh, free entropy disposal or universal energy meter has been constructed.

**Checks.** The largest branch has $11(127+127^2)=178816$ basis states. Chebyshev propagation uses a Gershgorin enclosure and order $\lfloor1.6z\rfloor+45$ for half-width times time $z$. The absolute Bessel tail is bounded by twice the tail of $(z/2)^n/n!$, below $4\exp(-38)$ by the ratio test. This excludes floating-point error. Norm and energy residuals are checked at $2\times10^{-11}$ and $2\times10^{-10}$. Repeating row one at radius 63 leaves split yield and accuracy unchanged to six digits. Varying the inspection time changes the joint event. These finite-volume checks are separate from T75's infinite-line proof.

[Salecker–Wigner–Peres scattering clocks](https://arxiv.org/abs/1108.3037), [T70](moving-cut.md) and T71 motivate the controls. The specific claim concerns conditional delay covariance, the bandwidth obstruction and the parity cost of recoil on one device. It does not derive the clock, the partition or spacetime.
