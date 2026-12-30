# Lean 4

Run `lake build` here using Lean 4.19.0 and Std. The build prints the axioms of each statement.

| Declaration | Verified content | Boundary |
|---|---|---|
| hiddenEnergy | Equal records with unequal energy rule out an exact decoder | Arbitrary functions, no metric |
| recover | Constancy on fibers implies recovery for a surjection | Classical choice, no efficient algorithm |
| commutingLift | Commuting physical actions force commuting logical actions under an injective intertwiner | No norm or leakage estimate |
| midpointBound | Integer price inequality from two accounting premises | The cut geometry premises remain external |
| [Port](ObserverGravity/Port.lean) | selection, historyBlind, copyControl, sharpGap, noDecoder | Integer two-bit model. Entry balance on both spectator blocks, scalar zero laws, finite sums and free phases. Includes every final apparatus effect. The gap is proved on basis fibers. |
| [Ladder](ObserverGravity/Ladder.lean) | directFlip, tightShell, exactGap, exactShellGap | Integer signs and shell arithmetic. Visibility is between direct and shell flips. Reduction from quantum records is external. |
| [Excursion](ObserverGravity/Excursion.lean) | firstExit, sharedShift, band | Integer cumulative shifts and spectral fibers. The operator norm-test implication is an explicit premise. |

In the P01 axiom report from Lean 4.19.0, copyControl has none.
selection, sharpGap, tightShell, signBound, signMatch, signDiff and
exactGap use propext and Quot.sound. The remaining printed new
declarations additionally use Classical.choice. These proofs do not
formalize the quantum algebra, the general minimax bound, T10 or
the proposed P02 leakage estimate.
