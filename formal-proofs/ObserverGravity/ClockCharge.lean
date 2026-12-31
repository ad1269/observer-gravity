import Std

/-! T52. Cleared responses on spectral levels. Connected comparisons
force a common affine charge law, including its four-level interaction
contrast. A sign-even energy has vanishing odd central three-way contrast.
The quantum derivation and passage to derivatives are outside this file. -/
namespace ObserverGravity.ClockCharge

variable {S : Type} (E q : S → Int) (k : Int)
def calibrated (a b : S) : Prop := q b - q a = k * (E b - E a)

inductive Chain (edge : S → S → Prop) : S → S → Prop where
  | nil (a) : Chain edge a a
  | step {a b c} : Chain edge a b → edge b c → Chain edge a c

theorem affine {edge : S → S → Prop} (test : ∀ a b, edge a b → calibrated E q k a b)
    (root : S) (conn : ∀ x, Chain edge root x) (s : S) :
    q s - k * E s = q root - k * E root := by
  have aux {a b : S} (h : Chain edge a b) : q b - k * E b = q a - k * E a := by
    induction h with
    | nil => rfl
    | step _ e ih =>
      have t := test _ _ e
      unfold calibrated at t
      rw [Int.mul_sub] at t
      omega
  exact aux (conn s)

def mixed (v : S → Int) (a b c d : S) := v d - v c - (v b - v a)

theorem interaction (a b c d : S)
    (l : calibrated E q k a b) (r : calibrated E q k c d) :
    mixed q a b c d = k * mixed E a b c d := by
  unfold calibrated at l r
  unfold mixed
  rw [l, r, Int.mul_sub k (E d - E c)]

theorem nonadditive (a b c d : S)
    (l : calibrated E q k a b) (r : calibrated E q k c d)
    (nz : k ≠ 0) (binding : mixed E a b c d ≠ 0) :
    mixed q a b c d ≠ 0 := by
  rw [interaction E q k a b c d l r]
  exact Int.mul_ne_zero nz binding

def contrast (v : Int → Int → Int → Int) (x y z : Int) :=
  (v x y z - v x y (-z)) - (v x (-y) z - v x (-y) (-z))
  - (v (-x) y z - v (-x) y (-z)) + (v (-x) (-y) z - v (-x) (-y) (-z))

theorem parity (v : Int → Int → Int → Int)
    (symm : ∀ x y z, v (-x) (-y) (-z) = v x y z) (x y z : Int) :
    contrast v x y z = 0 := by
  have a := symm x y z
  have b := symm x y (-z)
  have c := symm x (-y) z
  have d := symm x (-y) (-z)
  simp only [Int.neg_neg] at b c d
  unfold contrast
  omega

#print axioms affine
#print axioms interaction
#print axioms nonadditive
#print axioms parity
end ObserverGravity.ClockCharge

namespace ObserverGravity.ClockCharge
/-- After removing the common two-propagator factor, matching a
remote comparison of binding to the isolated calibration has one
solution on the cleared grid. -/
theorem feedback (a b d : Int) (nz : b ≠ 0) :
    a * (b*b*d) = (b*b)*(b*b) ↔ a*d = b*b := by
  rw [Int.mul_left_comm a (b*b)]
  constructor
  · intro h
    exact Int.eq_of_mul_eq_mul_left (Int.mul_ne_zero nz nz) h
  · intro h
    rw [h]
#print axioms feedback
end ObserverGravity.ClockCharge
