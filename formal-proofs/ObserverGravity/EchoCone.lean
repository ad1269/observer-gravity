import Std

/-!
Two straight signal fronts on an integer velocity grid. The echo statistic
is cross-multiplied, so the tests apply to rational data after a common
rescaling. Clock calibration, ray propagation and measurement errors
before clearing denominators are physical inputs outside this module.
-/
namespace ObserverGravity.EchoCone

structure Front where
  left : Int
  right : Int
deriving DecidableEq

def inside (a : Front) (u : Int) := a.left < u ∧ u < a.right

def P (a : Front) (x : Int) := (a.right - x) * (x - a.left)
def slope (a : Front) (u v : Int) := a.left + a.right - u - v
def residual (a b : Front) (u v : Int) := P a u * P b v - P b u * P a v

/-- Cross-multiplying the two mixed echo orders for u < v. -/
theorem echo (a b : Front) (u v : Int) :
    ((a.right-u)*(v-b.left))*((u-a.left)*(b.right-v)) -
    ((v-a.left)*(b.right-u))*((a.right-v)*(u-b.left)) = residual a b u v := by
  simp only [residual, P, Int.mul_comm, Int.mul_assoc, Int.mul_left_comm]

theorem chord (a : Front) (u v : Int) :
    P a v = P a u + (v-u) * slope a u v := by
  simp only [P, slope, Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
    Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
  omega

theorem factor (a b : Front) (u v : Int) :
    residual a b u v = (v-u) * (P a u * slope b u v - P b u * slope a u v) := by
  unfold residual
  rw [chord b u v, chord a u v]
  simp only [Int.mul_add, Int.mul_sub, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
  omega

theorem ratio {a b : Front} {u v : Int} (h : u ≠ v) (test : residual a b u v = 0) :
    P a u * slope b u v = P b u * slope a u v := by
  rw [factor] at test
  rcases Int.mul_eq_zero.mp test with he | he <;> omega

/-- Two probes beyond the anchor force equality of the ordered endpoints.
For algebraic sufficiency only the anchor needs to be interior. Actual
echo measurements require all participating velocities to be interior. -/
theorem rigid {a b : Front} {u v w : Int} (ha : inside a u) (hb : inside b u)
    (uv : u ≠ v) (uw : u ≠ w) (vw : v ≠ w)
    (first : residual a b u v = 0) (second : residual a b u w = 0) :
    a = b := by
  have eqv := ratio uv first
  have eqw := ratio uw second
  have eqP : P a u = P b u := by
    apply Int.eq_of_mul_eq_mul_right (show w-v ≠ 0 by omega)
    rw [show w-v = slope b u v - slope b u w by unfold slope; omega,
        Int.mul_sub, eqv, eqw, ← Int.mul_sub]
    rw [show slope b u v - slope b u w = slope a u v - slope a u w by unfold slope; omega]
  unfold inside at ha hb
  have pos : P b u ≠ 0 :=
    Int.mul_ne_zero (by omega) (by omega)
  rw [eqP] at eqv
  have es := Int.eq_of_mul_eq_mul_left pos eqv
  have root : P b a.right = 0 := by
    rw [chord b u a.right, ← eqP,
        show slope b u a.right = slope a u a.right by unfold slope at *; omega,
        ← chord]
    simp [P]
  have er : b.right = a.right := by
    rcases Int.mul_eq_zero.mp root with h | h <;> omega
  have el : b.left = a.left := by unfold slope at es; omega
  cases a
  cases b
  simp_all

/-- The even and odd parts of two cleared residuals are bounded separately. -/
theorem stability {a b : Front} {h ε : Int}
    (pos : -ε ≤ residual a b 0 h ∧ residual a b 0 h ≤ ε)
    (neg : -ε ≤ residual a b 0 (-h) ∧ residual a b 0 (-h) ≤ ε) :
    let even := h*h*(P b 0-P a 0)
    let odd := h*(P a 0*(b.left+b.right)-P b 0*(a.left+a.right))
    (-ε ≤ even ∧ even ≤ ε) ∧ (-ε ≤ odd ∧ odd ≤ ε) := by
  have parts (x : Int) :
      residual a b 0 x =
        x*x*(P b 0-P a 0) + x*(P a 0*(b.left+b.right)-P b 0*(a.left+a.right)) := by
    rw [factor]
    simp only [slope, Int.sub_zero, Int.mul_sub, Int.sub_mul, Int.mul_comm, Int.mul_assoc, Int.mul_left_comm]
    omega
  rw [parts] at pos neg
  simp only [Int.neg_mul, Int.mul_neg, Int.neg_neg] at neg
  omega

/-- Two different fronts agree at 0 and 1. The opposite probe resolves them. -/
theorem twoPoints :
    let a : Front := ⟨-2,2⟩
    let b : Front := ⟨-8,3⟩
    a ≠ b ∧ (inside a (-1) ∧ inside a 0 ∧ inside a 1) ∧
    (inside b (-1) ∧ inside b 0 ∧ inside b 1) ∧
    residual a b 0 1 = 0 ∧ residual a b 0 (-1) = 40 := by
  unfold inside
  decide

#print axioms echo
#print axioms chord
#print axioms factor
#print axioms ratio
#print axioms rigid
#print axioms stability
#print axioms twoPoints
end ObserverGravity.EchoCone
