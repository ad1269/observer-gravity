import Std

/-!
Scalar feasibility for the overlap calculation. Write r = R/D,
α = A/B, p = P/Q. Positive denominators are understood, with p ≥ 0.
This module proves a rational elimination step and endpoint tests.
The reduction from density matrices to the scalar system is analytic.
-/
namespace ObserverGravity.ModularDegree

def feasible (R D A B : Int) : Prop :=
  ∃ P Q : Int, 0 ≤ P ∧ 0 < Q ∧
    3*A*R*Q ≤ (D+R)*B*P ∧
    4*A*D*P ≤ (B*(3*D-R)-4*A*R)*Q ∧
    4*B*D*P ≤ 3*A*(D+R)*Q

def test (R D A B : Int) : Prop :=
  12*A*A*R*D ≤ (D+R)*B*(B*(3*D-R)-4*A*R)

variable {R D A B : Int}

/-- The third constraint at the witness is a nonnegative square. -/
theorem slack (R D A B : Int) :
    3*A*(D+R)*((D+R)*B) - 4*B*D*(3*A*R) = 3*A*B*((D-R)*(D-R)) := by
  have four (z : Int) : 4*z = z+z+z+z := by omega
  simp only [four, Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul,
    Int.mul_comm, Int.mul_assoc, Int.mul_left_comm]
  omega

/-- Choose p at its lower bound. No division by A is needed. -/
theorem eliminate (d : 0 < D) (r : 0 ≤ R) (a : 0 ≤ A) (b : 0 < B) :
    feasible R D A B ↔ test R D A B := by
  constructor
  · rintro ⟨P,Q,_,hq,lo,hi,_⟩
    have x := Int.mul_le_mul_of_nonneg_left lo
      (show 0 ≤ 4*A*D from Int.mul_nonneg (Int.mul_nonneg (by decide) a) (by omega))
    have y := Int.mul_le_mul_of_nonneg_left hi
      (show 0 ≤ (D+R)*B from Int.mul_nonneg (by omega) (by omega))
    unfold test
    apply Int.le_of_mul_le_mul_left _ hq
    rw [show (12 : Int) = 4*3 by decide]
    simp only [Int.mul_comm, Int.mul_assoc, Int.mul_left_comm] at x y ⊢
    exact Int.le_trans x y
  · intro h
    refine ⟨3*A*R, (D+R)*B, Int.mul_nonneg (Int.mul_nonneg (by decide) a) r,
      Int.mul_pos (by omega) b, ?_, ?_, ?_⟩
    · rw [Int.mul_comm (3*A*R)]
      exact Int.le_refl _
    · unfold test at h
      rw [show (12 : Int) = 4*3 by decide] at h
      simpa only [Int.mul_comm, Int.mul_assoc, Int.mul_left_comm] using h
    · have sq : 0 ≤ (D-R)*(D-R) := by
        rcases Int.le_total 0 (D-R) with u | u
        · exact Int.mul_nonneg u u
        · exact Int.mul_nonneg_of_nonpos_of_nonpos u u
      have pos := Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg
        (show (0 : Int) ≤ 3 by decide) a) (show 0 ≤ B by omega)) sq
      rw [← slack] at pos
      omega

/-- Limiting parameter α = 1. -/
theorem limiting (d : 0 < D) (r : 0 ≤ R) :
    feasible R D 1 1 ↔ 5*R ≤ D := by
  rw [eliminate d r (by decide) (by decide), test]
  have f : (D+R)*(3*D-R-4*R) - 12*R*D = (D-5*R)*(3*D+R) := by
    simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul,
      Int.mul_comm, Int.mul_assoc, Int.mul_left_comm]
    simp only [← Int.mul_assoc]
    omega
  simp only [Int.mul_one, Int.one_mul]
  have pos : 0 < 3*D+R := by omega
  constructor
  · intro h
    apply Int.le_of_mul_le_mul_right _ pos
    rw [Int.sub_mul] at f
    omega
  · intro h
    have u := Int.mul_nonneg (show 0 ≤ D-5*R by omega) (Int.le_of_lt pos)
    omega

/-- Two extensions, α = 1/2, give r² + r ≤ 1. -/
theorem two (d : 0 < D) (r : 0 ≤ R) :
    feasible R D 1 2 ↔ R*R + R*D ≤ D*D := by
  rw [eliminate d r (by decide) (by decide), test]
  simp only [Int.mul_one, Int.one_mul, Int.mul_sub, Int.add_mul, Int.mul_add,
    Int.sub_mul, Int.mul_comm, Int.mul_assoc, Int.mul_left_comm]
  simp only [← Int.mul_assoc]
  omega

#print axioms slack
#print axioms eliminate
#print axioms limiting
#print axioms two
end ObserverGravity.ModularDegree
