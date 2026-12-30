import Std

/-!
T23. Exact solution of the scalar relaxation on a common rational grid.
D is positive. Write sqrt γ = T/D, A = a/D² and c = C/D. The loss
below is multiplied by D². Each rational triple (sqrt γ, A, c) admits
such a representation. The operator estimates supplying the two scalar
inequalities, and physical attainability, are separate questions.
-/
namespace ObserverGravity.CopyBound

def sq (x : Int) := x*x

def loss (D a C : Int) := 2 * sq D + a - 2 * (D*C)

structure Feasible (D T a C : Int) : Prop where
  scale : 0 < D
  range : 0 ≤ T ∧ T ≤ D
  first : sq C ≤ 2*a
  second : sq C ≤ a + 2 * sq T

private theorem sq_nonneg (x : Int) : 0 ≤ sq x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

private theorem sq_zero {x : Int} (h : sq x ≤ 0) : x = 0 := by
  have eq := Int.le_antisymm h (sq_nonneg x)
  exact (Int.mul_eq_zero.mp eq).elim id id

private theorem sq_sub (x y : Int) :
    sq (x-y) = sq x + sq y - 2 * (x*y) := by
  simp only [sq, Int.sub_mul, Int.mul_sub, Int.mul_comm y x]
  omega

private theorem sq_twice (x : Int) : sq (2*x) = 4 * sq x := by
  simp only [sq, Int.mul_assoc, Int.mul_left_comm x 2]
  omega

variable {D T a C : Int}

/-- This estimate holds at every γ. Its equality case is feasible up
to and including γ = 1/4. -/
theorem low_residual (p : Feasible D T a C) :
    sq D - 2 * sq T + sq (D-C) ≤ loss D a C := by
  rw [sq_sub, loss]
  have := p.second
  omega

/-- Above the transition the gap controls the distance from C = 2T.
Use the first quadratic bound on the left of 2T and the second on
the right. -/
theorem high_residual (p : Feasible D T a C) (h : D ≤ 2*T) :
    4 * sq (D-T) + sq (C-2*T) ≤ 2 * loss D a C := by
  rw [sq_sub, sq_sub, sq_twice, loss]
  rw [Int.mul_left_comm C 2 T, Int.mul_comm C T]
  rcases Int.le_total C (2*T) with le | ge
  · have dt : 0 ≤ D-T := by
      have := p.range
      omega
    have pos := Int.mul_nonneg dt (show 0 ≤ 2*T-C by omega)
    simp only [Int.sub_mul, Int.mul_sub, Int.mul_left_comm D 2, Int.mul_left_comm T 2] at pos
    have := p.first
    unfold sq at *
    omega
  · have pos := Int.mul_nonneg (show 0 ≤ 2*T-D by omega) (show 0 ≤ C-2*T by omega)
    simp only [Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_left_comm D 2,
      Int.mul_left_comm T 2] at pos
    have := p.second
    have hs := sq_nonneg (C-2*T)
    rw [sq_sub, sq_twice, Int.mul_left_comm C 2 T, Int.mul_comm C T] at hs
    unfold sq at *
    omega

/-- First lower bound and its equality case. -/
theorem low (p : Feasible D T a C) :
    sq D - 2 * sq T ≤ loss D a C ∧
    (loss D a C = sq D - 2 * sq T ↔ C = D ∧ a = sq D - 2 * sq T) := by
  have b := low_residual p
  have := sq_nonneg (D-C)
  refine ⟨by omega, ?_, ?_⟩
  · intro eq
    have eqC : C = D := by
      have := sq_zero (x := D-C) (by omega)
      omega
    subst C
    rw [loss] at eq
    unfold sq at *
    exact ⟨rfl, by omega⟩
  · rintro ⟨rfl, rfl⟩
    unfold loss sq
    omega

/-- Second lower bound and its equality case. -/
theorem high (p : Feasible D T a C) (h : D ≤ 2*T) :
    2 * sq (D-T) ≤ loss D a C ∧
    (loss D a C = 2 * sq (D-T) ↔ C = 2*T ∧ a = 2 * sq T) := by
  have b := high_residual p h
  have := sq_nonneg (C-2*T)
  refine ⟨by omega, ?_, ?_⟩
  · intro eq
    have eqC : C = 2*T := by
      have := sq_zero (x := C-2*T) (by omega)
      omega
    subst C
    rw [loss, sq_sub, Int.mul_left_comm D 2 T] at eq
    exact ⟨rfl, by omega⟩
  · rintro ⟨rfl, rfl⟩
    rw [loss, sq_sub, Int.mul_left_comm D 2 T]
    omega

theorem low_attained (d : 0 < D) (t : 0 ≤ T) (h : 2*T ≤ D) :
    Feasible D T (sq D - 2 * sq T) D ∧
    loss D (sq D - 2 * sq T) D = sq D - 2 * sq T := by
  have b : sq (2*T) ≤ sq D := Int.mul_le_mul h h (by omega) (by omega)
  rw [sq_twice] at b
  exact ⟨⟨d, ⟨t, by omega⟩, by omega, by omega⟩, by unfold loss sq; omega⟩

theorem high_attained (d : 0 < D) (h : D ≤ 2*T) (t : T ≤ D) :
    Feasible D T (2 * sq T) (2*T) ∧
    loss D (2 * sq T) (2*T) = 2 * sq (D-T) := by
  have p : Feasible D T (2 * sq T) (2*T) :=
    ⟨d, ⟨by omega, t⟩, by rw [sq_twice]; omega, by rw [sq_twice]; omega⟩
  exact ⟨p, (high p h).2.mpr ⟨rfl, rfl⟩⟩

theorem examples :
    Feasible 4 1 14 4 ∧ loss 4 14 4 = 14 ∧
    Feasible 4 3 18 6 ∧ loss 4 18 6 = 2 := by
  exact ⟨(low_attained (D := 4) (T := 1) (by decide) (by decide) (by decide)).1,
    by decide, (high_attained (D := 4) (T := 3) (by decide) (by decide) (by decide)).1,
    by decide⟩

#print axioms low_residual
#print axioms high_residual
#print axioms low
#print axioms high
#print axioms low_attained
#print axioms high_attained
#print axioms examples
end ObserverGravity.CopyBound
