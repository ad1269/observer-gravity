import Std

/-! T107. Integer certificates after rescaling bits by a common factor.
The quantum coding and gravitational entropy hypotheses are external. -/
namespace ObserverGravity.GravityAccess

/-- The same vacuum subtraction must occur in the ensemble and mean of
the branches. Delta is a nonnegative bound on a possible branch deficit. -/
theorem deficit (ensemble branch reference budget delta : Int)
    (cap : ensemble-reference ≤ budget)
    (floor : -delta ≤ branch-reference) :
    ensemble-branch ≤ budget+delta := by omega

/-- Classical or quantum random access. Each additional information term
is a certified lower bound, regardless of whether they are equal. -/
theorem summed (alpha : Nat) (terms : List Nat)
    (each : ∀ w ∈ terms, alpha ≤ w) :
    alpha*terms.length ≤ terms.sum := by
  induction terms with
  | nil => simp
  | cons w ws ih =>
    have hw := each w (by simp)
    have h := ih (fun x hx => each x (by simp [hx]))
    simp only [List.length_cons, List.sum_cons, Nat.mul_add, Nat.mul_one]
    omega

/-- 'score/d' is the observed system score, and 'a' a positive
integer lower bound on the information per input bit, in scaled units. -/
theorem forward (n a chi budget delta score d : Nat)
    (ha : 0 < a) (readable : a*n ≤ chi)
    (physical : chi ≤ budget+delta)
    (size : score ≤ n*(n-1)*d) :
    let b := (budget+delta)/a
    score ≤ b*(b-1)*d := by
  have h : n ≤ (budget+delta)/a := by
    apply (Nat.le_div_iff_mul_le ha).mpr
    rw [Nat.mul_comm]
    exact Nat.le_trans readable physical
  exact Nat.le_trans size (Nat.mul_le_mul_right d
    (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1)))

theorem inverse (n k a chi budget delta score d : Nat)
    (readable : a*n ≤ chi) (physical : chi ≤ budget+delta)
    (size : score ≤ n*(n-1)*d)
    (exceeds : k*(k-1)*d < score) :
    a*(k+1) ≤ budget+delta := by
  have h : k < n := by
    apply Nat.lt_of_not_le
    intro h
    have bad := Nat.le_trans size (Nat.mul_le_mul_right d
      (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1)))
    exact Nat.not_lt_of_le bad exceeds
  exact Nat.le_trans (Nat.mul_le_mul_left a h) (Nat.le_trans readable physical)

/-- 1/1000-bit units. The analytic bound 1-h₂(0.01)>0.919 is external. -/
theorem exampleCap (n chi score : Nat)
    (leak : 919*n ≤ chi) (cap : chi ≤ 6400)
    (size : score ≤ n*(n-1)) : score ≤ 30 := by
  simpa using forward n 919 chi 6400 0 score 1 (by decide) leak cap (by simpa)

theorem exampleInverse (n chi budget : Nat)
    (leak : 919*n ≤ chi) (cap : chi ≤ budget)
    (size : 42 ≤ n*(n-1)) : 6433 ≤ budget := by
  exact inverse n 6 919 chi budget 0 42 1 leak cap (by simpa) (by decide)

/-- k >= 3 steps are needed to cross the span. The first and last
closed neighborhoods each include a terminal and at least deg neighbors.
A shortest path adds at least k - 3 vertices outside both. -/
theorem jointCap (n k deg left right middle a chi budget delta score scale : Nat)
    (far : 3 ≤ k) (ll : deg+1 ≤ left) (rr : deg+1 ≤ right)
    (mm : k-3 ≤ middle) (apart : left+right+middle ≤ n)
    (ha : 0 < a) (readable : a*n ≤ chi) (physical : chi ≤ budget+delta)
    (degree : score ≤ n*deg*scale) :
    let b := (budget+delta)/a
    score ≤ b*((b+1-k)/2)*scale := by
  have h : n ≤ (budget+delta)/a := by
    apply (Nat.le_div_iff_mul_le ha).mpr
    rw [Nat.mul_comm]
    exact Nat.le_trans readable physical
  have d : deg ≤ ((budget+delta)/a+1-k)/2 := by omega
  exact Nat.le_trans degree (Nat.mul_le_mul_right scale (Nat.mul_le_mul h d))

/-- With both endpoint neighborhoods and k >= 4, the 6.4-bit
example drops to six ibits. A positive score requires at least five units. -/
theorem jointExample (n k deg chi score scale : Nat)
    (far : 4 ≤ k) (live : 1 ≤ deg) (packing : 2*deg+k-1 ≤ n)
    (readable : 919*n ≤ chi) (cap : chi ≤ 6400)
    (degree : score ≤ n*deg*scale) : 5 ≤ n ∧ score ≤ 6*scale := by
  have h : n ≤ 6 := by omega
  have d : deg ≤ 1 := by omega
  have u : n*deg ≤ 6*1 := Nat.mul_le_mul h d
  exact ⟨by omega, Nat.le_trans degree (Nat.mul_le_mul_right scale u)⟩

#print axioms jointCap
#print axioms jointExample
#print axioms deficit
#print axioms summed
#print axioms forward
#print axioms inverse
#print axioms exampleCap
#print axioms exampleInverse
end ObserverGravity.GravityAccess
