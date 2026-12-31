import Std

/-!
T50. A forward star is a list of (positive weight, signed numerator)
pairs. Use factors f = numerator / D for a common positive denominator D
and normalize weights by their sum A. All algebra is on cleared integers.
The identification of the two counts with hopping probabilities and the
preparation of a common source qubit are separate physical premises.
-/
namespace ObserverGravity.RecoilReadout

abbrev Star := List (Int × Int)

def mass (r : Star) : Int := (r.map Prod.fst).sum
def first (r : Star) : Int := (r.map fun a => a.1 * a.2).sum
def second (r : Star) : Int := (r.map fun a => a.1 * (a.2 * a.2)).sum

/-- A² D² times the variance of f. -/
def det (r : Star) := mass r * second r - first r * first r

def loss (x : Int) (r : Star) : Int :=
  (r.map fun a => a.1 * ((x - a.2) * (x - a.2))).sum

def pairs : Star → Int
  | [] => 0
  | a :: r => a.1 * loss a.2 r + pairs r

theorem centered (x : Int) (r : Star) :
    loss x r = second r + x*x*mass r - 2*x*first r := by
  induction r with
  | nil => simp [mass, first, second, loss]
  | cons a r ih =>
    have twice (t : Int) : 2*t = t+t := by omega
    simp only [mass, first, second, loss, List.map_cons, List.sum_cons, twice,
      Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_assoc,
      Int.mul_comm, Int.mul_left_comm] at ih ⊢
    omega

private theorem extend (a : Int × Int) (r : Star) :
    det (a :: r) = a.1 * loss a.2 r + det r := by
  rw [centered]
  have twice (t : Int) : 2*t = t+t := by omega
  simp only [det, mass, first, second, List.map_cons, List.sum_cons, twice,
    Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_assoc,
    Int.mul_comm, Int.mul_left_comm]
  omega

/-- Each unordered pair of occurrences contributes weight product
times the squared difference of the two numerators. -/
theorem weighted (r : Star) : det r = pairs r := by
  induction r with
  | nil => decide
  | cons a r ih => rw [extend, ih, pairs]

private theorem sq (x : Int) : 0 ≤ x*x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

private theorem vanish (x : Int) (r : Star) (pos : ∀ a ∈ r, 0 < a.1) :
    0 ≤ loss x r ∧ (loss x r = 0 ↔ ∀ a ∈ r, a.2 = x) := by
  induction r with
  | nil => simp [loss]
  | cons a r ih =>
    simp only [List.forall_mem_cons] at pos ⊢
    obtain ⟨nn, iff'⟩ := ih pos.2
    have hn := Int.mul_nonneg (Int.le_of_lt pos.1) (sq (x-a.2))
    have z : a.1*((x-a.2)*(x-a.2)) = 0 ↔ a.2 = x := by
      have ha : a.1 ≠ 0 := Int.ne_of_gt pos.1
      simp [Int.mul_eq_zero, ha, Int.sub_eq_zero, eq_comm (a := x)]
    rw [← z, ← iff']
    simp only [loss, List.map_cons, List.sum_cons] at nn ⊢
    omega

theorem rigidity (r : Star) (pos : ∀ a ∈ r, 0 < a.1) :
    0 ≤ det r ∧ (det r = 0 ↔ ∃ x, ∀ a ∈ r, a.2 = x) := by
  induction r with
  | nil => exact ⟨by decide, fun _ => ⟨0, by simp⟩, fun _ => by decide⟩
  | cons a r ih =>
    simp only [List.forall_mem_cons] at pos ⊢
    obtain ⟨nn, eq⟩ := ih pos.2
    obtain ⟨ln, lz⟩ := vanish a.2 r pos.2
    have hn := Int.mul_nonneg (Int.le_of_lt pos.1) ln
    rw [extend]
    refine ⟨Int.add_nonneg hn nn, ?_, ?_⟩
    · intro e
      have z : a.1 * loss a.2 r = 0 := by omega
      exact ⟨a.2, rfl, lz.mp ((Int.mul_eq_zero.mp z).resolve_left (Int.ne_of_gt pos.1))⟩
    · rintro ⟨x, h, all⟩
      rw [h] at lz ⊢
      rw [lz.mpr all, eq.mpr ⟨x, all⟩, Int.mul_zero, Int.zero_add]

/-- Transfer scaled by 2 A D². Defect count is loss D r scaled
back to probability by division by 4 A D². -/
def link (D : Int) (r : Star) : Int :=
  (r.map fun a => a.1 * (D*D + a.2*a.2)).sum

def base (D : Int) (r : Star) := D*D*mass r

theorem readings (D : Int) (r : Star) :
    link D r - base D r = second r ∧
    link D r - loss D r = 2*D*first r := by
  have h : link D r = base D r + second r := by
    induction r with
    | nil => simp [link, base, mass, second]
    | cons a r ih =>
      simp only [link, base, mass, second, List.map_cons, List.sum_cons,
        Int.mul_add, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at ih ⊢
      omega
  rw [h, centered, base]
  omega

/-- The observable combination z-s² with denominator cleared. -/
def witness (D : Int) (r : Star) :=
  4 * base D r * (link D r - base D r) - (link D r - loss D r)*(link D r - loss D r)

theorem reconstruct (D : Int) (r : Star) :
    witness D r = 4 * (D*D) * det r := by
  obtain ⟨z, s⟩ := readings D r
  rw [witness, z, s]
  simp only [base, det, Int.mul_sub, show (4 : Int) = 2*2 by decide,
    Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

theorem oneLoad (D : Int) (r : Star) (den : 0 < D) (pos : ∀ a ∈ r, 0 < a.1) :
    witness D r = 0 ↔ ∃ x, ∀ a ∈ r, a.2 = x := by
  have nz : 4 * (D*D) ≠ 0 := Int.ne_of_gt (Int.mul_pos (by decide) (Int.mul_pos den den))
  rw [reconstruct, Int.mul_eq_zero, or_iff_right nz, (rigidity r pos).2]

/-- A transfer count alone misses a heterogeneous star at the same mass. -/
theorem blind :
    base 5 [(3,3)] = base 5 [(1,5),(2,1)] ∧
    link 5 [(3,3)] = link 5 [(1,5),(2,1)] ∧
    witness 5 [(3,3)] = 0 ∧ witness 5 [(1,5),(2,1)] = 3200 := by decide

#print axioms centered
#print axioms weighted
#print axioms rigidity
#print axioms readings
#print axioms reconstruct
#print axioms oneLoad
#print axioms blind

end ObserverGravity.RecoilReadout
