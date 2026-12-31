import Std

/-!
T53. Scalar polynomial checks for harmonic binding. The formulas use
integer inputs after consistent clearing of scales. Elimination of a
harmonic field, the meaning of S and T and the existence of distinct
preparations realizing a given pair of values are analytic questions.
-/
namespace ObserverGravity.HarmonicBinding

def energy (a b S T : Int) := a*S - b*b*T
def charge (d S T : Int) := S - d*T
def response (a b d u : Int) := a - 2*(b*b)*u + d*(b*b)*u*u

theorem defect (a b d S T : Int) :
    energy a b S T - a * charge d S T = (a*d - b*b)*T := by
  simp only [energy, charge, Int.mul_sub, Int.sub_mul, Int.mul_assoc]
  omega

theorem tuned {a b d : Int} (tune : a*d = b*b) (S T : Int) :
    energy a b S T = a * charge d S T := by
  have h := defect a b d S T
  rw [tune, Int.sub_self, Int.zero_mul] at h
  exact Int.sub_eq_zero.mp h

/-- An equal-energy, equal-charge pair at distinct binding values
already implies the tuning, with no positivity or division premise. -/
theorem necessary {a b d S₁ S₂ T₁ T₂ : Int}
    (e : energy a b S₁ T₁ = energy a b S₂ T₂)
    (q : charge d S₁ T₁ = charge d S₂ T₂)
    (different : T₁ ≠ T₂) : a*d = b*b := by
  have h := defect a b d S₁ T₁
  rw [e, q, defect] at h
  have zero : (a*d - b*b)*(T₂ - T₁) = 0 := by
    rw [Int.mul_sub, h, Int.sub_self]
  exact Int.sub_eq_zero.mp ((Int.mul_eq_zero.mp zero).resolve_right
    (fun eq => different (Int.sub_eq_zero.mp eq).symm))

theorem squareResponse {a b d : Int} (tune : a*d = b*b) (u : Int) :
    response a b d u = a * ((1-d*u)*(1-d*u)) := by
  have twice (v : Int) : 2*v = v+v := by omega
  simp only [response, ← tune, twice, Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
    Int.mul_one, Int.one_mul, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem responseSign {a b d : Int} (tune : a*d = b*b) (pos : 0 < a) (u : Int) :
    0 ≤ response a b d u ∧ (response a b d u = 0 ↔ d*u = 1) := by
  rw [squareResponse tune]
  constructor
  · apply Int.mul_nonneg (Int.le_of_lt pos)
    rcases Int.le_total 0 (1-d*u) with h | h
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos h h
  · simp [Int.mul_eq_zero, Int.ne_of_gt pos, Int.sub_eq_zero, eq_comm (a := (1 : Int))]

theorem edge (x y : Int) :
    x*x-y*y = 2*x*(x-y) - (x-y)*(x-y) := by
  have twice (v : Int) : 2*v = v+v := by omega
  simp only [twice, Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_comm]
  omega

/-- Positive graph Laplacian applied to a square at one vertex.
The list is the multiset of the values at neighboring vertices. -/
theorem productRule (x : Int) (ys : List Int) :
    (ys.map fun y => x*x - y*y).sum =
      2*x*(ys.map fun y => x-y).sum - (ys.map fun y => (x-y)*(x-y)).sum := by
  induction ys with
  | nil => simp
  | cons y ys ih =>
    simp only [List.map_cons, List.sum_cons, Int.mul_add]
    rw [ih, edge x y]
    omega

#print axioms defect
#print axioms tuned
#print axioms necessary
#print axioms squareResponse
#print axioms responseSign
#print axioms edge
#print axioms productRule

end ObserverGravity.HarmonicBinding
