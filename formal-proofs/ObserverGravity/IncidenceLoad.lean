import Std

/-!
T49. Two finite positive loads s < t. A row of the second network has
entries (w, y) with y a fractional slot increment in common integer units.
With responses proportional to 1/(D+u*y), take w to be its row weight
divided by (D+s*y)(D+t*y), scaled by any common positive denominator.
Then equality at s reduces to fit D t x row = 0 and equality at t to
fit D s x row = 0, after factoring out the axial contribution x.
We prove rigidity from these cleared equations. The passage from echo
data to these equations and from rational to real scales is analytic.
-/
namespace ObserverGravity.IncidenceLoad

abbrev Row := List (Int × Int)

def fit (D u x : Int) (row : Row) : Int :=
  (row.map fun a => a.1 * (x - a.2) * (D + u*a.2)).sum

def loss (x : Int) (row : Row) : Int :=
  (row.map fun a => a.1 * ((x - a.2)*(x - a.2))).sum

theorem determinant (D s t x y : Int) :
    (D+t*x)*(D+s*y) - (D+s*x)*(D+t*y) = D*(t-s)*(x-y) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
    Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

private theorem one (D s t x w y : Int) :
    (D+t*x)*(w*(x-y)*(D+s*y)) - (D+s*x)*(w*(x-y)*(D+t*y)) =
    D*(t-s)*(w*((x-y)*(x-y))) := by
  rw [Int.mul_left_comm (D+t*x), Int.mul_left_comm (D+s*x),
    ← Int.mul_sub, determinant]
  simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

theorem dual (D s t x : Int) (row : Row) :
    (D+t*x)*fit D s x row - (D+s*x)*fit D t x row = D*(t-s)*loss x row := by
  induction row with
  | nil => simp [fit, loss]
  | cons a row ih =>
    have term := one D s t x a.1 a.2
    simp only [fit, loss, List.map_cons, List.sum_cons] at ih ⊢
    rw [Int.mul_add (D+t*x), Int.mul_add (D+s*x), Int.mul_add (D*(t-s))]
    omega

private theorem square (z : Int) : 0 ≤ z*z := by
  rcases Int.le_total 0 z with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

theorem strictLoss (x : Int) (row : Row) (pos : ∀ a ∈ row, 0 < a.1) :
    0 ≤ loss x row ∧ (loss x row = 0 ↔ ∀ a ∈ row, a.2 = x) := by
  induction row with
  | nil => simp [loss]
  | cons a row ih =>
    simp only [List.forall_mem_cons] at pos ⊢
    obtain ⟨nn, iff'⟩ := ih pos.2
    have hn := Int.mul_nonneg (Int.le_of_lt pos.1) (square (x-a.2))
    have z : a.1*((x-a.2)*(x-a.2)) = 0 ↔ a.2 = x := by
      have ha : a.1 ≠ 0 := Int.ne_of_gt pos.1
      simp [Int.mul_eq_zero, ha, Int.sub_eq_zero, eq_comm (a := x)]
    rw [← z, ← iff']
    simp only [loss, List.map_cons, List.sum_cons] at nn ⊢
    omega

theorem twoLoads {D s t x : Int} {row : Row}
    (base : 0 < D) (sep : s < t) (pos : ∀ a ∈ row, 0 < a.1)
    (atS : fit D t x row = 0) (atT : fit D s x row = 0) :
    ∀ a ∈ row, a.2 = x := by
  have h := dual D s t x row
  rw [atS, atT, Int.mul_zero, Int.mul_zero, Int.sub_self] at h
  have nz : D*(t-s) ≠ 0 := Int.ne_of_gt (Int.mul_pos base (by omega))
  exact (strictLoss x row pos).2.mp (((Int.mul_eq_zero.mp h.symm).resolve_left nz))

/-- The same link in two rows synchronizes their axial allocations.
The cleared weights may differ from row to row. -/
theorem overlap {r q : Row} {x z a b y : Int}
    (left : ∀ i ∈ r, i.2 = x) (right : ∀ i ∈ q, i.2 = z)
    (ha : (a,y) ∈ r) (hb : (b,y) ∈ q) : x = z :=
  (left (a,y) ha).symm.trans (right (b,y) hb)

/-- D=2, x=2, y=4 or 1 with equal raw row weights.
The cleared weights for s=1, t=2 are in ratio 1:5. -/
theorem oneLoadInsufficient :
    fit 2 2 2 [(1,4),(5,1)] = 0 ∧ fit 2 1 2 [(1,4),(5,1)] = 3 := by decide

/-- In the three-direction argument let e be the weighted contact
energy of the minimizing flow at s and loss its squared displacement
from the reference flow. Clear common denominators. If the measured
slope x at s still holds at t, evaluating the old flow at t suffices. -/
theorem flatMinimum (s t x e residual : Int) (hs : 0 < s) (sep : s < t)
    (pos : 0 ≤ residual) (first : residual = s*(x-e))
    (second : t*(x-e) ≤ residual) : residual = 0 := by
  by_cases h : 0 < x-e
  · have := Int.mul_lt_mul_of_pos_right sep h
    omega
  · have := Int.mul_nonpos_of_nonneg_of_nonpos (Int.le_of_lt hs) (show x-e ≤ 0 by omega)
    omega

#print axioms flatMinimum
#print axioms determinant
#print axioms dual
#print axioms strictLoss
#print axioms twoLoads
#print axioms overlap
#print axioms oneLoadInsufficient
end ObserverGravity.IncidenceLoad
