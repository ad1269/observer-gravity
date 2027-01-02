import Std

/-! A line of n sites reports only successive relative calibrations.
The readout determines every pattern of at most t changes exactly when
n > 2*t. The group can be infinite or noncommutative. -/
namespace ObserverGravity.PathCalibration

/-- Explicit group data to keep the file independent of Mathlib. -/
structure GroupLaw (G : Type) where
  one : G
  mul : G → G → G
  inv : G → G
  assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  mul_one : ∀ a, mul a one = a
  inv_mul : ∀ a, mul (inv a) a = one
  mul_inv : ∀ a, mul a (inv a) = one

variable {G : Type} (m : GroupLaw G)

def edge (a b : G) := m.mul (m.inv a) b

/-- Only indices 0 through n-1 are used. -/
def SameReadings (x y : Nat → G) (n : Nat) : Prop :=
  ∀ i, i + 1 < n → edge m (x i) (x (i+1)) = edge m (y i) (y (i+1))

open Classical in
noncomputable def changes (x : Nat → G) : Nat → Nat
  | 0 => 0
  | i+1 => changes x i + (if x i = m.one then 0 else 1)

def Identifies (n t : Nat) : Prop :=
  ∀ x y, changes m x n ≤ t → changes m y n ≤ t → SameReadings m x y n →
    ∀ i, i < n → x i = y i

theorem recoverNext (a b : G) : m.mul a (edge m a b) = b := by
  rw [edge, ← m.assoc, m.mul_inv, m.one_mul]

theorem sharedShift (x y : Nat → G) (n : Nat) :
    SameReadings m x y n ↔ ∃ g, ∀ i, i < n → y i = m.mul g (x i) := by
  constructor
  · intro h
    refine ⟨m.mul (y 0) (m.inv (x 0)), ?_⟩
    intro i hi
    induction i with
    | zero => rw [m.assoc, m.inv_mul, m.mul_one]
    | succ i ih =>
      calc
        y (i+1) = m.mul (y i) (edge m (y i) (y (i+1))) := (recoverNext m _ _).symm
        _ = _ := by rw [← h i hi, ih (by omega), m.assoc, recoverNext]
  · rintro ⟨g,h⟩ i hi
    rw [h i (by omega), h (i+1) hi]
    have step : m.mul (m.mul g (x i)) (edge m (x i) (x (i+1))) = m.mul g (x (i+1)) := by
      rw [m.assoc, recoverNext]
    rw [← step]
    unfold edge
    rw [← m.assoc, m.inv_mul, m.one_mul]

private theorem cover (x y : Nat → G) (n : Nat)
    (h : ∀ i, i < n → x i = m.one → y i ≠ m.one) :
    n ≤ changes m x n + changes m y n := by
  induction n with
  | zero => omega
  | succ i ih =>
    have prev := ih (fun j hj => h j (by omega))
    have last := h i (by omega)
    rw [changes, changes]
    split
    · next a => rw [if_neg (last a)]; omega
    · split <;> omega

theorem enoughSites {n t : Nat} (big : 2*t < n) : Identifies m n t := by
  intro x y hx hy same
  obtain ⟨g, shift⟩ := (sharedShift m x y n).mp same
  by_cases common : ∃ k, k < n ∧ x k = m.one ∧ y k = m.one
  · obtain ⟨k,hk,a,b⟩ := common
    have eq := shift k hk
    rw [a,b,m.mul_one] at eq
    intro i hi
    rw [shift i hi, ← eq, m.one_mul]
  · have bound := cover m x y n (fun k hk a b => common ⟨k,hk,a,b⟩)
    omega

/-- A prefix and its complementary suffix both fit the budget.
They cannot be distinguished even using the entire path transcript. -/
theorem ambiguous {n t : Nat} (pos : 0 < n) (small : n ≤ 2*t)
    (h : G) (different : h ≠ m.one) :
    ∃ x y, changes m x n ≤ t ∧ changes m y n ≤ t ∧ SameReadings m x y n ∧ x 0 ≠ y 0 := by
  let x : Nat → G := fun i => if i < t then h else m.one
  let y : Nat → G := fun i => if i < t then m.one else m.inv h
  have count : ∀ k, changes m x k ≤ min k t ∧ changes m y k ≤ k-t := by
    intro k
    induction k with
    | zero => simp [changes]
    | succ i ih =>
      rw [changes, changes]
      by_cases a : i < t
      · have xi : x i = h := if_pos a
        have yi : y i = m.one := if_pos a
        rw [xi, yi, if_neg different, if_pos rfl]
        omega
      · have xi : x i = m.one := if_neg a
        rw [if_pos xi]
        by_cases yi : y i = m.one
        · rw [if_pos yi]; omega
        · rw [if_neg yi]; omega
  have bounds := count n
  refine ⟨x, y, by omega, by omega, (sharedShift m x y n).mpr ⟨m.inv h, ?_⟩, ?_⟩
  · intro i _
    by_cases a : i < t <;> simp [x,y,a,m.inv_mul,m.mul_one]
  · have ht : 0 < t := by omega
    simpa [x,y,ht] using different

theorem sharp {n t : Nat} (pos : 0 < n) (nontrivial : ∃ h, h ≠ m.one) :
    Identifies m n t ↔ 2*t < n := by
  constructor
  · intro ok
    obtain ⟨h,ne⟩ := nontrivial
    by_cases small : n ≤ 2*t
    · obtain ⟨x,y,hx,hy,same,bad⟩ := ambiguous m pos small h ne
      exact False.elim (bad (ok x y hx hy same 0 pos))
    · omega
  · exact enoughSites m

/-- Each received change is a common write times a private drift.
Recovering the write for every input is equivalent to locating the drifts
from the relative readings. Both problems assume the same fault budget. -/
def ReadsWrite (n t : Nat) : Prop :=
  ∀ a b x y, changes m x n ≤ t → changes m y n ≤ t →
    (∀ i, i < n → m.mul a (x i) = m.mul b (y i)) → a = b

theorem writeIff {n t : Nat} (pos : 0 < n) :
    ReadsWrite m n t ↔ Identifies m n t := by
  constructor
  · intro read x y hx hy same
    obtain ⟨g, shift⟩ := (sharedShift m x y n).mp same
    have eq : g = m.one := read g m.one x y hx hy (by
      intro i hi
      rw [m.one_mul, shift i hi])
    intro i hi
    rw [shift i hi, eq, m.one_mul]
  · intro identify a b x y hx hy eq
    have same : SameReadings m x y n := by
      apply (sharedShift m x y n).mpr
      refine ⟨m.mul (m.inv b) a, ?_⟩
      intro i hi
      rw [m.assoc, eq i hi, ← m.assoc, m.inv_mul, m.one_mul]
    have atZero := eq 0 pos
    rw [identify x y hx hy same 0 pos] at atZero
    have cancel := congrArg (fun z => m.mul z (m.inv (y 0))) atZero
    dsimp only at cancel
    rwa [m.assoc, m.assoc, m.mul_inv, m.mul_one, m.mul_one] at cancel

theorem writeSharp {n t : Nat} (pos : 0 < n) (nontrivial : ∃ h, h ≠ m.one) :
    ReadsWrite m n t ↔ 2*t < n := (writeIff m pos).trans (sharp m pos nontrivial)

#print axioms recoverNext
#print axioms writeIff
#print axioms writeSharp
#print axioms sharedShift
#print axioms enoughSites
#print axioms ambiguous
#print axioms sharp

end ObserverGravity.PathCalibration
