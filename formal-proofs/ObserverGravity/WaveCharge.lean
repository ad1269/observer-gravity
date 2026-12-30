import Std

/-!
T27 (A26, A29): the last algebraic step only. The bracket reduction,
kinetic coefficient test and constancy of the sector symbols are external.
T28 (A25, A30): the finite cycle after dividing by nonzero form factors.
Integer units represent a common rational grid for shifts and transfer.
-/
namespace ObserverGravity.WaveCharge

section Coefficients
variable {K : Type} [Mul K] [OfNat K 0] [OfNat K 1]

/-- Normalize l = λ₀/a, u = a μ₀, rm = a r_m, rt = a r_T, s = ab.
The energy coefficients are α for matter and g for the tensor. -/
structure Tests (α g rm rt l u s : K) : Prop where
  charged : α ≠ 0
  matterProp : α = rm
  tensorProp : s * g = rt
  matterMixed : rm * α = u * α
  matterNormal : α * α = l * rm

/-- The tensor normal bracket is redundant. Only right cancellation
at nonzero coefficients and a left unit are used. -/
theorem commonGain
    (cancel : ∀ {x y z : K}, z ≠ 0 → x * z = y * z → x = y)
    (unit : ∀ x : K, 1 * x = x)
    {α g rm rt l u s : K} (h : Tests α g rm rt l u s)
    (tensorMixed : rt * g = u * g) (kinetic : g = l) :
    g = α ∧ rm = α ∧ rt = α ∧ l = α ∧ u = α ∧ s = 1 := by
  have hu := (cancel h.charged h.matterMixed).symm.trans h.matterProp.symm
  have hl : l = α := by
    apply cancel h.charged
    rw [h.matterNormal, h.matterProp]
  have hg := kinetic.trans hl
  have hrt := (cancel (hg.symm ▸ h.charged : g ≠ 0) tensorMixed).trans hu
  refine ⟨hg, h.matterProp.symm, hrt, hl, hu, ?_⟩
  apply cancel h.charged
  rw [unit, ← hg, h.tensorProp, hrt, hg]

end Coefficients

/-- The full list of hypotheses is inhabited, including scalar laws. -/
theorem consistent :
    (∀ {x y z : Int}, z ≠ 0 → x * z = y * z → x = y) ∧
    (∀ x : Int, 1 * x = x) ∧
    ∃ α g rm rt l u s : Int, Tests α g rm rt l u s ∧
      rt * g = u * g ∧ g = l ∧ (s * g) * g = l * rt :=
  ⟨fun h e => Int.eq_of_mul_eq_mul_right h e, Int.one_mul,
    2, 2, 2, 2, 2, 2, 1, ⟨by decide, rfl, rfl, rfl, rfl⟩, rfl, rfl, rfl⟩

/-- Omitting the kinetic test permits a neutral tensor even when
both sector normal and mixed identities hold. -/
theorem neutralControl :
    ∃ α g rm rt l u s : Int, Tests α g rm rt l u s ∧
      rt * g = u * g ∧ (s * g) * g = l * rt ∧ g = 0 ∧ s = 4 :=
  ⟨2, 0, 2, 0, 2, 2, 4, ⟨by decide, rfl, rfl, rfl, rfl⟩, rfl, rfl, rfl, rfl⟩

/-- Omitting the tensor mixed test permits unequal speed with both
sectors charged, even keeping the kinetic and tensor normal tests. -/
theorem mixedControl :
    ∃ α g rm rt l u s : Int, Tests α g rm rt l u s ∧
      g = l ∧ (s * g) * g = l * rt ∧ g = α ∧ s = 4 :=
  ⟨2, 2, 2, 8, 2, 2, 4, ⟨by decide, rfl, rfl, rfl, rfl⟩, rfl, rfl, rfl, rfl⟩

#print axioms commonGain
#print axioms consistent
#print axioms neutralControl
#print axioms mixedControl

namespace Ring

def total (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => total f n + f n

def step (s : Nat → Int) (i : Nat) := s (i+1) - s i

/-- k times the normalized defect R. -/
def defect (s : Nat → Int) (k : Int) (i : Nat) := step s i - k

def squares (f : Nat → Int) := total (fun i => f i * f i)

/-- Keep the boundary terms before closing the ring. -/
theorem telescoping (s : Nat → Int) (k : Int) (n : Nat) :
    total (defect s k) n = s n - s 0 - n * k ∧
    squares (defect s k) n = squares (step s) n + n * (k*k) -
      2 * (k * (s n - s 0)) := by
  unfold squares
  induction n with
  | zero => simp [total]
  | succ n ih =>
    simp only [total, ih.1, ih.2, Int.ofNat_succ, Int.add_mul, Int.one_mul]
    constructor
    · unfold defect step
      omega
    · let d := step s n
      have split : s (n+1) - s 0 = s n - s 0 + d := by unfold d step; omega
      rw [split, Int.mul_add, defect, Int.sub_mul,
          Int.mul_sub (step s n) (step s n) k, Int.mul_sub k (step s n) k,
          Int.mul_comm (step s n) k]
      unfold d
      omega

theorem squaresNonneg (f : Nat → Int) (n : Nat) : 0 ≤ squares f n := by
  unfold squares
  induction n with
  | zero => exact Int.le_refl _
  | succ n ih =>
    apply Int.add_nonneg ih
    rcases Int.le_total 0 (f n) with h | h
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

theorem descentOrRise (s : Nat → Int) (n : Nat) (hn : 0 < n) :
    (∃ i < n, s (i+1) ≤ s i) ∨ s 0 < s n := by
  induction n with
  | zero => omega
  | succ n ih =>
    rcases (show s n < s (n+1) ∨ s (n+1) ≤ s n by omega) with h | h
    · cases n with
      | zero => exact .inr h
      | succ m =>
        rcases ih (by omega) with ⟨i, hi, hi'⟩ | rise
        · exact .inl ⟨i, by omega, hi'⟩
        · exact .inr (Int.lt_trans rise h)
    · exact .inl ⟨n, Nat.lt_succ_self n, h⟩

/-- s n = s 0 includes the wrapping edge. Clearing n and k gives
mean −1, some R ≤ −1 and root mean square at least one. -/
theorem ringBounds (s : Nat → Int) (k : Int) (n : Nat)
    (hn : 0 < n) (hk : 0 < k) (wrap : s n = s 0) :
    total (defect s k) n = -(n * k) ∧
    (∃ i < n, defect s k i ≤ -k ∧ defect s k i < 0) ∧
    n * (k*k) ≤ squares (defect s k) n := by
  have h := telescoping s k n
  rw [wrap, Int.sub_self, Int.mul_zero] at h
  have := squaresNonneg (step s) n
  refine ⟨by omega, ?_, by omega⟩
  rcases descentOrRise s n hn with ⟨i, hi, drop⟩ | rise
  · refine ⟨i, hi, ?_, ?_⟩ <;> unfold defect step <;> omega
  · omega

/-- Constant shifts attain both bounds, at every ring size. -/
theorem sharp (c k : Int) (n : Nat) :
    (∀ i, defect (fun _ => c) k i = -k) ∧
    squares (defect (fun _ => c) k) n = n * (k*k) := by
  constructor
  · intro i
    simp [defect, step]
  · unfold squares
    induction n with
    | zero => simp [total]
    | succ n ih =>
      rw [total, ih, Int.ofNat_succ, Int.add_mul, Int.one_mul]
      simp [defect, step, Int.neg_mul_neg]

#print axioms telescoping
#print axioms squaresNonneg
#print axioms descentOrRise
#print axioms ringBounds
#print axioms sharp
end Ring
end ObserverGravity.WaveCharge
