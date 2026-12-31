import Std

/-! T33–34. Integer stencils and two-channel amplitude comparisons.
All response coefficients can be put on one rational grid. -/
namespace ObserverGravity.Relational

def sq (t : Int) := t*t
theorem nonneg (t : Int) : 0 ≤ sq t := by
  rcases Int.le_total 0 t with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

/-- ΔI+τL on a single relative cell count on the four-site ring. -/
def recoil (Δ τ : Int) (l x r : Int) := Δ*x + τ*(2*x-l-r)
def countCost (Δ τ : Int) :=
    sq (recoil Δ τ 0 1 (-1)) + sq (recoil Δ τ 1 (-1) 0) +
    sq (recoil Δ τ (-1) 0 0) + sq (recoil Δ τ 0 0 1)

theorem recoilCost (Δ τ : Int) :
    countCost Δ τ = 2*(sq (Δ+3*τ) + sq τ) := by
  have neg (x : Int) : sq (-x) = sq x := by simp [sq, Int.neg_mul, Int.mul_neg]
  unfold countCost
  rw [show recoil Δ τ 0 1 (-1) = Δ+3*τ by simp [recoil, Int.mul_comm],
      show recoil Δ τ 1 (-1) 0 = -(Δ+3*τ) by
        simp [recoil, Int.mul_comm, Int.neg_mul]; omega,
      show recoil Δ τ (-1) 0 0 = τ by simp [recoil],
      show recoil Δ τ 0 0 1 = -τ by simp [recoil], neg, neg]
  omega

theorem noTuning (Δ τ : Int) :
    2*sq τ ≤ countCost Δ τ := by
  rw [recoilCost]
  have := nonneg (Δ+3*τ)
  omega

/-- Numerator of the transverse response r_perp · M r. -/
def across (a b c d x y : Int) : Int := x*(c*x+d*y) - y*(a*x+b*y)

/-- Divide by the squared length of the pattern. -/
def tests (a b c d ε : Int) : Prop :=
  ∀ x y : Int, (x = 1 ∧ (y = 0 ∨ y = 1 ∨ y = -1)) ∨ (x = 0 ∧ y = 1) →
    -(ε*(sq x + sq y)) ≤ across a b c d x y ∧
      across a b c d x y ≤ ε*(sq x + sq y)

theorem entries {a b c d ε : Int} (h : tests a b c d ε) :
    (-ε ≤ b ∧ b ≤ ε) ∧ (-ε ≤ c ∧ c ≤ ε) ∧
    -2*ε ≤ a-d ∧ a-d ≤ 2*ε := by
  have h₁ := h 1 0 (.inl ⟨rfl, .inl rfl⟩)
  have h₂ := h 0 1 (.inr ⟨rfl, rfl⟩)
  have h₃ := h 1 1 (.inl ⟨rfl, .inr (.inl rfl)⟩)
  have h₄ := h 1 (-1) (.inl ⟨rfl, .inr (.inr rfl)⟩)
  simp [sq, across, Int.mul_add] at h₁ h₂ h₃ h₄
  omega

theorem common {a b c d : Int} (h : tests a b c d 0) :
    a = d ∧ b = 0 ∧ c = 0 := by
  have := entries h
  omega

def discriminant (a b c d : Int) := sq (a-d) + 4*(b*c)

/-- For real eigenvalues this discriminant is their squared gap. -/
theorem gap {a b c d ε : Int} (h : tests a b c d ε) :
    discriminant a b c d ≤ 8*sq ε := by
  obtain ⟨⟨bl, bu⟩, ⟨cl, cu⟩, dl, du⟩ := entries h
  have bound (x r : Int) (lo : -r ≤ x) (hi : x ≤ r) : sq x ≤ sq r := by
    have hh := Int.mul_nonneg (show 0 ≤ r+x by omega) (show 0 ≤ r-x by omega)
    simp only [Int.add_mul, Int.mul_sub, Int.mul_comm x r] at hh
    unfold sq
    omega
  have hb := bound b ε bl bu
  have hc := bound c ε cl cu
  have hd := bound (a-d) (2*ε) (by omega) du
  have he : sq (2*ε) = 4*sq ε := by
    have twice (x : Int) : 2*x = x+x := by omega
    simp only [sq, twice, Int.add_mul, Int.mul_add]
    omega
  have hbc := nonneg (b-c)
  simp only [sq, Int.sub_mul, Int.mul_sub, Int.mul_comm c b] at hbc
  unfold discriminant sq at *
  omega

theorem sharp : tests 4 1 1 2 1 ∧ discriminant 4 1 1 2 = 8 := by
  refine ⟨?_, by decide⟩
  rintro x y (⟨rfl, rfl | rfl | rfl⟩ | ⟨rfl, rfl⟩) <;> decide

/-- Two axes miss a speed splitting detected by a copied pattern. -/
theorem split : across 1 0 0 4 1 0 = 0 ∧ across 1 0 0 4 0 1 = 0 ∧
    across 1 0 0 4 1 1 = 3 := by decide

#print axioms recoilCost
#print axioms noTuning
#print axioms entries
#print axioms common
#print axioms gap
#print axioms sharp
#print axioms split
end ObserverGravity.Relational
