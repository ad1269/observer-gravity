import Std

/-!
Conditional first-exit arithmetic for P01. The list contains signed shifts
of the system energy relative to the start, one per nonempty prefix.
Its entries are cumulative, not increments. The operator argument supplying
the prefix hypothesis is outside this file.
-/
namespace ObserverGravity.Excursion

def Source (S : Int → Prop) (σ x : Int) : Prop := S x ∧ S (x + σ)

def Admitted (B : Int → Prop) (shifts : List Int) : Prop :=
  B 0 ∧ ∀ σ ∈ shifts, B σ

/-- At a possible first exit, activity of the word on either input
forces spectral support of both shifted energies. -/
def PrefixSupport (S B : Int → Prop) (E F : Int) (shifts : List Int)
    (activeE activeF : Prop) : Prop :=
  ∀ (pre : List Int) (σ : Int) (post : List Int), shifts = pre ++ σ :: post →
    Admitted B pre → activeE ∨ activeF → S (E + σ) ∧ S (F + σ)

/-- Pairwise form of a strict diameter bound. Empty fibers need no convention. -/
def ExceedsExcluded (S B : Int → Prop) (E F : Int) : Prop :=
  ∀ σ, ¬ B σ → ∀ x y, Source S σ x → Source S σ y →
    (y - x).natAbs < (F - E).natAbs

variable {S B : Int → Prop} {E F D r : Int} {shifts : List Int}
  {activeE activeF : Prop}

theorem firstExit (h₀ : B 0) (hE : S E) (hF : S F)
    (support : PrefixSupport S B E F shifts activeE activeF)
    (active : activeE ∨ activeF) (gap : ExceedsExcluded S B E F) :
    Admitted B shifts := by
  induction shifts with
  | nil => exact ⟨h₀, by simp⟩
  | cons σ rest ih =>
    have head : B σ := by
      have hs := support [] σ rest rfl ⟨h₀, by simp⟩ active
      apply Classical.byContradiction
      intro hout
      exact Nat.lt_irrefl _ (gap σ hout E F ⟨hE, hs.1⟩ ⟨hF, hs.2⟩)
    have tail : Admitted B rest := by
      apply ih
      intro pre τ post heq ok act
      apply support (σ :: pre) τ post (by simp [heq]) _ act
      exact ⟨h₀, by simpa [head] using ok.2⟩
    exact ⟨h₀, by simpa [head] using tail.2⟩

/-- If two energies a distance at least D-r apart can both shift by σ
inside [0,D], then the shift is in the closed band [-r,r]. -/
theorem sharedShift (bounded : ∀ x, S x → 0 ≤ x ∧ x ≤ D)
    {σ x y : Int} (hx : Source S σ x) (hy : Source S σ y)
    (wide : D - r ≤ (y - x).natAbs) : -r ≤ σ ∧ σ ≤ r := by
  have bx := bounded _ hx.1
  have by' := bounded _ hy.1
  have cx := bounded _ hx.2
  have cy := bounded _ hy.2
  omega

theorem band (bounded : ∀ x, S x → 0 ≤ x ∧ x ≤ D)
    (inside : ∀ σ, -r ≤ σ → σ ≤ r → (∃ x, Source S σ x) → B σ)
    (hr : 0 ≤ r) (hE : S E) (hF : S F) (ordered : E ≤ F) (wide : D - r ≤ F - E)
    (support : PrefixSupport S B E F shifts activeE activeF)
    (active : activeE ∨ activeF) : Admitted B shifts := by
  have h₀ : B 0 := inside 0 (by omega) hr ⟨E, hE, by simpa using hE⟩
  apply firstExit h₀ hE hF support active
  intro σ hout x y hx hy
  apply Classical.byContradiction
  intro hsmall
  have hs := sharedShift (r := r) bounded hx hy (by omega)
  exact hout (inside σ hs.1 hs.2 ⟨x, hx⟩)

#print axioms firstExit
#print axioms sharedShift
#print axioms band

end ObserverGravity.Excursion
