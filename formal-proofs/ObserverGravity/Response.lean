import Std

/-!
Two probes that are also two sources. Each pair lists their couplings
to one zero-mass mode, after common rescaling to integers. The static
limit producing this Gram matrix is external.
-/
namespace ObserverGravity.Response

abbrev Modes := List (Int × Int)

def aa : Modes → Int
  | [] => 0
  | (x, _) :: xs => x*x + aa xs

def ab : Modes → Int
  | [] => 0
  | (x, y) :: xs => x*y + ab xs

def bb : Modes → Int
  | [] => 0
  | (_, y) :: xs => y*y + bb xs

def gap : Modes → Int
  | [] => 0
  | (x, y) :: xs => (x-y)*(x-y) + gap xs

private theorem square (x : Int) : 0 ≤ x*x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

private theorem nonneg (m : Modes) : 0 ≤ gap m := by
  induction m with
  | nil => exact Int.le_refl _
  | cons p xs ih => exact Int.add_nonneg (square _) ih

theorem contrast (m : Modes) : gap m = aa m + bb m - 2 * ab m := by
  induction m with
  | nil => decide
  | cons p xs ih =>
    obtain ⟨x, y⟩ := p
    simp only [gap, aa, ab, bb, ih, Int.sub_mul, Int.mul_sub, Int.mul_comm y x]
    omega

theorem zero_iff (m : Modes) : gap m = 0 ↔ ∀ p ∈ m, p.1 = p.2 := by
  induction m with
  | nil => simp [gap]
  | cons p xs ih =>
    obtain ⟨x, y⟩ := p
    simp only [gap, List.forall_mem_cons]
    constructor
    · intro h
      have := nonneg xs
      have := square (x-y)
      have zz : (x-y)*(x-y) = 0 := by omega
      have e := (Int.mul_eq_zero.mp zz).elim id id
      exact ⟨Int.sub_eq_zero.mp e, ih.mp (by omega)⟩
    · rintro ⟨h, tail⟩
      change x = y at h
      simp [h, ih.mpr tail]

theorem universal_iff (m : Modes) :
    (aa m = ab m ∧ bb m = ab m) ↔ ∀ p ∈ m, p.1 = p.2 := by
  constructor
  · intro h
    apply (zero_iff m).mp
    rw [contrast]
    omega
  · induction m with
    | nil => exact fun _ => ⟨rfl, rfl⟩
    | cons p xs ih =>
      obtain ⟨x, y⟩ := p
      intro h
      have eq : x = y := h (x,y) (by simp)
      have tail := ih (fun q hq => h q (List.mem_cons_of_mem _ hq))
      simp only [aa, ab, bb, eq, tail.1, tail.2, and_self]

theorem equalDiagonalsInsufficient :
    ∃ m, aa m = bb m ∧ aa m ≠ ab m ∧ 0 < ab m :=
  ⟨[(2,2), (1,-1)], by decide⟩

#print axioms contrast
#print axioms zero_iff
#print axioms universal_iff
#print axioms equalDiagonalsInsufficient
end ObserverGravity.Response
