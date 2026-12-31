import Std

/-!
R2c. Three complete spectral resolutions on one multiplicity space.
After removing a common offset, energy n has colour n mod 3. For a
given colour, a vector orthogonal to every other level of that colour
lies in level n. Levels farther than two apart are orthogonal.

The cut F n spans ALL levels at most n (double orthogonal complement).
Orthogonal projections onto these ordinary spans, orthogonality under
addition and subtraction, and the spectral hypotheses are inputs.
No joint eigenspaces or commuting spectral resolutions are assumed.
The quantum measurement and frequency arguments are outside this file.
-/
namespace ObserverGravity.ClassicalSpectrum

variable {V : Type}

def cut (E : Int → V → Prop) (orth : V → V → Prop) (n : Int) (x : V) : Prop :=
  ∀ y, (∀ k z, k ≤ n → E k z → orth z y) → orth x y

structure Frame (V : Type) where
  E : Int → V → Prop
  orth : V → V → Prop
  plus : V → V → V
  comm : ∀ x y, plus x y = plus y x
  symm : ∀ {x y}, orth x y → orth y x
  combine : ∀ {x y z}, orth x z → orth y z → orth (plus x y) z
  remove : ∀ {x y z}, orth (plus x y) z → orth x z → orth y z
  project : ∀ n x, ∃ y z, x = plus y z ∧ cut E orth n y ∧
    ∀ w, cut E orth n w → orth z w
  complete : ∀ n x, (∀ k y, k % 3 = n % 3 → k ≠ n → E k y → orth x y) → E n x
  band : ∀ {i j x y}, i + 2 < j → E i x → E j y → orth x y

namespace Frame
variable (f : Frame V)

abbrev F := cut f.E f.orth

def layer (n : Int) (x : V) : Prop :=
  f.F n x ∧ ∀ y, f.F (n-1) y → f.orth x y

theorem nested {n m : Int} {x : V} (le : n ≤ m) (h : f.F n x) : f.F m x :=
  fun y hy => h y fun k z hk => hy k z (Int.le_trans hk le)

theorem inside {n : Int} {x : V} (hx : f.E n x) : f.F n x :=
  fun _ hy => hy n x (Int.le_refl n) hx

theorem apart {n m : Int} {x y : V} (h : n + 2 < m)
    (hx : f.F n x) (hy : f.E m y) : f.orth x y :=
  hx y fun _ _ hk hz => f.band (by omega) hz hy

/-- Every layer lies in three consecutive eigenspaces. -/
theorem ladder {n m : Int} {x : V} (lo : n ≤ m) (hi : m ≤ n+2)
    (hx : f.layer n x) : f.E m x := by
  apply f.complete
  intro k y colour other hy
  by_cases h : k < n
  · exact hx.2 y (f.nested (by omega) (f.inside hy))
  · exact f.apart (by omega) hx.1 hy

theorem orthogonal {i j : Int} {x y : V} (h : i < j)
    (hx : f.layer i x) (hy : f.layer j y) : f.orth x y :=
  f.symm (hy.2 x (f.nested (by omega) hx.1))

theorem split {n : Int} {x : V} (hx : f.F n x) :
    ∃ y z, x = f.plus y z ∧ f.F (n-1) y ∧ f.layer n z := by
  obtain ⟨y,z,eq,low,perp⟩ := f.project (n-1) x
  refine ⟨y,z,eq,low,?_,perp⟩
  rw [eq] at hx
  have fy : f.F n y := f.nested (by omega) low
  exact fun w hw => f.remove (hx w hw) (fy w hw)

theorem closed {n : Int} {x y : V} (hx : f.E n x) (hy : f.E n y) :
    f.E n (f.plus x y) := by
  apply f.complete
  intro k z colour other hz
  rcases Int.lt_or_gt_of_ne other with h | h
  · exact f.combine (f.symm (f.band (by omega) hz hx))
      (f.symm (f.band (by omega) hz hy))
  · exact f.combine (f.band (by omega) hx hz) (f.band (by omega) hy hz)

/-- Exact decomposition into pairwise orthogonal common layers. -/
theorem resolution (n : Int) (x : V) :
    f.E n x ↔ ∃ a b c, x = f.plus (f.plus a b) c ∧
      f.layer (n-2) a ∧ f.layer (n-1) b ∧ f.layer n c := by
  constructor
  · intro hx
    obtain ⟨y,c,eq,fy,lc⟩ := f.split (f.inside hx)
    obtain ⟨a,b,eq',fa,lb⟩ := f.split fy
    rw [show n-1-1 = n-2 by omega] at fa
    rw [eq'] at eq
    refine ⟨a,b,c,eq,⟨fa,?_⟩,lb,lc⟩
    intro w hw
    have ow := f.symm (f.apart (by omega) hw hx)
    rw [eq] at ow
    have ob := lb.2 w (f.nested (by omega) hw)
    have oc := lc.2 w (f.nested (by omega) hw)
    rw [f.comm (f.plus a b) c, f.comm a b] at ow
    exact f.remove (f.remove ow oc) ob
  · rintro ⟨a,b,c,rfl,la,lb,lc⟩
    exact f.closed (f.closed (f.ladder (by omega) (by omega) la)
      (f.ladder (by omega) (by omega) lb)) (f.ladder (by omega) (by omega) lc)

#print axioms ladder
#print axioms orthogonal
#print axioms resolution
end Frame
end ObserverGravity.ClassicalSpectrum
