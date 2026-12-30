import Std

/-!
P01. Two bits A,B with a strict A port. Work in an apparatus energy basis.
We need only the diagonal B blocks of the Heisenberg effects, since the
witnesses are B eigenstates. No positivity or unitarity is needed for the
obstruction. The scalar laws below suffice for the matrix-entry calculation.
-/
namespace ObserverGravity.Port

def energy (w g : Int) (a b : Bool) : Int :=
  (if a then w else 0) + (if b then w else 0) + (if a && b then g else 0)

variable {D K : Type} {w g : Int} {e : D → Int}

abbrev Site (D : Type) := Bool × D

def total (w g : Int) (e : D → Int) (b : Bool) (x : Site D) : Int :=
  energy w g x.1 b + e x.2

/-- Every nonzero matrix entry of a strictly local conserving gate must
balance the same apparatus transition for both settings of B. -/
theorem selection (hg : 0 < g) (x y : Site D)
    (h : ∀ b, total w g e b x = total w g e b y) :
    x.1 = y.1 ∧ e x.2 = e y.2 := by
  have h₀ := h false
  have h₁ := h true
  cases hx : x.1 <;> cases hy : y.1 <;>
    simp [total, energy, hx, hy] at h₀ h₁ ⊢ <;> omega

variable [Zero K] [Add K] [Mul K]

structure Scalars (K : Type) [Zero K] [Add K] [Mul K] where
  star : K → K
  star_zero : star 0 = 0
  zero_mul : ∀ x : K, 0 * x = 0
  mul_zero : ∀ x : K, x * 0 = 0
  zero_add_zero : (0 : K) + 0 = 0

abbrev Effect (D K : Type) := Bool → Site D → Site D → K

structure Blind (M : Effect D K) : Prop where
  block : ∀ b i j, i.1 ≠ j.1 → M b i j = 0
  same : ∀ b i j, M b i j = M false i j

def detector (F : D → D → K) : Effect D K :=
  fun _ i j => if i.1 = j.1 then F i.2 j.2 else 0

/-- U x i denotes the amplitude from i to x, independent of B.
For U† M U use the list of all ordered output pairs. Any sublist
also preserves blindness. A wait multiplies by a function of the gap. -/
inductive Step (w g : Int) (e : D → Int) (K : Type) [Zero K] where
  | gate (U : Site D → Site D → K)
      (balanced : ∀ x i, U x i ≠ 0 → ∀ b, total w g e b x = total w g e b i)
      (pairs : List (Site D × Site D))
  | wait (phase : Int → K)

def pull (s : Scalars K) (op : Step w g e K) (M : Effect D K) : Effect D K :=
  match op with
  | .gate U _ pairs => fun b i j =>
      (pairs.map fun p => s.star (U p.1 i) * M b p.1 p.2 * U p.2 j).sum
  | .wait phase => fun b i j =>
      phase (total w g e b i - total w g e b j) * M b i j

theorem pullBlind (hg : 0 < g) (s : Scalars K) (op : Step w g e K)
    {M : Effect D K} (h : Blind M) : Blind (pull s op M) := by
  cases op with
  | wait phase =>
    constructor
    · intro b i j hij
      simp only [pull, h.block b i j hij, s.mul_zero]
    · intro b i j
      by_cases hij : i.1 = j.1
      · have gap : total w g e b i - total w g e b j =
            total w g e false i - total w g e false j := by
          unfold total
          rw [hij]
          omega
        simp only [pull, gap, h.same b i j]
      · simp only [pull, h.block _ i j hij, s.mul_zero]
  | gate U balanced pairs =>
    constructor
    · intro b i j hij
      simp only [pull]
      induction pairs with
      | nil => rfl
      | cons p ps ih =>
        simp only [List.map_cons, List.sum_cons, ih]
        by_cases h₁ : U p.1 i = 0
        · simp only [h₁, s.star_zero, s.zero_mul, s.zero_add_zero]
        by_cases h₂ : U p.2 j = 0
        · simp only [h₂, s.mul_zero, s.zero_add_zero]
        have hp : p.1.1 ≠ p.2.1 := by
          rw [(selection hg _ _ (balanced _ _ h₁)).1,
              (selection hg _ _ (balanced _ _ h₂)).1]
          exact hij
        simp only [h.block b _ _ hp, s.mul_zero, s.zero_mul, s.zero_add_zero]
    · intro b i j
      simp only [pull, h.same b]

/-- All diagonal B blocks agree and off-diagonal A entries vanish,
even when the final detector probes the entire apparatus. -/
theorem historyBlind (hg : 0 < g) (s : Scalars K)
    (ops : List (Step w g e K)) (F : D → D → K) :
    Blind (ops.foldr (pull s) (detector F)) := by
  induction ops with
  | nil =>
    constructor
    · intro b i j hij
      simp [detector, hij]
    · intros
      rfl
  | cons op ops ih => exact pullBlind hg s op ih

/-- A degenerate pointer can copy A reversibly. -/
def copy (x : Site Bool) : Site Bool := (x.1, x.1 ^^ x.2)

theorem copyControl (w g : Int) (x : Site Bool) (b : Bool) :
    copy (copy x) = x ∧ (copy (x.1, false)).2 = x.1 ∧
    total w g (fun _ => 0) b (copy x) = total w g (fun _ => 0) b x := by
  rcases x with ⟨a,d⟩
  cases a <;> cases d <;> exact ⟨rfl, rfl, rfl⟩

/-- Sharp basis gap on the fibers of the copy record. -/
theorem sharpGap (hw : 0 ≤ w) (hg : 0 < g) :
    (∀ a b c, energy w g a b - energy w g a c ≤ w + g) ∧
    energy w g true true - energy w g true false = w + g := by
  constructor
  · intro a b c
    cases a <;> cases b <;> cases c <;> simp [energy] <;> omega
  · simp [energy]
    omega

/-- Grant every final apparatus matrix element for every allowed history.
The caller may also read A exactly. -/
def record (w g : Int) (e : D → Int) (s : Scalars K) (a b : Bool) :
    Bool × (List (Step w g e K) → (D → D → K) → D → D → K) :=
  (a, fun ops F i j => (ops.foldr (pull s) (detector F)) b (a,i) (a,j))

theorem noDecoder (hw : 0 ≤ w) (hg : 0 < g) (e : D → Int) (s : Scalars K) :
    ¬ ∃ f : _ → Int, ∀ a b, f (record w g e s a b) = energy w g a b := by
  rintro ⟨f, h⟩
  have eq : record w g e s true true = record w g e s true false := by
    apply Prod.ext
    · rfl
    · funext ops F i j
      exact (historyBlind hg s ops F).same true (true,i) (true,j)
  have h₀ := h true false
  have h₁ := h true true
  rw [eq] at h₁
  have gap := (sharpGap hw hg).2
  omega

#print axioms selection
#print axioms pullBlind
#print axioms historyBlind
#print axioms copyControl
#print axioms sharpGap
#print axioms noDecoder

end ObserverGravity.Port
