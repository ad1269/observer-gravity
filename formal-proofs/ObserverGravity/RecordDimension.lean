import Std

/-!
One compactified coordinate in a finite-horizon record experiment.
The period L is in elementary hops. The integer lifts come from the
comparison model, not from the observer's input. The first statements
give the geometry of the lifted causal diamond. The second group proves
history equality for deterministic one-hop updates on layers, allowing
arbitrary memory and records in the layer type. Neither quantum partial
traces nor the identification of volume growth with dimension is assumed
or proved by the recurrence.
-/
namespace ObserverGravity.RecordDimension

/-- Within less than one period congruence is equality. -/
theorem uniqueLift {L x y : Int} (lo : -L < x-y) (hi : x-y < L)
    (eq : x % L = y % L) : x = y := by
  have h : L ∣ x-y :=
    Int.dvd_iff_emod_eq_zero.mpr (Int.emod_eq_emod_iff_emod_sub_eq_zero.mp eq)
  by_cases j : 0 < x-y
  · have := Int.le_of_dvd j h
    omega
  by_cases k : 0 < -(x-y)
  · have := Int.le_of_dvd k (Int.dvd_neg.mpr h)
    omega
  omega

/-- Coordinate can be reached from the origin by s and can return by T. -/
def inside (T s x : Int) : Prop :=
  -s ≤ x ∧ x ≤ s ∧ -(T-s) ≤ x ∧ x ≤ T-s

theorem vertex {L T s x y : Int} (short : T < L)
    (hx : inside T s x) (hy : inside T s y) (eq : x % L = y % L) :
    x = y := by
  unfold inside at hx hy
  exact uniqueLift (by omega) (by omega) eq

/-- Consecutive layers introduce no extra directed edge, even for odd L. -/
theorem edge {L T s x y k : Int} (short : T < L)
    (hx : inside T s x) (hy : inside T (s+1) y)
    (step : -1 ≤ k ∧ k ≤ 1) (eq : (x+k) % L = y % L) :
    x + k = y := by
  unfold inside at hx hy
  exact uniqueLift (by omega) (by omega) eq

abbrev Hop := {k : Int // -1 ≤ k ∧ k ≤ 1}

def displacement : List Hop → Int
  | [] => 0
  | k :: w => k.val + displacement w

theorem speed (w : List Hop) :
    -(w.length : Int) ≤ displacement w ∧ displacement w ≤ w.length := by
  induction w with
  | nil => simp [displacement]
  | cons k w ih =>
    have h := k.property
    simp only [displacement, List.length_cons]
    omega

theorem shortReturn {L : Int} (w : List Hop) (short : (w.length : Int) < L) :
    displacement w % L = 0 ↔ displacement w = 0 := by
  constructor
  · intro eq
    have := speed w
    apply uniqueLift (L := L) (by omega) (by omega)
    rw [eq, Int.zero_emod]
  · intro eq
    rw [eq, Int.zero_emod]

/-- Group all other coordinates of one layer into S. A nearest-layer
update reads only the three adjacent layers. Internal counters and a
copy of the transcript can be part of S. -/
abbrev Rule (S : Type) := Nat → (Hop → S) → S
variable {S : Type}

def run (rule : Rule S) (init : Int → S) : Nat → Int → S
  | 0, x => init x
  | n+1, x => rule n (fun k => run rule init n (x+k.val))

def seed (marked idle : S) (x : Int) : S := if x = 0 then marked else idle

def wrap (L : Int) (init : Int → S) (x : Int) := init (x % L)

/-- The periodically repeated input gives the quotient dynamics.
Each site can equivalently query its neighbours modulo the period. -/
theorem periodic (rule : Rule S) (init : Int → S) (L : Int) (n : Nat)
    (x y : Int) (same : x % L = y % L) :
    run rule (wrap L init) n x = run rule (wrap L init) n y := by
  induction n generalizing x y with
  | zero => simp only [run, wrap, same]
  | succ n ih =>
    simp only [run]
    apply congrArg (rule n)
    funext k
    apply ih
    rw [Int.add_emod, Int.add_emod y, same]

/-- Images of the marked layer cannot yet influence this layer. -/
theorem before (rule : Rule S) (marked idle : S) (L : Int)
    (n : Nat) (x : Int) (lo : -L + (n : Int) < x) (hi : x + n < L) :
    run rule (wrap L (seed marked idle)) n x = run rule (seed marked idle) n x := by
  induction n generalizing x with
  | zero =>
    have h : x % L = 0 ↔ x = 0 := by
      constructor
      · intro e
        exact uniqueLift (L := L) (by omega) (by omega) (by rw [Int.zero_emod, e])
      · intro e
        rw [e, Int.zero_emod]
    simp only [run, wrap, seed, h]
  | succ n ih =>
    simp only [run]
    apply congrArg (rule n)
    funext k
    have := k.property
    exact ih _ (by omega) (by omega)

theorem transcript (rule : Rule S) (marked idle : S) {T L : Nat} (short : T < L)
    (n : Nat) (limit : n ≤ T) :
    run rule (wrap L (seed marked idle)) n 0 = run rule (seed marked idle) n 0 :=
  before rule marked idle L n 0 (by omega) (by omega)

/-- Finite horizons cannot certify whether this direction wraps.
A classifier may inspect the whole root history through T. -/
theorem noClassifier (rule : Rule S) (marked idle : S) {T L : Nat}
    (short : T < L) (classify : (Fin (T+1) → S) → Bool) :
    ¬ (classify (fun n => run rule (wrap L (seed marked idle)) n.val 0) = true ∧
       classify (fun n => run rule (seed marked idle) n.val 0) = false) := by
  have h : (fun n : Fin (T+1) => run rule (wrap L (seed marked idle)) n.val 0)
      = (fun n : Fin (T+1) => run rule (seed marked idle) n.val 0) :=
    funext fun n => transcript rule marked idle short n.val (Nat.lt_succ_iff.mp n.isLt)
  rw [h]
  rintro ⟨h₁,h₂⟩
  exact Bool.noConfusion (h₁.symm.trans h₂)

def shift : Rule Bool := fun _ layers => layers ⟨1, by decide⟩

theorem shiftValue (init : Int → Bool) (n : Nat) (x : Int) :
    run shift init n x = init (x+n) := by
  induction n generalizing x with
  | zero => simp [run]
  | succ n ih =>
    change run shift init n (x + 1) = _
    rw [ih]
    congr 1
    omega

/-- A single translating pulse distinguishes the models at tick L. -/
theorem sharp (L : Nat) (pos : 0 < L) :
    run shift (wrap L (seed true false)) L 0 = true ∧
    run shift (seed true false) L 0 = false := by
  simp [shiftValue, wrap, seed, Int.emod_self]
  omega

#print axioms uniqueLift
#print axioms vertex
#print axioms edge
#print axioms speed
#print axioms shortReturn
#print axioms periodic
#print axioms before
#print axioms transcript
#print axioms noClassifier
#print axioms shiftValue
#print axioms sharp
end ObserverGravity.RecordDimension
