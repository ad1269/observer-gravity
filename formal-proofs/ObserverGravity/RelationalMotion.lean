import ObserverGravity.Junction

/-!
P09d.13 and R1k/R3k. Integer reductions after clearing common denominators.

T78 tests the extra releasing vertex only on the original additive offsets.
T81 uses a symmetric bilinear reading table on signed batches of standards.
The cone comparison and availability of mixtures are physical hypotheses.
No spatial labels, speeds, coordinates or metric signature enter the cone test.
Real completions, dimension counts and the dynamics of the apparatus are outside
the formal statements.
-/

namespace ObserverGravity.RelationalMotion

/-- Adding a split that lowers the head, on top of all three raising
    splits, removes the real offsets in the integer reduction. -/
theorem releasing (u v w d : Int) :
    (Junction.Flips u v w d ∧ u-v-w = -d) ↔
      u = 0 ∧ v = 0 ∧ w = 0 ∧ d = 0 := by
  rw [Junction.threeFlips]
  omega

/-- The same four equations retain the all-ones assignment modulo two. -/
theorem releasingParity :
    ((1 : Int)-1-1-1) % 2 = 0 ∧ ((1 : Int)-1-1+1) % 2 = 0 := by
  decide

section Batches

abbrev Batch (r : Nat) := Fin r → Int

variable {r : Nat}

def mix (k : Int) (u v : Batch r) : Batch r :=
  fun i => k * u i + v i

/-- Every standard is used at least once. -/
def Interior (a : Batch r) : Prop := ∀ i, 1 ≤ a i

/-- Basic test on one pair of composites. Positive masses and cross reading
    at least their product imply the cleared squared inequality. -/
theorem comparison (m n b : Int) (hm : 0 < m) (hn : 0 < n) (h : m*n ≤ b) :
    (m*m)*(n*n) ≤ b*b := by
  have h' := Int.le_of_lt (Int.mul_pos hm hn)
  have k := Int.mul_le_mul h h h' (Int.le_trans h' h)
  simpa only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] using k

/-- For common denominator d and a measured squared ratio p/d ≥ 1,
    the test needs no integer square root of either diagonal entry. -/
theorem ratioComparison (p d xx yy xy : Int) (hd : 0 < d) (hp : d ≤ p)
    (hx : 0 < xx) (hy : 0 < yy)
    (reading : d * (xy*xy) = p * (xx*yy)) : xx*yy ≤ xy*xy := by
  apply Int.le_of_mul_le_mul_left _ hd
  rw [reading]
  exact Int.mul_le_mul_of_nonneg_right hp (Int.le_of_lt (Int.mul_pos hx hy))

/-- Symmetry is reciprocity. Linearity in the other slot follows. -/
structure Table (r : Nat) where
  b : Batch r → Batch r → Int
  sym : ∀ x y, b x y = b y x
  lin : ∀ k x y z, b (mix k x y) z = k * b x z + b y z

variable (T : Table r)

theorem linRight (k : Int) (x y z : Batch r) :
    T.b z (mix k x y) = k * T.b z x + T.b z y := by
  rw [T.sym, T.lin, T.sym x z, T.sym y z]

/-- The composite comparison uses only admissible positive batches. -/
def Consistent : Prop :=
  ∀ x y, Interior x → Interior y → T.b x x * T.b y y ≤ T.b x y * T.b x y

/-- Each batch supplies an observer whose relative readings agree with
    its aggregate row. Testing crossed readings in both directions avoids
    identifying units at different observers. These hypotheses are on
    positive batches only. -/
theorem fromRatios (report : Batch r → Batch r → Int)
    (pos : ∀ x, Interior x → 0 < report x x)
    (diag : ∀ x, Interior x → 0 < T.b x x)
    (cal : ∀ x y, Interior x → Interior y →
      report x x * T.b x y = report x y * T.b x x)
    (crossed : ∀ x y, Interior x → Interior y →
      report x x * report y y ≤ report x y * report y x) : Consistent T := by
  intro x y hx hy
  have u := cal x y hx hy
  have v := cal y x hy hx
  rw [T.sym y x] at v
  apply ratioComparison _ _ _ _ _ (Int.mul_pos (pos x hx) (pos y hy))
    (crossed x y hx hy) (diag x hx) (diag y hy)
  have q : (report x x * T.b x y) * (report y y * T.b x y) =
      (report x y * T.b x x) * (report y x * T.b y y) := by rw [u,v]
  simpa only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] using q

/-- The signed quadratic test in an arbitrary direction. -/
def gram (a w : Batch r) : Int := T.b a w * T.b a w - T.b a a * T.b w w

private theorem boundBelow (w : Batch r) : ∃ n : Int, 1 ≤ n ∧ ∀ i, 1 ≤ n + w i := by
  induction r with
  | zero => exact ⟨1, by decide, fun i => Fin.elim0 i⟩
  | succ r ih =>
    obtain ⟨n,hn,hw⟩ := ih (fun i => w i.succ)
    refine ⟨n + (w 0).natAbs, by omega, ?_⟩
    intro i
    cases i using Fin.cases with
    | zero => omega
    | succ i =>
      have k := hw i
      omega

theorem shiftInside {a : Batch r} (ha : Interior a) (w : Batch r) :
    ∃ n : Int, 1 ≤ n ∧ Interior (mix n a w) := by
  obtain ⟨n,hn,hw⟩ := boundBelow w
  refine ⟨n,hn,?_⟩
  intro i
  unfold mix
  have h := Int.mul_le_mul_of_nonneg_left (ha i) (show 0 ≤ n by omega)
  rw [Int.mul_one] at h
  have := hw i
  omega

/-- Adding any multiple of the anchor to the signed batch leaves its
    Gram defect unchanged. The equality also transports additive errors. -/
theorem shiftGram (a w : Batch r) (n : Int) :
    gram T a (mix n a w) = gram T a w := by
  unfold gram
  rw [linRight, T.lin, linRight, linRight, T.sym w a]
  simp only [Int.mul_add, Int.add_mul, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  omega

theorem gramNonnegative (h : Consistent T) {a : Batch r} (ha : Interior a)
    (w : Batch r) : 0 ≤ gram T a w := by
  obtain ⟨n,_,hn⟩ := shiftInside ha w
  rw [← shiftGram T a w n]
  have := h a _ ha hn
  unfold gram
  omega

theorem transverse (h : Consistent T) {a : Batch r} (ha : Interior a)
    (hp : 0 < T.b a a) (w : Batch r) (hw : T.b a w = 0) : T.b w w ≤ 0 := by
  have q := gramNonnegative T h ha w
  unfold gram at q
  rw [hw, Int.zero_mul] at q
  exact Int.nonpos_of_mul_nonpos_left (by rw [Int.mul_comm]; omega) hp

private theorem linearBound (c d : Int) (h : ∀ n : Int, n*c ≤ d) : c = 0 := by
  have h0 := h 0
  rw [Int.zero_mul] at h0
  by_cases k : c > 0
  · have h1 := h (d+1)
    have h2 := Int.mul_le_mul_of_nonneg_left (show 1 ≤ c by omega) (show 0 ≤ d+1 by omega)
    rw [Int.mul_one] at h2
    omega
  · by_cases l : c < 0
    · have h1 := h (-(d+1))
      rw [Int.neg_mul, ← Int.mul_neg] at h1
      have h2 := Int.mul_le_mul_of_nonneg_left (show 1 ≤ -c by omega) (show 0 ≤ d+1 by omega)
      rw [Int.mul_one] at h2
      omega
    · omega

/-- Equality in the signed Gram inequality means the two reading
    columns are proportional, including their responses to other standards.
    Proof by perturbing a zero direction by every signed batch. -/
theorem zeroGram (h : Consistent T) {a : Batch r} (ha : Interior a)
    {w : Batch r} (hw : gram T a w = 0) (z : Batch r) :
    T.b a a * T.b w z = T.b a w * T.b a z := by
  have vanish := linearBound
    (T.b a a * T.b w z + T.b a a * T.b w z - (T.b a w * T.b a z + T.b a w * T.b a z))
    (gram T a z) (by
      intro n
      have base := gramNonnegative T h ha (mix n w z)
      have q : n * (n * gram T a w) = 0 := by rw [hw, Int.mul_zero, Int.mul_zero]
      unfold gram at *
      rw [linRight, T.lin, linRight, linRight, T.sym z w] at base
      simp only [Int.mul_add, Int.add_mul, Int.mul_sub, Int.mul_assoc, Int.mul_left_comm,
        Int.mul_comm] at base q ⊢
      omega)
  omega

/-- Nondegeneracy is required only after quotienting out invisible directions. -/
def Separated : Prop :=
  ∀ w, (∀ z, T.b w z = 0) → w = (fun _ => 0)

theorem strictTransverse (h : Consistent T) (sep : Separated T)
    {a : Batch r} (ha : Interior a) (hp : 0 < T.b a a)
    (w : Batch r) (hne : w ≠ (fun _ => 0)) (hw : T.b a w = 0) : T.b w w < 0 := by
  have nonpos := transverse T h ha hp w hw
  by_cases q : T.b w w = 0
  · have hz : gram T a w = 0 := by simp [gram, q, hw]
    exfalso
    apply hne
    apply sep
    intro z
    have k := zeroGram T h ha hz z
    rw [hw, Int.zero_mul] at k
    exact (Int.mul_eq_zero.mp k).resolve_left (Int.ne_of_gt hp)
  · omega

/-- Two arbitrary integer coefficients, for a transverse projection
    without division by the anchor norm. -/
def combo (n m : Int) (x y : Batch r) := mix n x (mix (m-1) y y)

theorem comboLeft (n m : Int) (x y z : Batch r) :
    T.b (combo n m x y) z = n * T.b x z + m * T.b y z := by
  unfold combo
  rw [T.lin, T.lin, Int.sub_mul, Int.one_mul]
  omega

theorem comboRight (n m : Int) (x y z : Batch r) :
    T.b z (combo n m x y) = n * T.b z x + m * T.b z y := by
  rw [T.sym, comboLeft, T.sym x z, T.sym y z]

/-- Once one interior standard has positive norm, every direction
    perpendicular to ANY positive-norm standard is nonpositive.
    In particular that standard may itself be a single seed. -/
theorem anyTransverse (h : Consistent T) {a : Batch r} (ha : Interior a)
    (hp : 0 < T.b a a) {x : Batch r} (hx : 0 < T.b x x)
    (w : Batch r) (hw : T.b x w = 0) : T.b w w ≤ 0 := by
  let u := T.b a x
  let v := T.b a w
  have u2 : 0 < u*u := by
    have l := gramNonnegative T h ha x
    unfold gram at l
    have := Int.mul_pos hp hx
    unfold u
    omega
  have v2 : 0 ≤ v*v := by
    rw [← Int.natAbs_mul_self]
    exact Int.ofNat_nonneg _
  have t : T.b a (combo u (-v) w x) = 0 := by
    rw [comboRight, Int.neg_mul]
    change u*v + -(v*u) = 0
    rw [Int.mul_comm v u]
    omega
  have l := transverse T h ha hp _ t
  rw [comboLeft, comboRight, comboRight, T.sym w x, hw] at l
  simp only [Int.mul_zero, Int.add_zero, Int.zero_add, Int.neg_mul, Int.mul_neg,
    Int.neg_neg, ← Int.mul_assoc] at l
  have := Int.mul_nonneg v2 (Int.le_of_lt hx)
  exact Int.nonpos_of_mul_nonpos_left (by rw [Int.mul_comm]; omega) u2

theorem anyGram (h : Consistent T) {a : Batch r} (ha : Interior a)
    (hp : 0 < T.b a a) {x : Batch r} (hx : 0 < T.b x x)
    (w : Batch r) : 0 ≤ gram T x w := by
  let u := T.b x x
  let v := T.b x w
  have t : T.b x (combo u (-v) w x) = 0 := by
    rw [comboRight, Int.neg_mul]
    change u*v + -(v*u) = 0
    rw [Int.mul_comm v u]
    omega
  have l := anyTransverse T h ha hp hx _ t
  rw [comboLeft, t, Int.mul_zero, Int.add_zero, comboRight, T.sym w x, Int.neg_mul] at l
  have k := Int.nonpos_of_mul_nonpos_left (by rw [Int.mul_comm]; exact l)
    (show 0 < u from hx)
  unfold gram
  unfold u v at k
  omega

/-- A linear midpoint cannot have the same norm as its two endpoints
    if their reciprocal reading strictly exceeds that norm. -/
theorem midpoint (u v w : Batch r) (d : Int) (hu : T.b u u = d)
    (hv : T.b v v = d) (hw : T.b w w = d)
    (mid : mix 1 u v = mix 1 w w) : T.b u v = d := by
  have q := congrArg (fun x => T.b x x) mid
  dsimp at q
  simp only [T.lin, linRight, Int.one_mul, T.sym v u, hu, hv, hw] at q
  omega

/-- The projection norm is determined by the observer table. For any
    equal projection norms, the change in measured energy multiplied
    by the energy sum is the calibrated squared-mass difference. -/
theorem clockGap (x u v : Batch r) (same : gram T x u = gram T x v) :
    (T.b x v - T.b x u) * (T.b x v + T.b x u) =
      T.b x x * (T.b v v - T.b u u) := by
  unfold gram at same
  rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_sub, Int.mul_comm (T.b x u) (T.b x v)]
  omega

end Batches

/-- An explicit three-label test. Every distinct pair has a larger
    reading than a label's self-reading. -/
private def three (x y : Batch 3) : Int :=
  x 0*(y 0+2*y 1+8*y 2) + x 1*(2*y 0+y 1+2*y 2) + x 2*(8*y 0+2*y 1+y 2)

def exampleTable : Table 3 where
  b := three
  sym x y := by
    simp only [three, Int.mul_add, Int.add_mul, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
    omega
  lin k x y z := by
    simp only [three, mix, Int.mul_add, Int.add_mul, Int.mul_assoc]
    omega

def standard (i : Fin 3) : Batch 3 := fun j => if j=i then 1 else 0

theorem pairSuccess : (∀ i, exampleTable.b (standard i) (standard i) = 1) ∧
    (∀ i j, i ≠ j → exampleTable.b (standard i) (standard j) > 1) := by
  decide

/-- Combining the two end labels gives squared reading 16 below 18.
    The same failure occurs even if every label must be present. -/
theorem compositeFailure :
    let x := mix 1 (standard 0) (standard 2)
    let y := standard 1
    gram exampleTable x y = -2 ∧
    gram exampleTable (mix 1 x y) (mix 2 y x) = -2 := by
  decide

theorem notConsistent : ¬ Consistent exampleTable := by
  intro h
  have q := h (fun _ => 1) (fun i => if i = 1 then 2 else 1)
    (by unfold Interior; decide) (by unfold Interior; decide)
  revert q
  decide

/-- A separated two-standard table satisfying the aggregate tests.
    This is a nontrivial positive example, independent of any dynamics. -/
private def two (x y : Batch 2) : Int :=
  x 0*y 0 + x 1*y 1 + 2*(x 0*y 1 + x 1*y 0)

def pairTable : Table 2 where
  b := two
  sym x y := by
    simp only [two, Int.mul_comm]
    omega
  lin k x y z := by
    simp only [two, mix, Int.mul_add, Int.add_mul, Int.mul_assoc,
      Int.mul_left_comm, Int.mul_comm]
    omega

theorem pairGram (x y : Batch 2) :
    gram pairTable x y = 3 * ((x 0*y 1 - x 1*y 0) * (x 0*y 1 - x 1*y 0)) := by
  simp only [gram, pairTable, two, Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul,
    Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  omega

theorem pairAdmissible : Consistent pairTable ∧ Separated pairTable ∧
    0 < pairTable.b (fun _ => 1) (fun _ => 1) := by
  refine ⟨?_, ?_, by decide⟩
  · intro x y _ _
    have q : 0 ≤ gram pairTable x y := by
      rw [pairGram]
      apply Int.mul_nonneg (by decide)
      rw [← Int.natAbs_mul_self]
      exact Int.ofNat_nonneg _
    unfold gram at q
    omega
  · intro w hw
    have q := hw (fun i => if i = 0 then 1 else 0)
    have h := hw (fun i => if i = 1 then 1 else 0)
    simp [pairTable, two] at q h
    funext i
    cases i using Fin.cases with
    | zero => omega
    | succ j =>
      have e : ∀ k : Fin 1, k.succ = (1 : Fin 2) := by decide
      rw [e]
      omega

#print axioms releasing
#print axioms releasingParity
#print axioms comparison
#print axioms ratioComparison
#print axioms linRight
#print axioms fromRatios
#print axioms shiftInside
#print axioms shiftGram
#print axioms gramNonnegative
#print axioms transverse
#print axioms zeroGram
#print axioms strictTransverse
#print axioms comboLeft
#print axioms comboRight
#print axioms anyTransverse
#print axioms anyGram
#print axioms midpoint
#print axioms clockGap
#print axioms pairSuccess
#print axioms compositeFailure
#print axioms notConsistent
#print axioms pairGram
#print axioms pairAdmissible

end ObserverGravity.RelationalMotion
