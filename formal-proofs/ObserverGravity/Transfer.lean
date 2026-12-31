import ObserverGravity.GaussRecord

/-!
P09d.11, R1i and R3i. Integer units after clearing denominators.
Diagonal labels, local balance and reference calibration are inputs.
No Hamiltonian construction or physical realizability is proved here.
-/

namespace ObserverGravity.Transfer

variable {V P L : Type}

inductive Walk (edge : V → V → Prop) (root : V) : V → Nat → Prop
  | start : Walk edge root root 0
  | step {x y n} : Walk edge root x n → (edge x y ∨ edge y x) →
      Walk edge root y (n+1)

section Port

/-- A matrix component between simultaneous cell and port eigenstates.
    The label L permits distinct gates and real or imaginary components. -/
abbrev Gates (V P L : Type) := L → V → P → V → P → Int

def mismatch (F : V → Int) (f : P → Int) (x : V) (i : P) (y : V) (j : P) :=
  (F y + f j) - (F x + f i)

def Conserves (M : Gates V P L) (F : V → Int) (f : P → Int) :=
  ∀ k x i y j, M k x i y j * mismatch F f x i y j = 0

def defect (d b : Int) (Q E : V → Int) (x : V) := d * Q x - b * E x

def Calibrated (d b : Int) (q e : P → Int) :=
  ∀ i j, d * (q j - q i) = b * (e j - e i)

def active (M : Gates V P L) (x y : V) :=
  ∃ k i j, M k x i y j ≠ 0

variable {M : Gates V P L} {Q E : V → Int} {q e : P → Int} {d b : Int}

/-- Entrywise reduction of the two additive commutators. -/
theorem portIdentity (cal : Calibrated d b q e) (Q E : V → Int)
    (x : V) (i : P) (y : V) (j : P) (z : Int) :
    z * (defect d b Q E y - defect d b Q E x) =
      d * (z * mismatch Q q x i y j) - b * (z * mismatch E e x i y j) := by
  rw [Int.mul_left_comm d z, Int.mul_left_comm b z, ← Int.mul_sub]
  congr 1
  have ref := cal i j
  simp only [mismatch, defect, Int.mul_sub, Int.mul_add] at ref ⊢
  omega

/-- The remaining freedom is an offset on each connected component. -/
theorem portIff (d0 : d ≠ 0) (cal : Calibrated d b q e) (energy : Conserves M E e) :
    Conserves M Q q ↔
      ∀ x y n, Walk (active M) x y n → defect d b Q E y = defect d b Q E x := by
  constructor
  · intro charge
    have one : ∀ x y, active M x y → defect d b Q E y = defect d b Q E x := by
      rintro x y ⟨k,i,j,nz⟩
      have id := portIdentity cal Q E x i y j (M k x i y j)
      rw [energy, charge, Int.mul_zero, Int.mul_zero, Int.sub_zero] at id
      exact Int.sub_eq_zero.mp ((Int.mul_eq_zero.mp id).resolve_left nz)
    intro x y n chain
    induction chain with
    | start => rfl
    | @step a b _ _ side ih =>
      rcases side with h | h
      · exact (one a b h).trans ih
      · exact (one b a h).symm.trans ih
  · intro const k x i y j
    by_cases h : M k x i y j = 0
    · rw [h, Int.zero_mul]
    · have path : Walk (active M) x y 1 :=
        .step .start (.inl ⟨k,i,j,h⟩)
      have id := portIdentity cal Q E x i y j (M k x i y j)
      rw [const x y 1 path, energy, Int.sub_self, Int.mul_zero, Int.mul_zero,
        Int.sub_zero] at id
      exact (Int.mul_eq_zero.mp id.symm).resolve_left d0

theorem anchored (d0 : d ≠ 0) (cal : Calibrated d b q e)
    (energy : Conserves M E e) (charge : Conserves M Q q)
    {r : V} (zero : defect d b Q E r = 0)
    (connected : ∀ x, ∃ n, Walk (active M) r x n) (x : V) :
    d * Q x = b * E x := by
  obtain ⟨n,path⟩ := connected x
  exact Int.sub_eq_zero.mp (((portIff d0 cal energy).mp charge r x n path).trans zero)

def Within (δ t : Int) := -δ ≤ t ∧ t ≤ δ

def Residual (M : Gates V P L) (F : V → Int) (f : P → Int) (δ : Int) :=
  ∀ k x i y j, Within δ (M k x i y j * mismatch F f x i y j)

def supported (M : Gates V P L) (m : Int) (x y : V) :=
  ∃ k i j, m ≤ M k x i y j ∨ M k x i y j ≤ -m

private theorem shrink {z m δ t : Int} (m0 : 0 < m)
    (large : m ≤ z ∨ z ≤ -m) (h : Within δ (z * t)) : Within δ (m * t) := by
  have δ0 : 0 ≤ δ := by
    have bounds := Int.le_trans h.1 h.2
    omega
  have mono (a : Int) (lo : m ≤ a) (term : Within δ (a*t)) : Within δ (m*t) := by
    rcases Int.le_total 0 t with pos | neg
    · exact ⟨Int.le_trans (Int.neg_nonpos_of_nonneg δ0) (Int.mul_nonneg (Int.le_of_lt m0) pos),
        Int.le_trans (Int.mul_le_mul_of_nonneg_right lo pos) term.2⟩
    · exact ⟨Int.le_trans term.1 (Int.mul_le_mul_of_nonpos_right lo neg),
        Int.le_trans (Int.mul_nonpos_of_nonneg_of_nonpos (Int.le_of_lt m0) neg) δ0⟩
  rcases large with pos | neg
  · exact mono z pos h
  · apply mono (-z)
    · simpa using Int.neg_le_neg neg
    · rw [Int.neg_mul]
      exact ⟨Int.neg_le_neg h.2, by simpa using Int.neg_le_neg h.1⟩

/-- Robustness for entries of magnitude at least m. The error budgets
    apply separately to every component of the two commutators. -/
theorem edgeEstimate {m εQ εE : Int}
    (m0 : 0 < m) (d0 : 0 < d) (b0 : 0 ≤ b) (cal : Calibrated d b q e)
    (energy : Residual M E e εE) (charge : Residual M Q q εQ)
    {x y : V} (link : supported M m x y) :
    Within (d*εQ+b*εE) (m * (defect d b Q E y - defect d b Q E x)) := by
  obtain ⟨k,i,j,large⟩ := link
  have hq := charge k x i y j
  have he := energy k x i y j
  apply shrink m0 large
  rw [portIdentity cal Q E x i y j]
  have ql := Int.mul_le_mul_of_nonneg_left hq.1 (Int.le_of_lt d0)
  have qu := Int.mul_le_mul_of_nonneg_left hq.2 (Int.le_of_lt d0)
  have el := Int.mul_le_mul_of_nonneg_left he.1 b0
  have eu := Int.mul_le_mul_of_nonneg_left he.2 b0
  simp only [Int.mul_neg] at ql el
  unfold Within
  constructor <;> omega

theorem pathEstimate {m εQ εE : Int}
    (m0 : 0 < m) (d0 : 0 < d) (b0 : 0 ≤ b) (cal : Calibrated d b q e)
    (energy : Residual M E e εE) (charge : Residual M Q q εQ)
    {x y : V} {n : Nat} (path : Walk (supported M m) x y n) :
    Within (↑n*(d*εQ+b*εE)) (m * (defect d b Q E y - defect d b Q E x)) := by
  induction path with
  | start => simp [Within]
  | @step a c n _ side ih =>
    rw [Int.ofNat_succ, Int.add_mul, Int.one_mul]
    rcases side with h | h
    · have t := edgeEstimate m0 d0 b0 cal energy charge h
      simp only [Within, Int.mul_sub] at t ih ⊢
      constructor <;> omega
    · have t := edgeEstimate m0 d0 b0 cal energy charge h
      simp only [Within, Int.mul_sub] at t ih ⊢
      constructor <;> omega

end Port

section Cuts
open Incidence GaussRecord
variable [DecidableEq V] (links : List L) (src dst : L → V)

/-- Flux uses the outgoing convention. Credit counts imports positively. -/
def credit (U : List V) (j : Nat → L → Int) : Nat → Int
  | 0 => 0
  | n+1 => credit U j n - flux links src dst U (j n)

/-- Local continuity is required only through the given final step.
    This is a balance identity, not the existence of a boundary meter. -/
theorem telescoping {U : List V} (hu : U.Nodup) (j : Nat → L → Int)
    (F : Nat → V → Int) (n : Nat)
    (law : ∀ t, t < n → ∀ v ∈ U,
      GaussRecord.div links src dst (j t) v = F t v - F (t+1) v) :
    credit links src dst U j n = total U (F n) - total U (F 0) := by
  have diff (x y : V → Int) : total U (fun v => x v - y v) = total U x - total U y := by
    clear law hu
    induction U with
    | nil => simp [total]
    | cons v vs ih =>
      simp only [total, List.map_cons, List.sum_cons] at ih ⊢
      omega
  induction n with
  | zero => simp [credit]
  | succ n ih =>
    have cut := measuredCharge links src dst hu (j n)
      (fun v => F n v - F (n+1) v) (law n (by omega))
    rw [credit, ih (fun t h => law t (by omega)), cut, diff]
    omega

/-- An inner and an outer meter can disagree exactly by storage in the shell. -/
theorem nested {U shell : List V} (hu : U.Nodup) (hs : shell.Nodup)
    (h : (U ++ shell).Nodup) (j : Nat → L → Int) (F : Nat → V → Int) (n : Nat)
    (law : ∀ t, t < n → ∀ v ∈ U ++ shell,
      GaussRecord.div links src dst (j t) v = F t v - F (t+1) v) :
    credit links src dst (U ++ shell) j n - credit links src dst U j n =
      credit links src dst shell j n := by
  have join (f : V → Int) : total (U ++ shell) f = total U f + total shell f := by
    clear law h hu
    induction U with
    | nil => simp [total]
    | cons v vs ih =>
      simp only [total, List.cons_append, List.map_cons, List.sum_cons] at ih ⊢
      omega
  rw [telescoping links src dst h j F n law,
      telescoping links src dst hu j F n (fun t ht v hv => law t ht v (by simp [hv])),
      telescoping links src dst hs j F n (fun t ht v hv => law t ht v (by simp [hv])),
      join, join]
  omega

end Cuts

section Batteries
open GaussRecord

inductive Cell where
  | target | near | far
  deriving DecidableEq

open Cell
def source (e : Bool) := if e then far else near
def sink (_ : Bool) := target
def send (a b : Int) (e : Bool) := if e then b else a

/-- The target gains a+b. The target with the near battery gains only b.
    Enclosing the far battery as well cancels the other transfer too. -/
theorem twoBatteries (a b : Int) :
    let out := fun U => flux [true,false] source sink U (send a b);
    -out [target] = a+b ∧ -out [target,near] = b ∧
      -out [target,near,far] = 0 := by
  simp [flux, sign, Incidence.total, source, sink, send]
  <;> omega

end Batteries

section CoherentArrival

/-- At reading r, the charge is present precisely when s ≤ r.
    The controlled transposition exchanges r and a distinguished slot K. -/
def contact (K s r x : Nat) : Nat :=
  if s ≤ r then (if x = K then r else if x = r then K else x) else x

theorem contactInvolution (K s r x : Nat) :
    contact K s r (contact K s r x) = x := by
  unfold contact
  repeat' split
  all_goals omega

def pointer (K s : Nat) : Nat → Nat
  | 0 => K
  | r+1 => contact K s (r+1) (pointer K s r)

theorem pointerInvariant (K s r : Nat) (positive : 1 ≤ s) (before : r < K) :
    pointer K s r = if s ≤ r then s else K := by
  induction r with
  | zero => rw [pointer, if_neg (by omega)]
  | succ r ih =>
    rw [pointer, ih (by omega)]
    unfold contact
    repeat' split
    all_goals omega

theorem exactSlot (K s : Nat) (low : 1 ≤ s) (high : s ≤ K) :
    pointer K s (K-1) = s := by
  rw [pointerInvariant K s _ low (by omega)]
  split <;> omega

/-- Electric screening algebra for a binary charge sector. -/
theorem screening (t q : Int) (bit : q = 0 ∨ q = 1) :
    (t+q)*(t+q) - 2*q*(t+q) + q = t*t := by
  rcases bit with rfl | rfl <;> simp [Int.add_mul, Int.mul_add] <;> omega

/-- Squared overlap plus squared area for two real two-component tags.
    With both tags normalized these give visibility and distinguishability
    squared under the pure-state formulas. -/
theorem binaryTags (a b c d : Int) :
    (a*c+b*d)*(a*c+b*d) + (a*d-b*c)*(a*d-b*c) =
      (a*a+b*b)*(c*c+d*d) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
    Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  omega

end CoherentArrival

section Merger

/-- Combining two identical units into one unit on the next level
    doubles the defect up to η per merger. -/
theorem merger (D : Nat → Int) (η n : Nat)
    (localError : ∀ j, j < n → (2*D j - D (j+1)).natAbs ≤ η) :
    2^n * (D 0).natAbs ≤ (D n).natAbs + (2^n - 1)*η := by
  have claim : 2^n * (D 0).natAbs + η ≤ (D n).natAbs + 2^n * η := by
    induction n with
    | zero => simp
    | succ n ih =>
      have h := ih (fun j hj => localError j (by omega))
      have le := Int.natAbs_add_le (2*D n - D (n+1)) (D (n+1))
      rw [Int.sub_add_cancel, Int.natAbs_mul] at le
      have step := localError n (by omega)
      change 2 * (D n).natAbs ≤ _ at le
      rw [Nat.pow_succ, Nat.mul_comm _ 2, Nat.mul_assoc, Nat.mul_assoc]
      omega
  have pos : 0 < (2:Nat)^n := Nat.pow_pos (by decide)
  have tail := congrArg (fun a => a*η) (show 2^n - 1 + 1 = 2^n by omega)
  simp only [Nat.add_mul, Nat.one_mul] at tail
  omega

end Merger

section Parity

/-- Each step carries one toggle bit. Parallel edges and loops are allowed.
    The last index is the cumulative XOR starting with a blank memory. -/
inductive Trace (step : V → V → Bool → Prop) (root : V) : V → Bool → Prop
  | empty : Trace step root root false
  | extend {x y a b} : Trace step root x a → step x y b →
      Trace step root y (a ^^ b)

def Potential (step : V → V → Bool → Prop) (p : V → Bool) :=
  ∀ x y b, step x y b → b = (p x ^^ p y)

variable {step : V → V → Bool → Prop} {p : V → Bool}

theorem traceXor (law : Potential step p) {r x : V} {b : Bool}
    (walk : Trace step r x b) : b = (p r ^^ p x) := by
  induction walk with
  | empty => rw [Bool.xor_self]
  | @extend x y a b _ e ih =>
    rw [ih, law x y b e, Bool.xor_assoc, ← Bool.xor_assoc (p x),
        Bool.xor_self, Bool.false_xor]

theorem oddCycle {r : V} (cycle : Trace step r r true) :
    ¬ ∃ p, Potential step p := by
  rintro ⟨p,law⟩
  have c := traceXor law cycle
  simp at c

/-- One reference walk to each vertex suffices for the converse. -/
theorem endpointIff {r : V} (reference : V → Bool)
    (routes : ∀ x, Trace step r x (reference x)) :
    (∀ x a b, Trace step r x a → Trace step r x b → a = b) ↔
      ∃ p, Potential step p := by
  constructor
  · intro same
    refine ⟨reference, ?_⟩
    intro x y b e
    have h := same y _ _ (.extend (routes x) e) (routes y)
    rw [← h, ← Bool.xor_assoc, Bool.xor_self, Bool.false_xor]
  · rintro ⟨p,law⟩ x a b left right
    exact (traceXor law left).trans (traceXor law right).symm

end Parity

section Exchange

/-- Three independent exchange equations eliminate all sector offsets.
    With errors, the sum of the other two residuals is minus twice the
    selected offset. -/
theorem offsetEstimate {a b c η : Int}
    (ha : Within η (a - (b+c))) (hb : Within η (b - (a+c)))
    (hc : Within η (c - (a+b))) :
    Within η a ∧ Within η b ∧ Within η c := by
  unfold Within at *
  repeat' constructor
  all_goals omega

theorem offsetsVanish {a b c : Int}
    (ha : a = b+c) (hb : b = a+c) (hc : c = a+b) :
    a = 0 ∧ b = 0 ∧ c = 0 := by
  constructor
  · omega
  · constructor <;> omega

/-- Arbitrary redistributions by one step at fixed total energy
    determine a common slope. Only the specified finite ladders enter. -/
theorem commonSlope {n : Nat} (hn : 0 < n) (Q₁ Q₂ : Nat → Int)
    (move : ∀ x y, x < n → y < n →
      Q₁ x + Q₂ (y+1) = Q₁ (x+1) + Q₂ y) :
    ∀ k, k ≤ n →
      Q₁ k = Q₁ 0 + ↑k * (Q₁ 1 - Q₁ 0) ∧
      Q₂ k = Q₂ 0 + ↑k * (Q₁ 1 - Q₁ 0) := by
  intro k hk
  induction k with
  | zero => simp
  | succ k ih =>
    have edge := move 0 0 hn hn
    have left := move k 0 hk hn
    have right := move 0 k hn hk
    simp only [Nat.zero_add] at edge left right
    obtain ⟨a,b⟩ := ih (by omega)
    rw [Int.ofNat_succ, Int.add_mul, Int.one_mul]
    constructor <;> omega

end Exchange

#print axioms portIdentity
#print axioms portIff
#print axioms anchored
#print axioms edgeEstimate
#print axioms pathEstimate
#print axioms telescoping
#print axioms nested
#print axioms twoBatteries
#print axioms contactInvolution
#print axioms pointerInvariant
#print axioms exactSlot
#print axioms screening
#print axioms binaryTags
#print axioms merger
#print axioms traceXor
#print axioms oddCycle
#print axioms endpointIff
#print axioms offsetEstimate
#print axioms offsetsVanish
#print axioms commonSlope

end ObserverGravity.Transfer
