import Std

/-! T110, A113. Identification from deterministic, adaptive, noiseless point queries.
A target is a static input-output law. The setting can encode a choice of
body or world probe. The controller receives only its finite transcript. -/
namespace ObserverGravity.DiscoveryLimit

abbrev Law := Nat → Bool
abbrev Log := List (Nat × Bool)
abbrev Policy := Log → Nat

/-- The latest experiment comes first. -/
def history (ask : Policy) (f : Law) : Nat → Log
  | 0 => []
  | n+1 =>
    let h := history ask f n
    (ask h, f (ask h)) :: h

def fresh (k : Nat) (h : Log) := ∀ p ∈ h, p.1 ≠ k

def beyond : Log → Nat
  | [] => 0
  | (i, _) :: h => max (i+1) (beyond h)

theorem freshAbove (h : Log) (k : Nat) (hk : beyond h ≤ k) : fresh k h := by
  induction h with
  | nil => simp [fresh]
  | cons p h ih =>
    rcases p with ⟨i, b⟩
    simp only [beyond, Nat.max_le] at hk
    intro p hp
    rcases List.mem_cons.mp hp with rfl | rest
    · exact Nat.ne_of_lt hk.1
    · exact ih hk.2 p rest

def flipAt (f : Law) (k : Nat) : Law :=
  fun i => if i = k then !(f i) else f i

/-- A fresh point may be flipped without changing even the adaptive choices. -/
theorem sameLog (ask : Policy) (f : Law) (k n : Nat) (hk : fresh k (history ask f n)) :
    history ask (flipAt f k) n = history ask f n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [history, fresh, List.forall_mem_cons] at hk
    simp only [history, ih hk.2, flipAt, if_neg hk.1]

/-- No bound is supplied to the learner. -/
def finiteTail (f : Law) := ∃ N, ∀ k, N ≤ k → f k = false

theorem flipFinite {f : Law} (hf : finiteTail f) (k : Nat) : finiteTail (flipAt f k) := by
  obtain ⟨N, h⟩ := hf
  refine ⟨max N (k+1), ?_⟩
  intro i hi
  have both := Nat.max_le.mp hi
  exact (if_neg (show i ≠ k by omega)).trans (h i both.1)

theorem freshTwin (ask : Policy) (f : Law) (hf : finiteTail f) (n k : Nat)
    (hk : fresh k (history ask f n)) :
    ∃ g, finiteTail g ∧ history ask g n = history ask f n ∧ g k ≠ f k := by
  refine ⟨flipAt f k, flipFinite hf k, sameLog ask f k n hk, ?_⟩
  simp [flipAt]

/-- The observer can stop at a data-dependent time. Soundness requires
that whenever it says it has the exact law, it really does. -/
def sound (ask : Policy) (guess : Log → Law) (stop : Log → Bool) :=
  ∀ f, finiteTail f → ∀ n, stop (history ask f n) = true → guess (history ask f n) = f

theorem noCertificate (ask : Policy) (guess : Log → Law) (stop : Log → Bool)
    (hs : sound ask guess stop) (f : Law) (hf : finiteTail f) (n : Nat) :
    stop (history ask f n) = false := by
  cases test : stop (history ask f n) with
  | false => rfl
  | true =>
    let k := beyond (history ask f n)
    obtain ⟨g, hg, eq, diff⟩ := freshTwin ask f hf n k (freshAbove _ _ (Nat.le_refl _))
    have gf := hs g hg n (eq.symm ▸ test)
    rw [eq, hs f hf n test] at gf
    exact False.elim (diff (congrFun gf.symm k))

def scan (h : Log) : Nat := h.length

def recall : Log → Law
  | [], _ => false
  | (j,b) :: h, i => if i = j then b else recall h i

private theorem lengthScan (f : Law) (n : Nat) : (history scan f n).length = n := by
  induction n <;> simp_all [history]

theorem scanForecast (f : Law) (n i : Nat) :
    recall (history scan f n) i = if i < n then f i else false := by
  induction n with
  | zero => simp [history, recall]
  | succ n ih =>
    simp only [history, scan, lengthScan, recall, ih]
    by_cases eq : i = n
    · subst i
      simp
    · simp only [if_neg eq, show i < n+1 ↔ i < n by omega]

/-- One learner converges in the limit on exactly the family above.
Every guess uses a finite log. Its size can grow without bound. -/
theorem stabilizes (f : Law) :
    (∃ N, ∀ n, N ≤ n → recall (history scan f n) = f) ↔ finiteTail f := by
  constructor
  · rintro ⟨N, h⟩
    refine ⟨N, ?_⟩
    intro k hk
    have eq := congrFun (h N (Nat.le_refl _)) k
    rw [scanForecast, if_neg (Nat.not_lt_of_ge hk)] at eq
    exact eq.symm
  · rintro ⟨N, h⟩
    refine ⟨N, ?_⟩
    intro n hn
    funext k
    rw [scanForecast]
    split
    · rfl
    · exact (h k (by omega)).symm

/-- Given a next-bit predictor for a sequential scan, unroll the responses
offline. This defines one fixed law, even when the predictor never repeats. -/
def contraryLog (predict : Log → Bool) : Nat → Log
  | 0 => []
  | n+1 =>
    let h := contraryLog predict n
    (n, !(predict h)) :: h

def contrary (predict : Log → Bool) : Law :=
  fun n => !(predict (contraryLog predict n))

private theorem contraryHistory (predict : Log → Bool) (n : Nat) :
    history scan (contrary predict) n = contraryLog predict n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [history, scan, lengthScan]
    rw [ih]
    rfl

/-- The target depends on the predictor. Queries are successive fresh
integers. Computability of the construction is relative to the predictor. -/
theorem nextBitFails (predict : Log → Bool) (n : Nat) :
    predict (history scan (contrary predict) n) ≠ contrary predict n := by
  rw [contraryHistory]
  simp [contrary]

/-- A fully known feedback rule can preclude an announced forecast that
agrees with the action it elicits. A silent forecast is a different task. -/
theorem publicForecast {S : Type} (announce : S → Bool) (s : S)
    (act : S → Bool → Bool) (invert : ∀ y, act s y = !y) :
    act s (announce s) ≠ announce s := by
  rw [invert]
  simp

section Adaptive

variable (ask : Policy) (guess : Log → Law) (base : Law)

/-- A finite simulation. The provisional law starts at base and stores
at most one new exception per step. Values below bound are frozen. -/
structure Stage where
  seen : Log
  bound : Nat
  provisional : Law

def build : Nat → Stage
  | 0 => ⟨[], 4, base⟩
  | n+1 =>
    let s := build n
    let k := s.bound
    let i := ask s.seen
    let g := fun j => if j = k then !(guess s.seen k) else s.provisional j
    ⟨(i, g i) :: s.seen, max (k+1) (i+1), g⟩

/-- Simulate just i+1 steps to evaluate a single coordinate. No search
for a stage of convergence, no oracle for the entire infinite table. -/
def diagonal : Law := fun i => (build ask guess base (i+1)).provisional i

private theorem boundCovers (n : Nat) :
    n ≤ (build ask guess base n).bound ∧
    beyond (build ask guess base n).seen ≤ (build ask guess base n).bound := by
  induction n with
  | zero => exact ⟨Nat.zero_le _, Nat.zero_le _⟩
  | succ n ih =>
    simp only [build, beyond]
    omega

private theorem frozen (n i : Nat) (hi : i < (build ask guess base n).bound)
    (m : Nat) (le : n ≤ m) :
    i < (build ask guess base m).bound ∧
    (build ask guess base m).provisional i = (build ask guess base n).provisional i := by
  induction le with
  | refl => exact ⟨hi, rfl⟩
  | @step m _ ih =>
    simp only [build]
    exact ⟨by omega, (if_neg (Nat.ne_of_lt ih.1)).trans ih.2⟩

private theorem fixedValue (n i : Nat) (hi : i < (build ask guess base n).bound) :
    diagonal ask guess base i = (build ask guess base n).provisional i := by
  have l := frozen ask guess base (i+1) i (boundCovers ask guess base (i+1)).1
    (max (i+1) n) (Nat.le_max_left _ _)
  have r := frozen ask guess base n i hi (max (i+1) n) (Nat.le_max_right _ _)
  exact l.2.symm.trans r.2

/-- Preserve an arbitrary four-entry hardware table, including the
NAND and NOR implementations of T113. -/
theorem hardware (i : Nat) (hi : i < 4) :
    diagonal ask guess base i = base i :=
  fixedValue ask guess base 0 i hi

/-- Actual operation on this static law reproduces the simulated log. -/
theorem adaptiveHistory (n : Nat) :
    history ask (diagonal ask guess base) n = (build ask guess base n).seen := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [history, ih, fixedValue ask guess base (n+1) _ (by simp only [build]; omega)]
    rfl

/-- A single target for each adaptive policy and model estimator.
The witness is fresh at each stage, not necessarily the next query. -/
theorem adaptiveFailure (n : Nat) :
    let h := history ask (diagonal ask guess base) n
    ∃ k, n ≤ k ∧ fresh k h ∧ guess h k ≠ diagonal ask guess base k := by
  dsimp only
  rw [adaptiveHistory]
  have h := boundCovers ask guess base n
  refine ⟨_, h.1, freshAbove _ _ h.2, ?_⟩
  rw [fixedValue ask guess base (n+1) _ (by simp only [build]; omega)]
  simp [build]

theorem noUniversalLimit :
    ¬ (∀ f : Law, (∀ i, i < 4 → f i = base i) → ∃ N, ∀ n, N ≤ n → guess (history ask f n) = f) := by
  intro universal
  obtain ⟨N, stable⟩ := universal (diagonal ask guess base) (hardware ask guess base)
  obtain ⟨k, _, _, diff⟩ := adaptiveFailure ask guess base N
  exact diff (congrFun (stable N (Nat.le_refl _)) k)

end Adaptive

#print axioms hardware
#print axioms adaptiveHistory
#print axioms adaptiveFailure
#print axioms noUniversalLimit
#print axioms freshAbove
#print axioms sameLog
#print axioms flipFinite
#print axioms freshTwin
#print axioms noCertificate
#print axioms scanForecast
#print axioms stabilizes
#print axioms nextBitFails
#print axioms publicForecast

end ObserverGravity.DiscoveryLimit
