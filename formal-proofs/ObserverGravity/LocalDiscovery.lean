import ObserverGravity.DiscoveryLimit

/-! T113, A116. Probe successively wider patches on a binary line.
Index the bits of x from the center outwards (0, -1, +1, -2, +2, ...).
Only the finite new table entries are queried. Evaluation has no oracle. -/
namespace ObserverGravity.LocalDiscovery

open DiscoveryLimit (Law Policy history beyond)

abbrev Table (n : Nat) := Fin (2^n) → Bool

def train (f : Law) (n : Nat) : Table n := fun i => f i.val

def forecast {n : Nat} (t : Table n) : Law :=
  fun x => t ⟨x % 2^n, Nat.mod_lt _ (Nat.pow_pos (by decide))⟩

def model (f : Law) (n : Nat) := forecast (train f n)

def Width (f : Law) (r : Nat) : Prop := ∀ x, f (x % 2^r) = f x

theorem observed (f : Law) (n x : Nat) (h : x < 2^n) : model f n x = f x :=
  congrArg f (Nat.mod_eq_of_lt h)

/-- Repeated visits are unnecessary. Every *fixed* experiment eventually works. -/
theorem pointwise (f : Law) (x n : Nat) (h : x ≤ n) : model f n x = f x :=
  observed f n x (Nat.lt_of_le_of_lt h Nat.lt_two_pow_self)

theorem finiteModel (f : Law) (n : Nat) : Width (model f n) n := by
  intro x
  exact congrArg f (Nat.mod_mod x (2^n))

theorem recover {f : Law} {r n : Nat} (hr : Width f r) (h : r ≤ n) :
    model f n = f := by
  funext x
  change f (x % 2^n) = f x
  rw [← hr (x % 2^n), Nat.mod_mod_of_dvd x (Nat.pow_dvd_pow 2 h), hr x]

theorem exactLimit (f : Law) :
    (∃ N, ∀ n, N ≤ n → model f n = f) ↔ ∃ r, Width f r := by
  constructor
  · rintro ⟨N, h⟩
    have w := finiteModel f N
    rw [h N (Nat.le_refl _)] at w
    exact ⟨N, w⟩
  · rintro ⟨r, h⟩
    exact ⟨r, fun _ hn => recover h hn⟩

/-- Compare a shorter block to every entry of the current table. -/
def Fits (f : Law) (n j : Nat) := ∀ x, x < 2^n → model f j x = f x

theorem widthTest {f : Law} {n j : Nat} (w : Width f n) (h : j ≤ n) :
    Fits f n j ↔ Width f j := by
  constructor
  · intro fit x
    have eq := fit (x % 2^n) (Nat.mod_lt _ (Nat.pow_pos (by decide)))
    change f (x % 2^n % 2^j) = f (x % 2^n) at eq
    rwa [Nat.mod_mod_of_dvd x (Nat.pow_dvd_pow 2 h), w x] at eq
  · exact fun hj x _ => hj x

/-- A positive causal witness. Change just site j from zero to one
while holding an arbitrary finite background fixed. -/
def Influences (f : Law) (j : Nat) : Prop :=
  ∃ x, x.testBit j = false ∧ f x ≠ f (x + 2^j)

/-- This is a bounded search over the actual stored entries. -/
def detect {n : Nat} (t : Table n) (j : Nat) : Bool :=
  (List.range (2^n)).any fun x =>
    decide (x + 2^j < 2^n) && !x.testBit j &&
      (forecast t x != forecast t (x + 2^j))

theorem detectSpec (f : Law) (j n : Nat) :
    detect (train f n) j = true ↔
    ∃ x, x + 2^j < 2^n ∧ x.testBit j = false ∧ f x ≠ f (x + 2^j) := by
  simp only [detect, List.any_eq_true, List.mem_range, Bool.and_eq_true,
    decide_eq_true_eq, Bool.not_eq_true', bne_iff_ne]
  constructor
  · rintro ⟨x, hx, ⟨h, off⟩, diff⟩
    change model f n x ≠ model f n (x + 2^j) at diff
    rw [observed _ _ _ hx, observed _ _ _ h] at diff
    exact ⟨x, h, off, diff⟩
  · rintro ⟨x, h, off, diff⟩
    have hx : x < 2^n := Nat.lt_of_le_of_lt (Nat.le_add_right x _) h
    refine ⟨x, hx, ⟨h, off⟩, ?_⟩
    change model f n x ≠ model f n (x + 2^j)
    rwa [observed _ _ _ hx, observed _ _ _ h]

/-- No finite range premise, even when there are infinitely many causes.
Each individual intervention question stabilizes. -/
theorem learnsInfluence (f : Law) (j : Nat) :
    ∃ N, ∀ n, N ≤ n → (detect (train f n) j = true ↔ Influences f j) := by
  by_cases h : Influences f j
  · obtain ⟨x, off, diff⟩ := h
    refine ⟨x + 2^j, fun n hn => ?_⟩
    rw [detectSpec]
    exact ⟨fun _ => ⟨x, off, diff⟩,
      fun _ => ⟨x, Nat.lt_of_le_of_lt hn Nat.lt_two_pow_self, off, diff⟩⟩
  · refine ⟨0, fun n _ => ?_⟩
    rw [detectSpec]
    exact ⟨fun ⟨x, _, off, diff⟩ => ⟨x, off, diff⟩, fun yes => False.elim (h yes)⟩

/-- If even the largest adaptive query was small, changing only later
entries cannot affect the policy's earlier choices. -/
theorem sharedHistory (ask : Policy) (f g : Law) (n b : Nat)
    (small : beyond (history ask f n) ≤ b) (same : ∀ i, i < b → g i = f i) :
    history ask g n = history ask f n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [history, beyond, Nat.max_le] at small
    rw [history, ih small.2, history, same _ small.1]

abbrev Gate := Bool → Bool → Bool

def gate (f : Law) : Gate := fun x y => f (x.toNat + 2*y.toNat)

theorem gateRead {f g : Law} (same : ∀ i, i < 4 → g i = f i) : gate g = gate f := by
  funext x y
  exact same _ (by cases x <;> cases y <;> decide)

/-- A larger but still finite local law preserves all observations and
the very gate running the learner. So even knowing locality and the gate
does not give a sound finite certificate over unbounded widths. -/
theorem localTwin (ask : Policy) (f : Law) (n : Nat) :
    ∃ g r, Width g r ∧ gate g = gate f ∧ history ask g n = history ask f n ∧ g ≠ f := by
  let k := max 4 (beyond (history ask f n))
  let b := 2^k
  have big : k < b := Nat.lt_two_pow_self
  have four : 4 ≤ b := Nat.le_trans (Nat.le_max_left _ _) (Nat.le_of_lt big)
  have cover : beyond (history ask f n) ≤ b := Nat.le_trans (Nat.le_max_right _ _) (Nat.le_of_lt big)
  have room : b < 2^(k+1) := by rw [Nat.pow_succ]; change b < b*2; omega
  let g := model (DiscoveryLimit.flipAt f b) (k+1)
  have same : ∀ i, i < b → g i = f i := by
    intro i hi
    exact (observed _ _ i (Nat.lt_trans hi room)).trans (if_neg (Nat.ne_of_lt hi))
  refine ⟨g, k+1, finiteModel _ _, gateRead (fun i h => same i (Nat.lt_of_lt_of_le h four)),
    sharedHistory ask f g n b cover same, ?_⟩
  intro eq
  have bad := congrFun eq b
  unfold g at bad
  rw [observed _ _ _ room] at bad
  simp [DiscoveryLimit.flipAt] at bad

def nand (x y : Bool) := !(x && y)
def nor (x y : Bool) := !(x || y)

def inv (g : Gate) (x : Bool) := g x x
def both (g : Gate) (x y : Bool) := inv g (g x y)
def either (g : Gate) (x y : Bool) := g (inv g x) (inv g y)
def dual (g : Gate) (x y : Bool) := inv g (either g x y)

/-- Same wiring in two different worlds. Constants and copying are supplied. -/
def wired (g : Gate) (x y : Bool) :=
  either g (both g true (g x y)) (both g false (dual g x y))

def Ready (g : Gate) : Prop := g = nand ∨ g = nor

theorem works {g : Gate} (h : Ready g) : wired g = nand := by
  funext x y
  rcases h with rfl | rfl <;> cases x <;> cases y <;> decide

inductive Circuit where
  | bit (b : Bool)
  | pin (i : Nat)
  | node (a b : Circuit)

def run (g : Gate) (v : Nat → Bool) : Circuit → Bool
  | .bit b => b
  | .pin i => v i
  | .node a b => g (run g v a) (run g v b)

theorem compute {f : Law} (ready : Ready (gate f)) (v : Nat → Bool) (c : Circuit) :
    run (wired (gate f)) v c = run nand v c := by rw [works ready]

/-- Predict even raw internal nodes of any supplied finite circuit. -/
theorem selfPrediction (f : Law) (n : Nat) (h : 2 ≤ n) (v : Nat → Bool) (c : Circuit) :
    run (gate (model f n)) v c = run (gate f) v c := by
  have four : 4 ≤ 2^n := Nat.pow_le_pow_right (show 0 < 2 by decide) h
  rw [gateRead (f := f) (g := model f n)
    (fun i hi => observed f n i (Nat.lt_of_lt_of_le hi four))]

def diff (g : Gate) (x y : Bool) :=
  let t := wired g x y
  wired g (wired g x t) (wired g y t)

/-- Correct an actual memory bit using the same unknown operation twice
at the XOR level. The first XOR gives the discrepancy. -/
theorem correction {f : Law} (ready : Ready (gate f)) (old reading : Bool) :
    diff (gate f) old (diff (gate f) old reading) = reading := by
  unfold diff
  rw [works ready]
  cases old <;> cases reading <;> decide

/-- Fixed outputs can agree even though the underlying gates differ. -/
theorem masked : wired nand = wired nor ∧ nand ≠ nor := by
  refine ⟨(works (Or.inl rfl)).trans (works (Or.inr rfl)).symm, ?_⟩
  intro eq
  have := congrFun (congrFun eq true) false
  contradiction

/-- Exhaust the four entries of an arbitrary raw gate. Its identity and
its address in the world table need not be provided. -/
private def raw (a b c d : Bool) : Gate
  | false, false => a
  | true, false => b
  | false, true => c
  | true, true => d

private def passes (g : Gate) : Bool :=
  wired g false false && wired g true false && wired g false true && !wired g true true

private theorem characterize : ∀ a b c d : Bool,
    passes (raw a b c d) = true → (a = true ∧ b = c ∧ d = false) := by decide

/-- Test a finished device. This derives the hardware promise for this
particular wiring from its four observed outputs. -/
theorem readyIff (g : Gate) : wired g = nand ↔ Ready g := by
  refine ⟨fun ok => ?_, works⟩
  have e : g = raw (g false false) (g true false) (g false true) (g true true) := by
    funext x y
    cases x <;> cases y <;> rfl
  have pass : passes g = true := by unfold passes; rw [ok]; rfl
  rw [e] at pass
  obtain ⟨a, b, d⟩ := characterize _ _ _ _ pass
  rw [e, a, b, d]
  cases g false true
  · exact Or.inr (by funext x y; cases x <;> cases y <;> rfl)
  · exact Or.inl (by funext x y; cases x <;> cases y <;> rfl)

/-- Once the finished output passes, a single raw mixed pair gives
a complete existing gate model, independent of the unknown port map. -/
theorem oneTap (g : Gate) (ok : wired g = nand) :
    (if g true false then nand else nor) = g := by
  rcases (readyIff g).mp ok with rfl | rfl <;> rfl

/-- Even access to the entire external law cannot help if the hidden
association between that law and the raw gate can vary. -/
theorem noTap (world : Law) (estimate : Law → Gate → Gate) :
    ∃ g, Ready g ∧ estimate world (wired g) ≠ g := by
  by_cases h : estimate world (wired nand) = nand
  · refine ⟨nor, Or.inr rfl, ?_⟩
    rw [← masked.1, h]
    exact masked.2
  · exact ⟨nand, Or.inl rfl, h⟩

#print axioms readyIff
#print axioms oneTap
#print axioms noTap
#print axioms observed
#print axioms pointwise
#print axioms finiteModel
#print axioms recover
#print axioms exactLimit
#print axioms widthTest
#print axioms detectSpec
#print axioms learnsInfluence
#print axioms sharedHistory
#print axioms gateRead
#print axioms localTwin
#print axioms works
#print axioms compute
#print axioms selfPrediction
#print axioms correction
#print axioms masked
end ObserverGravity.LocalDiscovery
