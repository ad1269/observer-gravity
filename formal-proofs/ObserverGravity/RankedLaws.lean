import Std

/-! T111, A114. Identification in the limit by growing search.
The list supplies total predictions. An effective implementation requires a
uniformly computable evaluator. No stopping certificate is provided. -/
namespace ObserverGravity.RankedLaws

abbrev Law := Nat → Bool
abbrev Library := Nat → Law

variable (H : Library) (f : Law)

/-- Fit on just the first n responses. -/
abbrev Fits (n i : Nat) : Prop := ∀ x, x < n → H i x = f x

/-- Earliest passing index strictly below k. The sentinel k means no match. -/
def first (n : Nat) : Nat → Nat
  | 0 => 0
  | k+1 =>
    let prev := first n k
    if prev < k then prev else if Fits H f n k then k else k+1

def learn (n : Nat) := first H f n (n+1)

theorem firstSpec (n k : Nat) :
    first H f n k ≤ k ∧
    (first H f n k < k → Fits H f n (first H f n k)) ∧
    ∀ i, i < first H f n k → ¬ Fits H f n i := by
  induction k with
  | zero => simp [first]
  | succ k ih =>
    obtain ⟨bound, valid, earlier⟩ := ih
    by_cases ok : first H f n k < k
    · simp only [first, if_pos ok]
      exact ⟨by omega, fun _ => valid ok, earlier⟩
    · have eq : first H f n k = k := by omega
      rw [eq] at earlier
      simp only [first, if_neg ok]
      split
      · next fit => exact ⟨by omega, fun _ => fit, earlier⟩
      · next miss =>
        refine ⟨by omega, by intro h; omega, ?_⟩
        intro i hi
        by_cases e : i = k
        · exact e.symm ▸ miss
        · exact earlier i (by omega)

/-- Each finite collection of incorrect candidates is eventually excluded. -/
private theorem eliminate (k : Nat) (wrong : ∀ i, i < k → H i ≠ f) :
    ∃ N, ∀ n, N ≤ n → ∀ i, i < k → ¬ Fits H f n i := by
  induction k with
  | zero => exact ⟨0, by intro _ _ i hi; omega⟩
  | succ k ih =>
    obtain ⟨N, old⟩ := ih (fun i h => wrong i (by omega))
    have bad : ¬ ∀ x, H k x = f x := fun e => wrong k (by omega) (funext e)
    obtain ⟨x, witness⟩ := Classical.not_forall.mp bad
    refine ⟨max N (x+1), ?_⟩
    intro n hn i hi pass
    by_cases e : i = k
    · subst i
      exact witness (pass x (by omega))
    · exact old n (by omega) i (by omega) pass

/-- Indices escape every fixed finite prefix entirely wrong for f. -/
theorem escapePrefix (k : Nat) (wrong : ∀ i, i < k → H i ≠ f) :
    ∃ N, ∀ n, N ≤ n → k ≤ learn H f n := by
  obtain ⟨N, gone⟩ := eliminate H f k wrong
  refine ⟨max N k, ?_⟩
  intro n hn
  unfold learn
  apply Nat.not_lt.mp
  intro h
  exact gone n (by omega) _ h ((firstSpec H f n (n+1)).2.1 (by omega))

theorem escape (absent : ∀ i, H i ≠ f) (k : Nat) :
    ∃ N, ∀ n, N ≤ n → k ≤ learn H f n :=
  escapePrefix H f k (fun i _ => absent i)

def Least (k : Nat) : Prop := H k = f ∧ ∀ i, i < k → H i ≠ f

/-- Output values stabilize exactly at the first extensionally correct index,
including when several indices describe the same law. -/
theorem identifies (present : ∃ i, H i = f) :
    ∃ k, Least H f k ∧ ∃ N, ∀ n, N ≤ n → learn H f n = k := by
  have least : ∃ k, Least H f k := by
    obtain ⟨k, hk⟩ := present
    induction k using Nat.strongRecOn with
    | ind k ih =>
      by_cases h : ∃ i, i < k ∧ H i = f
      · obtain ⟨i, hi, he⟩ := h
        exact ih i hi he
      · exact ⟨k, hk, fun i hi e => h ⟨i, hi, e⟩⟩
  obtain ⟨k, good, prior⟩ := least
  obtain ⟨N, bound⟩ := escapePrefix H f k prior
  refine ⟨k, ⟨good, prior⟩, N, ?_⟩
  intro n hn
  apply Nat.le_antisymm _ (bound n hn)
  apply Nat.not_lt.mp
  intro h
  exact (firstSpec H f n (n+1)).2.2 k h (fun x _ => congrFun good x)

/-- A uniformly executable library also gives an executable missing law. -/
theorem missesDiagonal (i : Nat) : H i ≠ (fun n => !(H n n)) := by
  intro e
  have atI : H i i = !(H i i) := congrFun e i
  cases h : H i i <;> simp [h] at atI

#print axioms firstSpec
#print axioms escapePrefix
#print axioms escape
#print axioms identifies
#print axioms missesDiagonal

end ObserverGravity.RankedLaws
