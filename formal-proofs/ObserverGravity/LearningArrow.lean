import Std

/-! T112, A115. A closed reversible system with a finite orbit cannot
change a readout and then keep the new answer forever. An unbounded
archive permits a bijective extension of any deterministic update. -/
namespace ObserverGravity.LearningArrow

variable {S V : Type}

def state (step : S → S) (s : S) : Nat → S
  | 0 => s
  | t+1 => step (state step s t)

private theorem collision (n : Nat) (xs : List S) (f : Nat → S)
    (len : xs.length = n) (cover : ∀ i, i ≤ n → f i ∈ xs) :
    ∃ i j, i < j ∧ j ≤ n ∧ f i = f j := by
  classical
  induction n generalizing f xs with
  | zero =>
    have h := cover 0 (Nat.le_refl _)
    simp [List.length_eq_zero_iff.mp len] at h
  | succ n ih =>
    by_cases hit : ∃ i, i ≤ n ∧ f (i+1) = f 0
    · obtain ⟨i,hi,eq⟩ := hit
      exact ⟨0, i+1, by omega, by omega, eq.symm⟩
    · have len' : (xs.erase (f 0)).length = n := by
        rw [List.length_erase_of_mem (cover 0 (by omega)), len]; omega
      have cover' : ∀ i, i ≤ n → f (i+1) ∈ xs.erase (f 0) := by
        intro i hi
        have ne : f (i+1) ≠ f 0 := fun eq => hit ⟨i,hi,eq⟩
        exact (List.mem_erase_of_ne ne).mpr (cover _ (by omega))
      obtain ⟨i,j,lt,le,eq⟩ := ih _ (fun i => f (i+1)) len' cover'
      exact ⟨i+1,j+1,by omega,by omega,eq⟩

private theorem plus (step : S → S) (s : S) (a b : Nat) :
    state step s (a+b) = state step (state step s a) b := by
  induction b with
  | zero => rfl
  | succ b ih => rw [← Nat.add_assoc, state, ih, state]

private theorem cancel (step : S → S) (inj : ∀ a b, step a = step b → a = b)
    (a b : S) (t : Nat) (eq : state step a t = state step b t) : a = b := by
  induction t with
  | zero => exact eq
  | succ t ih => exact ih (inj _ _ eq)

/-- Reversibility means injectivity of the complete update. It is enough
that a list covers the orbit. Duplicate entries only weaken the bound. -/
theorem recurrence (step : S → S) (inj : ∀ a b, step a = step b → a = b)
    (s : S) (xs : List S) (cover : ∀ i, state step s i ∈ xs) :
    ∃ p, 0 < p ∧ p ≤ xs.length ∧ ∀ t, state step s (p+t) = state step s t := by
  obtain ⟨i,j,lt,le,eq⟩ := collision xs.length xs (state step s) rfl (fun i _ => cover i)
  have back : state step s (j-i) = s := by
    apply cancel step inj _ _ i
    rw [← plus, Nat.sub_add_cancel (by omega), eq]
  exact ⟨j-i, by omega, by omega, fun t => by rw [plus, back]⟩

/-- An eventually constant exact readout was constant from the start.
Include all clocks, side information and control in the closed state. -/
theorem noNewLimit (step : S → S) (inj : ∀ a b, step a = step b → a = b)
    (s : S) (xs : List S) (cover : ∀ i, state step s i ∈ xs)
    (read : S → V) (answer : V) (k : Nat)
    (settles : ∀ t, k ≤ t → read (state step s t) = answer) :
    ∀ t, read (state step s t) = answer := by
  obtain ⟨p,pos,_,period⟩ := recurrence step inj s xs cover
  intro t
  have same : ∀ n, state step s (n*p+t) = state step s t := by
    intro n
    induction n with
    | zero => simp
    | succ n ih => rw [Nat.succ_mul, Nat.add_comm (n*p), Nat.add_assoc, period, ih]
  rw [← same k]
  exact settles _ (by have := Nat.le_mul_of_pos_right k pos; omega)

/-- Even N correct ticks just after an error require more than N states. -/
theorem retention (step : S → S) (inj : ∀ a b, step a = step b → a = b)
    (s : S) (xs : List S) (cover : ∀ i, state step s i ∈ xs)
    (read : S → V) (answer : V) (N : Nat) (wrong : read s ≠ answer)
    (fixed : ∀ t, 0 < t → t ≤ N → read (state step s t) = answer) :
    N < xs.length := by
  obtain ⟨p,pos,le,period⟩ := recurrence step inj s xs cover
  apply Nat.lt_of_not_ge
  intro h
  have atP := fixed p pos (by omega)
  exact wrong ((congrArg read (period 0)).symm.trans atP)

-- A reversible extension, even off the prepared trajectory.
-- A direction bit pairs each forward state with a reverse state holding
-- its predecessor. Orphan reverse states are fixed by the pairing.
abbrev Archive (S : Type) := Bool × S × List S

def flip (a : Archive S) : Archive S := (!a.1, a.2)

def pair [DecidableEq S] (step : S → S) : Archive S → Archive S
  | (true,s,h) => (false,step s,s::h)
  | (false,s,[]) => (false,s,[])
  | (false,s,x::h) => if step x = s then (true,x,h) else (false,s,x::h)

def forward [DecidableEq S] (step : S → S) (a : Archive S) := flip (pair step a)
def backward [DecidableEq S] (step : S → S) (a : Archive S) := pair step (flip a)

private theorem pairTwice [DecidableEq S] (step : S → S) (a : Archive S) :
    pair step (pair step a) = a := by
  rcases a with ⟨d,s,h⟩
  cases d with
  | true => simp [pair]
  | false =>
    cases h with
    | nil => rfl
    | cons x h =>
      by_cases eq : step x = s
      · subst s; simp [pair]
      · simp [pair,eq]

private theorem flipTwice (a : Archive S) : flip (flip a) = a := by
  simp [flip]

theorem bijectiveLift [DecidableEq S] (step : S → S) (a : Archive S) :
    backward step (forward step a) = a ∧ forward step (backward step a) = a := by
  simp only [forward, backward, flipTwice, pairTwice, and_self]

/-- Starting forward with empty storage, one old state is retained per
tick. This is a costed simulation of logical updates, with no claim about
heat, a local gate compilation or the preparation of empty cells. -/
theorem simulates [DecidableEq S] (step : S → S) (s : S) (t : Nat) :
    ∃ h : List S, h.length = t ∧
      state (forward step) (true,s,[]) t = (true, state step s t, h) := by
  induction t with
  | zero => exact ⟨[], rfl, rfl⟩
  | succ t ih =>
    obtain ⟨h,len,eq⟩ := ih
    exact ⟨state step s t :: h, by simp [len], by rw [state, eq]; rfl⟩

#print axioms recurrence
#print axioms noNewLimit
#print axioms retention
#print axioms bijectiveLift
#print axioms simulates

-- A weaker clock assumption for a fixed scan of a static law.
-- The finite list represents a set of answered addresses. Duplicates
-- and order carry no information, and each address has a stable answer.
private def bound : List Nat → Nat
  | [] => 0
  | x :: xs => max (x+1) (bound xs)

private theorem below {xs : List Nat} {x : Nat} (h : x ∈ xs) : x < bound xs := by
  induction xs with
  | nil => simp at h
  | cons y ys ih =>
    rw [bound]
    rcases List.mem_cons.mp h with eq | mem
    · omega
    · have := ih mem
      omega

private def scan (xs : List Nat) : Nat → Nat
  | 0 => 0
  | n+1 =>
    let k := scan xs n
    if k ∈ xs then k+1 else k

private theorem scanSpec (xs : List Nat) (n : Nat) :
    (∀ i, i < scan xs n → i ∈ xs) ∧ (scan xs n ∈ xs → scan xs n = n) := by
  induction n with
  | zero => simp [scan]
  | succ n ih =>
    simp only [scan]
    split
    · next h =>
      refine ⟨?_, fun _ => congrArg Nat.succ (ih.2 h)⟩
      intro i hi
      by_cases eq : i = scan xs n
      · exact eq.symm ▸ h
      · exact ih.1 i (by omega)
    · next h => exact ⟨ih.1, fun mem => False.elim (h mem)⟩

def gap (xs : List Nat) := scan xs (bound xs)

/-- Only answered queries appear in the replayed prefix. Its length
is determined by the set of available addresses alone. -/
theorem gapSpec (xs : List Nat) :
    (∀ i, i < gap xs → i ∈ xs) ∧ gap xs ∉ xs := by
  obtain ⟨before, last⟩ := scanSpec xs (bound xs)
  refine ⟨before, ?_⟩
  unfold gap
  intro h
  exact (Nat.ne_of_lt (below h)) (last h)

/-- Any fixed-scan learner taking a finite list of responses has the
same eventual answer over evidence sets ordered by inclusion. Canonical
address labels remain available. This is not an adaptive rescheduling
result or a statement that interventions need no causal order. -/
theorem directedLimit (learner : List Bool → V) (f : Nat → Bool) (answer : V) :
    (∃ base : List Nat, ∀ xs : List Nat, base ⊆ xs →
      learner ((List.range (gap xs)).map f) = answer) ↔
    (∃ k, ∀ n, k ≤ n → learner ((List.range n).map f) = answer) := by
  constructor
  · rintro ⟨base, ok⟩
    refine ⟨bound base, ?_⟩
    intro n hn
    have sub : base ⊆ List.range n := by
      intro i hi
      exact List.mem_range.mpr (Nat.lt_of_lt_of_le (below hi) hn)
    have cut : gap (List.range n) = n := by
      obtain ⟨early, missing⟩ := gapSpec (List.range n)
      apply Nat.le_antisymm
      · exact Nat.le_of_not_gt (fun h => (Nat.lt_irrefl n) (List.mem_range.mp (early n h)))
      · exact Nat.le_of_not_gt (fun h => missing (List.mem_range.mpr h))
    simpa only [cut] using ok (List.range n) sub
  · rintro ⟨k, ok⟩
    refine ⟨List.range k, ?_⟩
    intro xs sub
    exact ok _ (Nat.le_of_not_gt (fun h => (gapSpec xs).2 (sub (List.mem_range.mpr h))))

#print axioms gapSpec
#print axioms directedLimit

end ObserverGravity.LearningArrow
