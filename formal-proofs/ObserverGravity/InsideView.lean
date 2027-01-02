import Std

/-! T108. The observer can change its policy after every observation.
One trace, a family of interventions and the location of the responder
are three different identification problems. -/
namespace ObserverGravity.InsideView

variable {S A Y E F : Type}

structure Agent (S A Y : Type) where
  act : S → A
  update : S → Y → S

abbrev Plant (E A Y : Type) := E → A → Y × E

def run (c : Agent S A Y) (p : Plant E A Y) : Nat → S → E → List (A × Y) × S
  | 0, s, _ => ([], s)
  | n+1, s, e =>
    let a := c.act s
    let r := p e a
    let tail := run c p n (c.update s r.1) r.2
    ((a,r.1) :: tail.1, tail.2)

def tape (fallback : Y) : Plant (List Y) A Y
  | [], _ => (fallback, [])
  | y :: ys, _ => (y, ys)

/-- The tape is selected for this initial observer and horizon.
It has no channel from the chosen action. -/
theorem replay (c : Agent S A Y) (p : Plant E A Y) (fallback : Y)
    (n : Nat) (s : S) (e : E) :
    ∃ ys : List Y, ys.length = n ∧ run c (tape fallback) n s ys = run c p n s e := by
  induction n generalizing s e with
  | zero => exact ⟨[], rfl, rfl⟩
  | succ n ih =>
    obtain ⟨ys, len, eq⟩ := ih (c.update s (p e (c.act s)).1) (p e (c.act s)).2
    exact ⟨(p e (c.act s)).1 :: ys, by simp [len], by simp only [run, tape, eq]⟩

/-- A new choice made after commitment tests a restriction on the tape.
This says one of two choices exposes it, not that a single pass certifies the plant. -/
theorem challenge (f : A → Y) (i j : A) (diff : f i ≠ f j) (fixed : Y) :
    fixed ≠ f i ∨ fixed ≠ f j := by
  by_cases h : fixed = f i
  · exact Or.inr (h.symm ▸ diff : fixed ≠ f j)
  · exact Or.inl h

/-- An emulator preserving outputs and the relation on successor states
passes every finite adaptive experiment, including the final self-report. -/
theorem indistinguishable (p : Plant E A Y) (q : Plant F A Y) (R : E → F → Prop)
    (step : ∀ e f, R e f → ∀ a,
      (p e a).1 = (q f a).1 ∧ R (p e a).2 (q f a).2)
    (c : Agent S A Y) (n : Nat) (s : S) (e : E) (f : F) (h : R e f) :
    run c p n s e = run c q n s f := by
  induction n generalizing s e f with
  | zero => rfl
  | succ n ih =>
    obtain ⟨out, rel⟩ := step e f h (c.act s)
    simp only [run, out, ih (c.update s (q f (c.act s)).1) _ _ rel]

#print axioms replay
#print axioms challenge
#print axioms indistinguishable

end ObserverGravity.InsideView
