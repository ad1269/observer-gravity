import Std

/-!
O01 / T12. The discrete energy bookkeeping behind a deterministic flip
and the inversion of signed battery readings. Energies are integer ticks.
No Hilbert-space, clock or control assumptions are discharged here.
-/
namespace ObserverGravity.Echo

variable {S : Type}

def jump (E : S → Int) (f : S → S) (x : S) := E (f x) - E x

/-- An energy-preserving transition fixes the outgoing battery level. -/
theorem exchange (E : S → Int) (f : S → S) (x : S) (b k : Int)
    (balance : E x + b = E (f x) + k) :
    b - k = jump E f x := by unfold jump; omega

/-- The reversible matched transfer. Its second application stays in the
same finite spectrum whenever the original two levels were admitted. -/
def lift (E : S → Int) (f : S → S) (x : S × Int) : S × Int :=
  (f x.1, x.2 - jump E f x.1)

theorem liftInv (E : S → Int) (f : S → S) (hf : ∀ z, f (f z) = z)
    (x : S × Int) :
    lift E f (lift E f x) = x ∧
    E (lift E f x).1 + (lift E f x).2 = E x.1 + x.2 := by
  rcases x with ⟨y,k⟩
  simp [lift, jump, hf y]
  omega

def run (steps : List (S → S)) (x : S) := steps.foldl (fun y f => f y) x

/-- If labels can be connected by measured flips, no other energy
difference is ambiguous. Applied separately on disconnected components. -/
theorem sameDifference (E G : S → Int) (steps : List (S → S))
    (agree : ∀ f ∈ steps, ∀ z, jump E f z = jump G f z) (x : S) :
    E (run steps x) - E x = G (run steps x) - G x := by
  induction steps generalizing x with
  | nil => simp [run]
  | cons f fs ih =>
    have one := agree f (by simp) x
    have rest := ih (fun g hg => agree g (List.mem_cons_of_mem f hg)) (f x)
    change E (run fs (f x)) - E x = G (run fs (f x)) - G x
    unfold jump at one
    omega

theorem upToConstant (E G : S → Int) (root : S) (menu : (S → S) → Prop)
    (connected : ∀ x, ∃ steps, (∀ f ∈ steps, menu f) ∧ run steps root = x)
    (agree : ∀ f, menu f → ∀ z, jump E f z = jump G f z) :
    ∃ c : Int, ∀ x, E x = G x + c := by
  refine ⟨E root - G root, ?_⟩
  intro x
  obtain ⟨steps, hs, hx⟩ := connected x
  have h := sameDifference E G steps (fun f hf => agree f (hs f hf)) root
  rw [hx] at h
  omega

/-- Two sign choices with every other spin fixed. R absorbs terms
independent of the flipped sign, and C absorbs the rest of its field. -/
def pairEnergy (J C : Int) (R : Bool → Int) (a d : Bool) : Int :=
  let l := C + (if d then J else -J)
  R d + (if a then -l else l)

theorem mixedDifference (J C : Int) (R : Bool → Int) :
    (pairEnergy J C R false true - pairEnergy J C R true true) -
    (pairEnergy J C R false false - pairEnergy J C R true false) = 4 * J := by
  simp [pairEnergy]
  omega

/-- The outgoing battery must depend on an interacting neighbor. -/
theorem missingNeighbor (J C b : Int) (R : Bool → Int) (k : Bool → Int)
    (balance : ∀ d, pairEnergy J C R true d + b = pairEnergy J C R false d + k d)
    (edge : J ≠ 0) : k true ≠ k false := by
  have p := balance true
  have m := balance false
  have gap := mixedDifference J C R
  omega

#print axioms exchange
#print axioms liftInv
#print axioms sameDifference
#print axioms upToConstant
#print axioms mixedDifference
#print axioms missingNeighbor
end ObserverGravity.Echo
