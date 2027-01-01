import Std

/-! T102. Scan an alternating six-vertex path from its row endpoint.
This fixes the reversal freedom. A row ordering and a column ordering
each have six possibilities. -/
namespace ObserverGravity.EdgeScan

abbrev Triple := Nat × Nat × Nat

def order : Fin 6 → Triple
  | 0 => (0,1,2)
  | 1 => (0,2,1)
  | 2 => (1,0,2)
  | 3 => (1,2,0)
  | 4 => (2,0,1)
  | 5 => (2,1,0)

theorem covers : ∀ i j k : Fin 3, i ≠ j → i ≠ k → j ≠ k →
    (i.val, j.val, k.val) ∈ (List.finRange 6).map order := by
  decide +kernel

def pigment : Nat → Nat → Nat
  | 0, 0 | 0, 1 | 1, 0 => 0
  | 1, 2 | 2, 1 => 2
  | _, _ => 1

def scan {α : Type} (c : Nat → Nat → α) (p q : Fin 6) :=
  let (a,b,d) := order p
  let (x,y,z) := order q
  (c a x, c b x, c b y, c d y, c d z)

def channels (i j : Nat) : Bool × Bool :=
  (pigment i j == 1, pigment i j == 2)

set_option maxHeartbeats 2000000 in
theorem recover : ∀ p q r s : Fin 6,
    scan channels p q = scan channels r s → p = r ∧ q = s := by
  decide +kernel

def words (c : Nat → Nat → Bool) :=
  (List.finRange 6).flatMap fun p => (List.finRange 6).map fun q => scan c p q

theorem firstChannel : (words (fun i j => (channels i j).1)).eraseDups.length = 23 := by
  decide +kernel

/-- The first trace coincides, although C0 moves from step 3 to step 5
from R0. A second-channel difference occurs at the central edge. -/
theorem ambiguity :
    let first := fun i j => (channels i j).1
    scan first 0 2 = scan first 0 3 ∧
    scan pigment 0 2 = (0,1,0,1,1) ∧ scan pigment 0 3 = (0,1,2,1,1) := by
  decide +kernel

#print axioms covers
#print axioms recover
#print axioms firstChannel
#print axioms ambiguity
end ObserverGravity.EdgeScan
