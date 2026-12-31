import Std

/-!
T46. Two clocks i,j relative to a flat cut. The window [-1,1] is
sufficient for the selected matrix element. The net height gain is
three in three factors, so a path to the target cannot lower, stay,
or move a third clock. The extension to a general graph by this
support argument is separate from the finite computation below.
-/
namespace ObserverGravity.RecordLag

inductive Site where | i | j
open Site

abbrev Cut := Int × Int
def lag : Cut := (0, -1)
def target : Cut := (1, 1)

def legal (c : Cut) : Bool :=
  decide (-1 ≤ c.1 ∧ c.1 ≤ 1 ∧ -1 ≤ c.2 ∧ c.2 ≤ 1 ∧
          c.1 ≤ c.2+1 ∧ c.2 ≤ c.1+1)

def move (s : Site) (d : Int) (c : Cut) : Cut :=
  match s with
  | i => (c.1+d, c.2)
  | j => (c.1, c.2+d)

/-- Chronological lists of unit raises. -/
def reaches : List Site → Cut → Bool
  | [], c => decide (c = target)
  | s :: w, c => legal (move s 1 c) && reaches w (move s 1 c)

theorem paths :
    reaches [j,j,i] lag = true ∧ reaches [j,i,j] lag = true ∧
    reaches [i,j,j] lag = false := by decide

abbrev Vec := Cut → Int
def ket (c : Cut) : Vec := fun x => if x = c then 1 else 0

/-- Site Laplacian on the legal window, including its diagonal. -/
def Q (s : Site) (v : Vec) (c : Cut) : Int :=
  let part := fun (d : Int) =>
    if legal (move s d c) then v c - v (move s d c) else 0
  if legal c then part 1 + part (-1) else 0

def H (v : Vec) : Vec := fun c => Q i v c + Q j v c
def C (v : Vec) : Vec := fun c => Q i (Q j v) c - Q j (Q i v) c

theorem signedProducts :
    Q i (Q j (Q j (ket lag))) target = -1 ∧
    Q j (Q i (Q j (ket lag))) target = -1 ∧
    Q j (Q j (Q i (ket lag))) target = 0 := by decide

/-- The coefficient of [C,H] at this record is nonzero even with
both summands of H and all legal diagonal and backward terms. -/
theorem reverse :
    C (H (ket lag)) target - H (C (ket lag)) target = 1 := by decide

def weighted (w : Int) : Int :=
  w * (C (H (ket lag)) target - H (C (ket lag)) target)

theorem detectable (w : Int) : weighted w = w := by
  rw [weighted, reverse, Int.mul_one]

theorem noEdge (w : Int) : weighted w = 0 ↔ w = 0 := by rw [detectable]

#print axioms paths
#print axioms signedProducts
#print axioms reverse
#print axioms detectable
#print axioms noEdge
end ObserverGravity.RecordLag
