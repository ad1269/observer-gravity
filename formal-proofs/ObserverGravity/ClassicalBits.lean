import Std

/-!
The classical overlap test in R2c. On joint eigenspaces of the three
commuting bits use coordinates (B,C,F), with false denoting 0. These
identities count diagonal projectors and give coefficients on matrix
units. Establishing the sharp bit cycle and invariant sectors from
observed probabilities, and the spectral argument, are analytic steps.
-/
namespace ObserverGravity.ClassicalBits

abbrev Bits := Bool × Bool × Bool
def pair (x : Bits) := (x.1, x.2.1)
def cycle (x : Bits) : Bits := (x.2.2, x.1, x.2.1)
def hit (a : Bool) (x : Bits) : Bool := pair x == (a,a)
def uniform (a : Bool) (x : Bits) : Bool := hit a x && (x.2.2 == a)
def majority (x : Bits) := if x.1 == x.2.1 then x.1 else x.2.2
def minorityB (x : Bits) : Bool := x.1 != majority x
def mark (b : Bool) : Int := if b then 1 else 0
def weight (x : Bits) := mark x.1 + mark x.2.1 + mark x.2.2

/-- Three translated equal-pair projectors count a majority once
and a uniform string three times. -/
theorem count (a b c f : Bool) :
    let x : Bits := (b,c,f)
    mark (hit a x) + mark (hit a (cycle x)) + mark (hit a (cycle (cycle x))) =
      mark (majority x == a) + 2 * mark (uniform a x) := by
  cases a <;> cases b <;> cases c <;> cases f <;> decide

/-- The minority at B is seen as an equal pair after two steps, with
the all-equal component removed. -/
theorem shifted (a b c f : Bool) :
    let x : Bits := (b,c,f)
    mark (hit a (cycle (cycle x))) =
      mark (uniform a x) + mark (minorityB x && (majority x == a)) := by
  cases a <;> cases b <;> cases c <;> cases f <;> decide

/-- Keep (!a,a) and set all other input pairs to (!a,!a).
For a=false this keeps 10 and sends everything else to 11. -/
def write (a : Bool) (p : Bool × Bool) : Bool × Bool :=
  if p == (!a,a) then p else (!a,!a)

theorem fixedPort (a b c : Bool) :
    (write a (b,c)).1 = !a ∧ write a (!a,c) = (!a,c) := by
  cases a <;> cases b <;> cases c <;> decide

/-- In the sector of majority a, the only possible output of the
writer is the string with a unique minority at B. -/
theorem exposed (a b c f : Bool) :
    let y := write a (b,c)
    let x : Bits := (y.1,y.2,f)
    (majority x = a) ↔ ((b,c) = (!a,a) ∧ x = (!a,a,a)) := by
  cases a <;> cases b <;> cases c <;> cases f <;> decide

/-- In weight one, measuring 00 after two steps reads the original B. -/
theorem one (b c f : Bool) :
    let x : Bits := (b,c,f)
    weight x = 1 → hit false (cycle (cycle x)) = b := by
  cases b <;> cases c <;> cases f <;> decide

/-- On any matrix unit in a common majority sector, dephasing B has
coefficient 1 - q(row) - q(col) + 2 q(row) q(col), for q = minorityB. -/
theorem dephase (b c f d e g : Bool) :
    let x : Bits := (b,c,f)
    let y : Bits := (d,e,g)
    let q := mark (minorityB x)
    let r := mark (minorityB y)
    majority x = majority y → mark (b == d) = 1 - q - r + 2*q*r := by
  cases b <;> cases c <;> cases f <;> cases d <;> cases e <;> cases g <;> decide

#print axioms count
#print axioms shifted
#print axioms fixedPort
#print axioms exposed
#print axioms one
#print axioms dephase
end ObserverGravity.ClassicalBits

namespace ObserverGravity.ClassicalBits

/-- T44. For fixed shared bits, a and not-a label the two possible
outer values. Common denominators are suppressed. The encoded weights
are p - d on the matching branch and d on the flipped branch. -/
def entry (p : Bool → Int) (d : Int) (a e : Bool) :=
  if a = e then p a - d else d

theorem bothMargins (p : Bool → Int) (d : Int) (a : Bool) :
    entry p d a false + entry p d a true = p a ∧
    entry p d false a + entry p d true a = p a := by
  cases a <;> simp [entry] <;> omega

/-- The output labels can be decoded to the logical bit and flip flag. -/
theorem decode (f r : Bool) : (f, xor f (xor f r)) = (f,r) := by
  cases f <;> cases r <;> rfl

/-- Intertwining on a closed class of subnormalized states extends
along any finite outcome branch, even if the branch has zero weight.
In T44 the class is block diagonal, and reduce is partial trace over R.
Verifying that a quantum step satisfies the assumptions is analytic. -/
theorem history {X Y I : Type} (ok : X → Prop) (reduce : X → Y)
    (big : X → I → X) (small : Y → I → Y)
    (closed : ∀ x i, ok x → ok (big x i))
    (step : ∀ x i, ok x → reduce (big x i) = small (reduce x) i)
    (inputs : List I) (x : X) (h : ok x) :
    reduce (inputs.foldl big x) = inputs.foldl small (reduce x) := by
  induction inputs generalizing x with
  | nil => rfl
  | cons i rest ih =>
    simp only [List.foldl_cons]
    rw [ih _ (closed x i h), step x i h]

#print axioms bothMargins
#print axioms decode
#print axioms history
end ObserverGravity.ClassicalBits
