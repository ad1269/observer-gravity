import Std

/-!
Two cuts of an orbital-resolved hinge. Lengths and durations are in eighths
of the original unit. Orbital is relative to the launch orbital. The two
orthogonal transitions on a physical edge are charged by their union
at each cut. The angular inequalities themselves are hypotheses.
-/
namespace ObserverGravity.Hinge

inductive Trial where
  | bare | plus | minus

def h : Trial → Nat
  | .bare => 48
  | .plus => 42
  | .minus => 56

/-- All rim sites have the same potential. -/
inductive Site where
  | a | b | rim

inductive Orbital where
  | launch | other

/-- The two cuts are f < h/2 and f < h. -/
inductive Cut where
  | low | high

def potential (t : Trial) : Site → Orbital → Nat
  | .a, .launch => 0
  | .rim, .launch => h t / 2
  | _, _ => h t

def inside (t : Trial) (c : Cut) (x : Site) (s : Orbital) : Bool :=
  decide (potential t x s < match c with | .low => h t / 2 | .high => h t)

/-- The spin within each orbital is unrestricted. The axial edge is
diagonal, with possibly unequal rates on its two orbital components. -/
inductive Edge where
  | axial | spokeA | spokeB | rimKeep | rimFlip

def ends : Edge → Site × Site
  | .axial => (.a, .b)
  | .spokeA => (.a, .rim)
  | .spokeB => (.b, .rim)
  | .rimKeep | .rimFlip => (.rim, .rim)

def arrive : Edge → Orbital → Orbital
  | .rimFlip, .launch => .other
  | .rimFlip, .other => .launch
  | _, s => s

def crosses (t : Trial) (c : Cut) (e : Edge) (s : Orbital) : Bool :=
  inside t c (ends e).1 s != inside t c (ends e).2 (arrive e s)

def charged (t : Trial) (c : Cut) (e : Edge) : Bool :=
  crosses t c e .launch || crosses t c e .other

theorem axial_only_launch (t : Trial) (c : Cut) :
    crosses t c .axial .launch = true ∧ crosses t c .axial .other = false := by
  cases t <;> cases c <;> decide

theorem cut_table (t : Trial) :
    (charged t .low .axial, charged t .high .axial) = (true, true) ∧
    (charged t .low .spokeA, charged t .high .spokeA) = (true, false) ∧
    (charged t .low .spokeB, charged t .high .spokeB) = (false, true) ∧
    (charged t .low .rimKeep, charged t .high .rimKeep) = (false, false) ∧
    (charged t .low .rimFlip, charged t .high .rimFlip) = (false, true) := by
  cases t <;> decide

def width (t : Trial) (e : Edge) : Nat :=
  (if charged t .low e then h t / 2 else 0) +
  (if charged t .high e then h t / 2 else 0)

theorem union_width (t : Trial) :
    width t .axial = h t ∧ width t .spokeA ≤ 40 ∧ width t .spokeB ≤ 40 ∧
    width t .rimKeep = 0 ∧ width t .rimFlip ≤ 32 := by
  cases t <;> decide

/-- Numerators of total nonnegative integrated times per edge class.
The denominator q is shared, so fractional schedules are allowed. -/
abbrev Times := Edge → Nat

def total (p : Times) : Nat :=
  p .axial + p .spokeA + p .spokeB + p .rimKeep + p .rimFlip

def active (t : Trial) (c : Cut) (p : Times) (e : Edge) : Nat :=
  if charged t c e then p e else 0

/-- Multiply a normalized cut inequality by 160 h q.
The spoke coefficient is 160 h / 40 and the rim coefficient 160 h / 32. -/
def angular (t : Trial) (c : Cut) (q : Nat) (p : Times) : Prop :=
  160 * h t * q ≤ 160 * active t c p .axial +
    4 * h t * (active t c p .spokeA + active t c p .spokeB) +
    5 * h t * (active t c p .rimKeep + active t c p .rimFlip)

/-- Both cut inequalities force a positive time overhead for every
nonaxial control. The uniform coefficients use the largest h, 56. -/
theorem overhead (t : Trial) (q : Nat) (p : Times)
    (low : angular t .low q p) (high : angular t .high q p) :
    40 * (h t * q) + 12 * (p .spokeA + p .spokeB) +
      5 * p .rimFlip + 40 * p .rimKeep ≤ 40 * total p := by
  cases t <;> simp [angular, active, charged, crosses, inside, potential,
    ends, arrive, h, total] at * <;> omega

theorem time_bound (t : Trial) (q : Nat) (p : Times)
    (low : angular t .low q p) (high : angular t .high q p) :
    h t * q ≤ total p ∧
    (total p = h t * q → p .axial = h t * q ∧ p .spokeA = 0 ∧
      p .spokeB = 0 ∧ p .rimKeep = 0 ∧ p .rimFlip = 0) := by
  have := overhead t q p low high
  unfold total at *
  omega

/-- The lower bound is attained in the two-inequality relaxation.
Implementing an axial transfer by a Hamiltonian is a separate question. -/
def direct (t : Trial) (q : Nat) : Times
  | .axial => h t * q
  | _ => 0

theorem tight (t : Trial) (q : Nat) :
    total (direct t q) = h t * q ∧
    angular t .low q (direct t q) ∧ angular t .high q (direct t q) := by
  cases t <;> simp [angular, active, charged, crosses, inside, potential,
    ends, arrive, h, total, direct] <;> omega

/-- Integer checks for the proposed cosine. All subtractions are exact
and denominators positive, so the comparisons preserve order. -/
def num (t : Trial) : Nat := 68 * 64 - h t * h t
def den (t : Trial) : Nat := 100 * 64 - h t * h t

theorem ratio_domain (t : Trial) :
    h t * h t < 68 * 64 ∧ 0 < num t ∧ num t < den t := by
  cases t <;> decide

theorem half_comparison :
    2 * num .bare = den .bare ∧
    2 * num .plus > den .plus ∧
    2 * num .minus < den .minus := by
  decide

#print axioms axial_only_launch
#print axioms cut_table
#print axioms union_width
#print axioms overhead
#print axioms time_bound
#print axioms tight
#print axioms ratio_domain
#print axioms half_comparison

end ObserverGravity.Hinge
