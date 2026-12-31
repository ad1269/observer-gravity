import Std

/-!
T48, A51. The occupation projector P and the exchange X act by
zeroing or swapping a row/column. Their joint commutant is scalar.
The second part counts signed contributions at the two lags and
proves a squared residual identity componentwise on integer data.
The reduction from measurement probabilities to a commutant, the
support argument for the two-clock window, and Hilbert space norm
estimates for states outside the rational grid are analytic.
-/
namespace ObserverGravity.RouteReader

structure Block (E : Type) where
  aa : E
  ab : E
  ba : E
  bb : E

variable {E : Type} [Zero E]

def leftP (m : Block E) : Block E := ⟨m.aa, m.ab, 0, 0⟩
def rightP (m : Block E) : Block E := ⟨m.aa, 0, m.ba, 0⟩
def leftX (m : Block E) : Block E := ⟨m.ba, m.bb, m.aa, m.ab⟩
def rightX (m : Block E) : Block E := ⟨m.ab, m.aa, m.bb, m.ba⟩

theorem occupation (m : Block E) :
    leftP m = rightP m ↔ m.ab = 0 ∧ m.ba = 0 := by
  constructor
  · intro h
    exact ⟨congrArg Block.ab h, (congrArg Block.ba h).symm⟩
  · rintro ⟨x,y⟩
    simp [leftP, rightP, x, y]

theorem twoReaders (m : Block E) :
    leftP m = rightP m ∧ leftX m = rightX m ↔
      m.ab = 0 ∧ m.ba = 0 ∧ m.aa = m.bb := by
  rw [occupation]
  constructor
  · rintro ⟨⟨x,y⟩,h⟩
    exact ⟨x,y,congrArg Block.ba h⟩
  · rintro ⟨x,y,z⟩
    exact ⟨⟨x,y⟩, by simp [leftX, rightX, x, y, z]⟩

inductive Site where | i | j
open Site

abbrev Cut := Int × Int
def legal (c : Cut) :=
  decide (c.1 ≤ c.2 + 1 ∧ c.2 ≤ c.1 + 1)

def raise (e : Site) (c : Cut) : Cut :=
  match e with
  | i => (c.1+1,c.2)
  | j => (c.1,c.2+1)

/-- Read signed paths chronologically. A and B are one component
of the two arm outputs from the same flat input. The forced first
raise from either lag has already been factored out. -/
def product (c : Cut) (a b : Int) (r s t : Site) : Int :=
  let x := raise r c
  let y := raise s x
  let z := raise t y
  if legal x && legal y && legal z && decide (z = ((1,1) : Cut)) then
    match s with
    | j => -a
    | i => -b
  else 0

/-- [[Q_i,Q_j],Q_j] + [[Q_i,Q_j],Q_i] on three-raise paths. -/
def mixed (c : Cut) (a b : Int) :=
  let w := product c a b
  (w j j i - 2*w j i j + w i j j) + (2*w i j i - w j i i - w i i j)

theorem bothLags (a b : Int) :
    mixed (0,-1) a b = 2*b-a ∧ mixed (-1,0) a b = b-2*a := by
  change (-a - 2*(-b) + 0) + (2*0 - 0 - 0) = 2*b-a ∧
    (0 - 2*0 + 0) + (2*(-a) - 0 - (-b)) = b-2*a
  omega

def sq (x : Int) := x*x
private theorem diff (x y : Int) :
    sq (x-y) = sq x + sq y - 2 * (x*y) := by
  simp only [sq, Int.sub_mul, Int.mul_sub, Int.mul_comm y x]
  omega

private theorem twice (x : Int) : sq (2*x) = 4 * sq x := by
  simp only [sq, Int.mul_assoc, Int.mul_left_comm x 2]
  omega

theorem residual (a b : Int) :
    sq (mixed (0,-1) a b) + sq (mixed (-1,0) a b) =
      sq a + sq b + 4 * sq (b-a) := by
  rw [(bothLags a b).1, (bothLags a b).2, diff, diff, diff, twice, twice]
  rw [Int.mul_assoc, Int.mul_left_comm b 2 a]
  omega

theorem cannotCancel (a b : Int) :
    mixed (0,-1) a b = 0 ∧ mixed (-1,0) a b = 0 ↔ a = 0 ∧ b = 0 := by
  rw [(bothLags a b).1, (bothLags a b).2]
  omega

/-- Real part r of the overlap in common integer units n.
Given an initial distinguishing inequality, bound the signal
by the squared one-lag excess after clearing denominators. -/
theorem distinguish (r n d : Int) (h : sq d + sq r ≤ sq n) :
    sq n + 2 * sq d ≤ 5 * sq n - 4 * (n*r) := by
  have nonneg : 0 ≤ sq (n-r) := by
    rcases Int.le_total 0 (n-r) with hp | hn
    · exact Int.mul_nonneg hp hp
    · exact Int.mul_nonneg_of_nonpos_of_nonpos hn hn
  rw [diff] at nonneg
  omega

#print axioms occupation
#print axioms twoReaders
#print axioms bothLags
#print axioms residual
#print axioms cannotCancel
#print axioms distinguish
end ObserverGravity.RouteReader
