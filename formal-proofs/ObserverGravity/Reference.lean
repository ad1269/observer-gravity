import Std

/-!
P09d. Integer units for finite matrix entries (clear a common denominator).
The reverse mixed test uses [D,Q] = DQ - QD. The two compressed endpoints
diagonalize Q on the tested sector. A column of its residual and the
opposite row of D contract through the complement, and vice versa.
Real coefficients suffice for the algebra below. For a real part of a
complex matrix entry the reduction to real components is external.
-/

namespace ObserverGravity.Reference

/-- Endpoint error bookkeeping even when Q fails to have the target
eigenvalue on either side. The residuals are contractions, not norms. -/
theorem endpoint {S : Type} (D Q : S → S) (x : S) (read : S → Int)
    (e f a b : Int)
    (right : read (D (Q x)) = e * read (D x) + a)
    (left : read (Q (D x)) = f * read (D x) + b) :
    read (D (Q x)) - read (Q (D x)) =
      -((f-e) * read (D x)) + a - b := by
  rw [Int.sub_mul]
  omega

/-- Each intermediate coordinate contributes two products. Indices
i and f denote initial ket and final bra, respectively. -/
structure Channel where
  df : Int
  qi : Int
  qf : Int
  di : Int

abbrev sq (x : Int) := x * x

def extra : List Channel → Int
  | [] => 0
  | c :: cs => c.df * c.qi - c.qf * c.di + extra cs

def cost : List Channel → Int
  | [] => 0
  | c :: cs => sq c.df + sq c.qi + sq c.qf + sq c.di + cost cs

theorem young (x y : Int) :
    -(sq x + sq y) ≤ 2*(x*y) ∧ 2*(x*y) ≤ sq x + sq y := by
  have nn (a : Int) : 0 ≤ a*a := by
    rcases Int.le_total 0 a with h | h
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos h h
  have pos := nn (x+y)
  have neg := nn (x-y)
  rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm y x] at pos
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm y x] at neg
  unfold sq
  constructor <;> omega

/-- Product leakage cannot exceed half the sum of the four squared
endpoint leakage norms, regardless of the size of the complement. -/
theorem cross (cs : List Channel) :
    -cost cs ≤ 2 * extra cs ∧ 2 * extra cs ≤ cost cs := by
  induction cs with
  | nil => simp [extra, cost]
  | cons c cs ih =>
    have a := young c.df c.qi
    have b := young c.qf c.di
    rw [cost, extra]
    constructor <;> omega

/-- Compressed reverse bracket plus all paths out of the sector.
Here v is the in-sector shift vertex and f-e is the measured gap. -/
def bracket (e f v : Int) (cs : List Channel) :=
  e*v - f*v + extra cs

theorem necessary (e f v tol : Int) (cs : List Channel)
    (lo : -tol ≤ bracket e f v cs) (hi : bracket e f v cs ≤ tol) :
    2*((f-e)*v) ≤ cost cs + 2*tol ∧
    -2*((f-e)*v) ≤ cost cs + 2*tol := by
  have h := cross cs
  unfold bracket at lo hi
  rw [Int.sub_mul]
  constructor <;> omega

/-- A common squared leakage budget per leg. -/
theorem impossible (e f v tol budget : Int) (cs : List Channel)
    (small : cost cs ≤ 4*budget)
    (signal : 2*budget + tol < (f-e)*v) :
    ¬ (-tol ≤ bracket e f v cs ∧ bracket e f v cs ≤ tol) := by
  rintro ⟨lo, hi⟩
  have h := necessary e f v tol cs lo hi
  omega

/-- Let the two generators have different costs. Degrees of u and w
permit reciprocal rescaling after clearing positive denominators. -/
def shiftCost : List Channel → Int
  | [] => 0
  | c :: cs => sq c.df + sq c.di + shiftCost cs

def clockCost : List Channel → Int
  | [] => 0
  | c :: cs => sq c.qi + sq c.qf + clockCost cs

def scale (u w : Int) (c : Channel) : Channel :=
  ⟨u*c.df, w*c.qi, w*c.qf, u*c.di⟩

theorem weighted (u w : Int) (cs : List Channel) :
    2*(u*w*extra cs) ≤ sq u*shiftCost cs + sq w*clockCost cs := by
  have terms : extra (cs.map (scale u w)) = u*w*extra cs := by
    induction cs with
    | nil => simp [extra]
    | cons c cs ih =>
      simp only [List.map_cons, extra, ih, scale, Int.mul_add, Int.mul_sub,
        Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have costs : cost (cs.map (scale u w)) =
      sq u*shiftCost cs + sq w*clockCost cs := by
    clear terms
    induction cs with
    | nil => simp [cost, shiftCost, clockCost]
    | cons c cs ih =>
      simp only [List.map_cons, cost, ih, scale, shiftCost, clockCost,
        sq, Int.mul_add, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      omega
  rw [← terms, ← costs]
  exact (cross _).2

/-- Exact product obstruction, without assuming a nonzero leakage.
Choose the weights using the measured entries themselves. -/
theorem product (cs : List Channel) :
    sq (extra cs) ≤ shiftCost cs * clockCost cs := by
  rcases (show 0 < clockCost cs ∨ clockCost cs ≤ 0 by omega) with pos | zero
  · apply Int.le_of_mul_le_mul_left _ pos
    have h := weighted (clockCost cs) (extra cs) cs
    simp only [sq, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] at h ⊢
    omega
  · suffices clockCost cs = 0 ∧ extra cs = 0 by
      simp [this.1, this.2, sq]
    have nn (a : Int) : 0 ≤ sq a := by
      rcases Int.le_total 0 a with h | h
      · exact Int.mul_nonneg h h
      · exact Int.mul_nonneg_of_nonpos_of_nonpos h h
    induction cs with
    | nil => simp [clockCost, extra]
    | cons c cs ih =>
      rw [clockCost] at zero
      have a := nn c.qi
      have b := nn c.qf
      obtain ⟨h, e⟩ := ih (by omega)
      have i : c.qi = 0 := by
        have z : c.qi*c.qi = 0 := (show sq c.qi = 0 by omega)
        exact (Int.mul_eq_zero.mp z).elim id id
      have f : c.qf = 0 := by
        have z : c.qf*c.qf = 0 := (show sq c.qf = 0 by omega)
        exact (Int.mul_eq_zero.mp z).elim id id
      simp [clockCost, extra, i, f, h, e, sq]

/-! Four-state witness. Divide both operators by n² for n positive.
Q has compressed gap 2/n² and D has unit compressed shift.
The first two coordinates are tested, the last two are auxiliary. -/
structure Four where
  i : Int
  f : Int
  u : Int
  v : Int

def clock (n : Int) (x : Four) : Four :=
  ⟨n*n*x.i + n*x.u, (n*n+2)*x.f + n*x.v,
    n*x.i + (n*n+2)*x.u, n*x.f + n*n*x.v⟩

def shift (n : Int) (x : Four) : Four :=
  ⟨n*n*x.f - n*x.v, n*n*x.i + n*x.u,
    n*x.f + n*n*x.v, -n*x.i + n*n*x.u⟩

theorem commute (n : Int) (x : Four) :
    shift n (clock n x) = clock n (shift n x) := by
  have twice (a : Int) : 2 * a = a + a := by omega
  simp only [shift, clock, Four.mk.injEq, Int.neg_mul, Int.add_mul,
    Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_neg, Int.mul_assoc,
    twice]
  exact ⟨by omega, by omega, by omega, by omega⟩

def initial : Four := ⟨1,0,0,0⟩
def finalState : Four := ⟨0,1,0,0⟩

/-- Read the four leakage columns of these symmetric operators. -/
def paths (n : Int) : List Channel :=
  let a := shift n finalState
  let b := clock n initial
  let c := clock n finalState
  let d := shift n initial
  [⟨a.u,b.u,c.u,d.u⟩, ⟨a.v,b.v,c.v,d.v⟩]

theorem sharp (n : Int) :
    let e := (clock n initial).i
    let f := (clock n finalState).f
    let v := (shift n initial).f
    f-e = 2 ∧ v = n*n ∧ bracket e f v (paths n) = 0 ∧
    cost (paths n) = 2*((f-e)*v) := by
  simp [paths, clock, shift, initial, finalState, bracket, sq, cost,
    extra, Int.neg_mul, Int.mul_neg, Int.add_mul]
  exact ⟨by omega, by omega, by omega⟩

#print axioms endpoint
#print axioms young
#print axioms cross
#print axioms necessary
#print axioms impossible
#print axioms weighted
#print axioms product
#print axioms commute
#print axioms sharp
end ObserverGravity.Reference
