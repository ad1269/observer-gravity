import Std

/-!
P09d.12, R1j and R3j. Finite reductions in integer units after clearing
denominators. A common affine particle charge, the open channels and
the marked contacts and clock controls are hypotheses. No scattering limit is formalized.
-/

namespace ObserverGravity.Junction

section Controller

/-- Incoming charge minus outgoing charge for a split with controller
    increment R. The controller gains energy Δ. -/
theorem splitResidual (a x y z Δ R u v w : Int) (energy : x = y + z + Δ) :
    (a*x + u) - ((a*y + v) + (a*z + w) + R) = u-v-w-(R-a*Δ) := by
  rw [energy, Int.mul_add, Int.mul_add]
  omega

/-- d = R - a*Δ is the controller's excess charge. -/
def Flips (u v w d : Int) : Prop :=
  u-v-w = d ∧ v-u-w = d ∧ w-u-v = d

theorem twoFlips (u v w d : Int) :
    (u-v-w = d ∧ v-u-w = d) ↔ (u = v ∧ w = -d) := by
  omega

/-- Three changing channels still permit one common particle offset. -/
theorem threeFlips (u v w d : Int) :
    Flips u v w d ↔ u = -d ∧ v = -d ∧ w = -d := by
  unfold Flips
  omega

/-- A non-energy charge for any gap. Particles carry E-1, the excited
    controller carries Δ+1 above its ground-state charge. -/
theorem hiddenCount (Δ : Int) :
    Flips (-1) (-1) (-1) ((Δ+1) - 1*Δ) ∧ Δ+1 ≠ 1*Δ := by
  unfold Flips
  omega

/-- One extra channel with the controller unchanged kills that freedom.
    No lower bound on the gain a follows. -/
theorem calibrated (u v w R a Δ : Int) :
    (Flips u v w (R-a*Δ) ∧ u-v-w = 0) ↔
      u = 0 ∧ v = 0 ∧ w = 0 ∧ R = a*Δ := by
  rw [threeFlips]
  omega

def Within (η x : Int) : Prop := -η ≤ x ∧ x ≤ η

def Approx (η u v w d : Int) : Prop :=
  Within η (u-v-w-d) ∧ Within η (v-u-w-d) ∧ Within η (w-u-v-d)

theorem commonOffset {η u v w d : Int} (h : Approx η u v w d) :
    Within η (u+d) ∧ Within η (v+d) ∧ Within η (w+d) := by
  unfold Approx Within at *
  repeat' constructor
  all_goals omega

/-- Independent error budgets η for changing and ε for unchanged. -/
theorem calibrationError {η ε u v w d : Int} (h : Approx η u v w d)
    (same : Within ε (u-v-w)) :
    Within (η+ε) d ∧ Within (2*η+ε) u ∧
    Within (η+ε) v ∧ Within (η+ε) w := by
  unfold Approx at h
  unfold Within at *
  repeat' constructor
  all_goals omega

/-- Every upper bound in calibrationError is attained in magnitude
    at once. -/
theorem sharp (η ε : Int) (h : 0 ≤ η) (k : 0 ≤ ε) :
    let u := 2*η+ε
    let v := η+ε
    Approx η u v v (-v) ∧ Within ε (u-v-v) := by
  dsimp only [Approx, Within]
  omega

end Controller

section Clock

/-- The incoming leg has clock energy ω n while the split leg has none.
    The same equation applies on both clock branches n = ±1. -/
theorem shiftedGap (x y z Δ ω n : Int) :
    (x + ω*n = y + z + Δ) ↔ (x = y + z + (Δ - ω*n)) := by
  omega

/-- A row holds two complex amplitudes in the same outgoing mode.
    Include unobserved degrees of freedom in the mode index. -/
structure Mode where
  a : Int
  b : Int
  c : Int
  d : Int

def sum (f : Mode → Int) (m : List Mode) := (m.map f).sum
def plus (r : Mode) := r.a*r.a + r.b*r.b
def minus (r : Mode) := r.c*r.c + r.d*r.d
def realPart (r : Mode) := r.a*r.c + r.b*r.d
def imagPart (r : Mode) := r.a*r.d - r.b*r.c

private theorem square (x : Int) : 0 ≤ x*x := by
  rw [← Int.natAbs_mul_self]
  exact Int.ofNat_nonneg _

/-- Squared norm of u B − (x + i y) A for one mode. -/
private theorem oneMode (u x y : Int) (r : Mode) :
    0 ≤ u*u*minus r + (x*x+y*y)*plus r -
      (u+u)*(x*realPart r + y*imagPart r) := by
  have h := Int.add_nonneg
    (square (u*r.c - (x*r.a - y*r.b))) (square (u*r.d - (x*r.b + y*r.a)))
  simp only [plus, minus, realPart, imagPart, Int.add_mul, Int.mul_add,
    Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] at h ⊢
  omega

private theorem allModes (u x y : Int) (m : List Mode) :
    0 ≤ u*u*sum minus m + (x*x+y*y)*sum plus m -
      (u+u)*(x*sum realPart m + y*sum imagPart m) := by
  induction m with
  | nil => simp [sum]
  | cons r m ih =>
    have h := oneMode u x y r
    simp only [sum, List.map_cons, List.sum_cons, Int.mul_add] at h ih ⊢
    omega

/-- Finite Cauchy–Schwarz for the two unnormalized clock branches.
    Squared norms use a common denominator, which cancels. -/
theorem quadratures (m : List Mode) :
    let A := sum plus m
    let B := sum minus m
    let X := sum realPart m
    let Y := sum imagPart m
    X*X + Y*Y ≤ A*B := by
  dsimp only
  by_cases h : 0 < sum plus m
  · have a := allModes (sum plus m) (sum realPart m) (sum imagPart m) m
    rw [Int.mul_assoc, Int.mul_comm _ (sum plus m), Int.add_mul] at a
    have b : 0 ≤ sum plus m * (sum plus m * sum minus m -
        (sum realPart m * sum realPart m + sum imagPart m * sum imagPart m)) := by
      rw [Int.mul_sub]
      omega
    have := Int.nonneg_of_mul_nonneg_right b h
    omega
  · have zero : sum plus m = 0 ∧ sum realPart m = 0 ∧ sum imagPart m = 0 := by
      induction m with
      | nil => simp [sum]
      | cons r m ih =>
        have nonneg : 0 ≤ sum plus m := by
          clear h ih
          induction m with
          | nil => simp [sum]
          | cons t m ih =>
            exact Int.add_nonneg (Int.add_nonneg (square t.a) (square t.b)) ih
        have ha := square r.a
        have hb := square r.b
        simp only [sum, List.map_cons, List.sum_cons, plus] at h nonneg ih ⊢
        have h1 : r.a = 0 := by
          have z : r.a*r.a = 0 := by omega
          rcases Int.mul_eq_zero.mp z with z | z <;> exact z
        have h2 : r.b = 0 := by
          have z : r.b*r.b = 0 := by omega
          rcases Int.mul_eq_zero.mp z with z | z <;> exact z
        obtain ⟨a,b,c⟩ := ih (by omega)
        simp [h1, h2, realPart, imagPart] at a b c ⊢
        exact ⟨a,b,c⟩
    simp [zero.1, zero.2.1, zero.2.2]

/-- Leakage with zero mutual overlap adds L to the denominator only.
    For a nonzero denominator the visibility is at most one. -/
theorem visibility (m : List Mode) (L : Int) (hL : 0 ≤ L) :
    let A := sum plus m
    let B := sum minus m
    let X := sum realPart m
    let Y := sum imagPart m
    4*(X*X + Y*Y) ≤ (A+B+L)*(A+B+L) := by
  dsimp only
  have h := quadratures m
  dsimp only at h
  have sq := square (sum plus m - sum minus m)
  simp only [Int.sub_mul, Int.mul_sub, Int.mul_comm] at sq
  have a : 0 ≤ sum plus m + sum minus m := by
    clear h sq
    induction m with
    | nil => simp [sum]
    | cons r m ih =>
      have ab := Int.add_nonneg (square r.a) (square r.b)
      have cd := Int.add_nonneg (square r.c) (square r.d)
      simp only [sum, List.map_cons, List.sum_cons, plus, minus] at ih ⊢
      omega
  apply Int.le_trans _ (Int.mul_self_le_mul_self a (Int.le_add_of_nonneg_right hL))
  simp only [Int.mul_add, Int.add_mul, Int.mul_comm] at h ⊢
  omega

end Clock

section Current

/-- Arithmetic for the two mirror final states only. Energies are
    multiplied by four, outgoing velocities by 4/√3, momenta by 6/π.
    The mass parameter M here already includes the energy rescaling.
    No statement about the underlying transition amplitude. -/
theorem mirrorCurrent (M : Int) :
    14 + (M+2) = 7 + 8 + (M+1) ∧
    (3 : Int) + (-3) = 2 + (-2) ∧
    (3 : Int) + (-3) = (-2) + 2 ∧
    7*3 + 8*(-4) + (M+1)*0 = -11 ∧
    7*(-3) + 8*4 + (M+1)*0 = 11 := by
  omega

end Current

section Contacts

/-- A static switch on a physical link marks both carrier types in the
    same way. The right daughter stays at z during this step. -/
theorem pairHop (x y z s : Bool) (edge : s = (x ^^ y)) :
    ((x ^^ z) ^^ s) = (y ^^ z) := by
  subst s
  cases x <;> cases y <;> cases z <;> rfl

/-- Single-particle potential is the site potential p XOR the species
    offset. A split does not toggle the travelling bit exactly when
    its two endpoint potentials agree. c is a controller increment. -/
theorem localSplit (p i j k c : Bool) :
    ((p ^^ i) = ((p ^^ j) ^^ (p ^^ k) ^^ c)) ↔
      p = (i ^^ j ^^ k ^^ c) := by
  decide +revert

/-- The controller at r contributes the same potential as one particle
    there when excited and no potential in its ground state. -/
inductive Config (V : Type) where
  | single (x r : V) (excited : Bool)
  | pair (x y r : V) (excited : Bool)

open Config
variable {V : Type}

def potential (p : V → Bool) : Config V → Bool
  | single x r e => p x ^^ (e && p r)
  | pair x y r e => p x ^^ p y ^^ (e && p r)

/-- Hops of any particle use the same contact marks. Controller hops
    are marked only when excited. Splits and fusions are co-located.
    Keeping the controller unchanged is allowed only at zero potential. -/
inductive Step (p : V → Bool) : Config V → Config V → Bool → Prop
  | wait (q) : Step p q q false
  | hop (x y r e) : Step p (single x r e) (single y r e) (p x ^^ p y)
  | left (x y z r e) : Step p (pair x z r e) (pair y z r e) (p x ^^ p y)
  | right (x y z r e) : Step p (pair z x r e) (pair z y r e) (p x ^^ p y)
  | headSingle (x r s e) : Step p (single x r e) (single x s e) (e && (p r ^^ p s))
  | headPair (x y r s e) : Step p (pair x y r e) (pair x y s e) (e && (p r ^^ p s))
  | split (r e f) (law : e ≠ f ∨ p r = false) :
      Step p (single r r e) (pair r r r f) false
  | fuse (r e f) (law : e ≠ f ∨ p r = false) :
      Step p (pair r r r f) (single r r e) false

theorem atJunction (e f q : Bool) :
    ((q ^^ (e && q)) = (q ^^ q ^^ (f && q))) ↔ (e ≠ f ∨ q = false) := by
  decide +revert

private theorem headHop (b e r s : Bool) :
    (b ^^ (e && r) ^^ (e && (r ^^ s))) = (b ^^ (e && s)) := by
  decide +revert

theorem markLaw {p : V → Bool} {u v : Config V} {b : Bool}
    (h : Step p u v b) :
    (potential p u ^^ b) = potential p v := by
  cases h with
  | wait => rw [Bool.xor_false]
  | hop => exact pairHop _ _ _ _ rfl
  | left x y z r e =>
    simp only [potential]
    rw [Bool.xor_assoc (p x) (p z), Bool.xor_assoc (p y) (p z)]
    exact pairHop _ _ _ _ rfl
  | right x y z r e =>
    simp only [potential, Bool.xor_assoc]
    rw [← Bool.xor_assoc (p x), pairHop _ _ _ _ rfl]
  | headSingle | headPair => exact headHop _ _ _ _
  | split r e f h =>
    rw [Bool.xor_false]
    exact (atJunction _ _ _).mpr h
  | fuse r e f h =>
    rw [Bool.xor_false]
    exact ((atJunction _ _ _).mpr h).symm

/-- Accumulated XOR on a route starting with blank memory. -/
inductive Route (p : V → Bool) (u : Config V) : Config V → Bool → Prop
  | start : Route p u u false
  | step {x y s b} : Route p u x s → Step p x y b →
      Route p u y (s ^^ b)

theorem endpoint {p : V → Bool} {u v : Config V} {b : Bool}
    (h : Route p u v b) :
    b = (potential p u ^^ potential p v) := by
  induction h with
  | start => rw [Bool.xor_self]
  | step _ edge ih =>
    rw [ih, Bool.xor_assoc, markLaw edge]

/-- Two reversible neutral vertices. The short route crosses as one
    particle, the long route splits, crosses twice and fuses. With
    local split marks x,y their records agree exactly if x XOR y = s.
    This is independent of the incoming memory b. -/
theorem twoRoutes (b s x y : Bool) :
    (b ^^ s = (b ^^ x ^^ s ^^ s ^^ y)) ↔ s = (x ^^ y) := by
  decide +revert

theorem oddLink (b : Bool) :
    (b ^^ true) ≠ (b ^^ false ^^ true ^^ true ^^ false) := by
  cases b <;> decide

end Contacts

#print axioms splitResidual
#print axioms twoFlips
#print axioms threeFlips
#print axioms hiddenCount
#print axioms calibrated
#print axioms commonOffset
#print axioms calibrationError
#print axioms sharp
#print axioms shiftedGap
#print axioms quadratures
#print axioms visibility
#print axioms mirrorCurrent
#print axioms pairHop
#print axioms localSplit
#print axioms atJunction
#print axioms markLaw
#print axioms endpoint
#print axioms twoRoutes
#print axioms oddLink
end ObserverGravity.Junction
