import Std

/-!
Autonomous evolution with a ticking clock.

The joint vectors are X. The input labels S may be an entire vector space.
F is free source plus battery, C the clock Hamiltonian after subtracting its
common endpoint mean, G the total Hamiltonian after that same subtraction.
A separated endpoint is annihilated by the interaction and has a pure
input-independent clock. Only the corresponding matrix element identities
below are needed. In particular C need not annihilate the clock.

No matrix exponential is assumed in the proofs: its commutation with G
and its isometry property suffice. We do not infer locality of the
propagator from locality of the generator.
-/
namespace ObserverGravity.Autonomous

variable {S X K : Type} [Zero X] [Add X] [Sub X] [Zero K] [Add K] [Sub K]

/-- The elementary Hilbert-space identities used below. The scalar K may
be complex. Equalities can be reversed by conjugate symmetry. -/
structure Geometry (X K : Type) [Zero X] [Add X] [Sub X]
    [Zero K] [Add K] [Sub K] where
  ip : X → X → K
  addL : ∀ x y z, ip (x + y) z = ip x z + ip y z
  addR : ∀ x y z, ip x (y + z) = ip x y + ip x z
  subL : ∀ x y z, ip (x - y) z = ip x z - ip y z
  subR : ∀ x y z, ip x (y - z) = ip x y - ip x z
  reverse : ∀ {x y v w}, ip x y = ip v w → ip y x = ip w v
  definite : ∀ x, ip x x = 0 → x = 0
  zeroDiff : ∀ {x y : X}, x - y = 0 → x = y
  cancelX : ∀ {x y z : X}, x + y = x + z → y = z
  cancelL : ∀ {x y z : K}, x + y = x + z → y = z
  cancelR : ∀ {x y z : K}, y + x = z + x → y = z
  zeroAdd : ∀ x : K, 0 + x = x
  addZero : ∀ x : K, x + 0 = x
  subSelf : ∀ x : K, x - x = 0

variable (r : Geometry X K) {F C G U : X → X} {i : S → X} {f : S → S}

/-- Free and clock contributions on an interaction-free endpoint with
a centered clock. These equations do not require a stationary clock. -/
structure Endpoint (G F C : X → X) (j : S → X) : Prop where
  split : ∀ x, G (j x) = F (j x) + C (j x)
  centered : ∀ x y, r.ip (j x) (C (j y)) = 0
  mixedL : ∀ x, r.ip (C (j x)) (F (j x)) = 0
  mixedR : ∀ x, r.ip (F (j x)) (C (j x)) = 0

structure Flight (G F C U : X → X) (i : S → X) : Prop where
  start : Endpoint r G F C i
  finish : Endpoint r G F C (U ∘ i)
  sameSecond : ∀ x, r.ip (C (U (i x))) (C (U (i x))) = r.ip (C (i x)) (C (i x))
  iso : ∀ x y, r.ip (U x) (U y) = r.ip x y
  add : ∀ x y, U (x + y) = U x + U y
  commute : ∀ x, G (U x) = U (G x)

private theorem second (h : Endpoint r G F C i) (x : S) :
    r.ip (G (i x)) (G (i x)) =
    r.ip (F (i x)) (F (i x)) + r.ip (C (i x)) (C (i x)) := by
  rw [h.split, r.addL, r.addR, r.addR, h.mixedL, h.mixedR, r.zeroAdd, r.addZero]

/-- Free energy first moments and all their matrix elements agree. -/
theorem firstMoment (h : Flight r G F C U i) (x y : S) :
    r.ip (U (i x)) (F (U (i y))) = r.ip (i x) (F (i y)) := by
  have a : r.ip (U (i x)) (G (U (i y))) = r.ip (i x) (G (i y)) := by
    rw [h.commute, h.iso]
  have b := h.finish.split y
  have c := h.finish.centered x y
  simp only [Function.comp_apply] at b c
  rwa [b, h.start.split, r.addR, r.addR, c, h.start.centered, r.addZero, r.addZero] at a

/-- The common clock second moment cancels in the conserved total second
moment. For self-adjoint G, its second moment is the squared norm of Gψ. -/
theorem secondMoment (h : Flight r G F C U i) (x : S) :
    r.ip (F (U (i x))) (F (U (i x))) = r.ip (F (i x)) (F (i x)) := by
  have a := second r h.finish x
  simp only [Function.comp_apply] at a
  rw [h.commute, h.iso, second r h.start, h.sameSecond] at a
  exact r.cancelR a.symm

/-- Compressed first moments alone would not prove this. The equality
of second moments rules out a perpendicular component. -/
theorem intertwine (h : Flight r G F C U i)
    (ready : ∀ x, F (i x) = i (f x)) (x : S) :
    F (U (i x)) = U (i (f x)) := by
  have a := firstMoment r h (f x) x
  have b := secondMoment r h x
  rw [ready] at a b
  have c := r.reverse a
  apply r.zeroDiff
  apply r.definite
  rw [r.subL, r.subR, r.subR, b, c, a, h.iso, r.subSelf]

/-- The first clock derivative is transported as well. -/
theorem clockStep (h : Flight r G F C U i)
    (ready : ∀ x, F (i x) = i (f x)) (x : S) :
    C (U (i x)) = U (C (i x)) := by
  have a := h.finish.split x
  simp only [Function.comp_apply] at a
  rw [h.commute, h.start.split, h.add, ready, intertwine r h ready x] at a
  exact r.cancelX a.symm

/-- Third-moment obstruction. Write G=B+V with B=F+C. For product
endpoints and equal clock moments through order three the matrix elements
of B on the first clock derivatives agree by free intertwining. The same
then holds for the interaction V, though V annihilates only the endpoints. -/
theorem derivativeContact (h : Flight r G F C U i)
    (ready : ∀ x, F (i x) = i (f x)) (B V : X → X)
    (split : ∀ z, G z = B z + V z)
    (background : ∀ x y,
       r.ip (C (U (i x))) (B (C (U (i y)))) = r.ip (C (i x)) (B (C (i y))))
    (x y : S) :
    r.ip (C (U (i x))) (V (C (U (i y)))) = r.ip (C (i x)) (V (C (i y))) := by
  have a : r.ip (C (U (i x))) (G (C (U (i y)))) = r.ip (C (i x)) (G (C (i y))) := by
    rw [clockStep r h ready x, clockStep r h ready y, h.commute, h.iso]
  rw [split, split, r.addR, r.addR, background] at a
  exact r.cancelL a

/-- A left eigenfunctional at any other energy must kill the output.
The energy type E can be real and the amplitude type K complex. -/
theorem offLevel {E : Type} (h : Flight r G F C U i)
    (ready : ∀ x, F (i x) = i (f x)) (x : S) (a b : E)
    (smul : E → X → X) (scale : E → K → K) (readout : X → K)
    (sep : ∀ k, scale a k = scale b k → k = 0)
    (eigen : i (f x) = smul a (i x))
    (linearU : ∀ v, U (smul a v) = smul a (U v))
    (linearRead : ∀ v, readout (smul a v) = scale a (readout v))
    (left : ∀ v, readout (F v) = scale b (readout v)) :
    readout (U (i x)) = 0 := by
  apply sep
  rw [← linearRead, ← linearU, ← eigen, ← intertwine r h ready x, left]

/- Fifth-order test for a single tensor contact A⊗Q and one common
endpoint clock c. Use C for the lifted clock throughout and T for its
action on clock space alone. L contains both source and battery. -/
section Fifth

variable {M L : Type} [Mul K]

structure ProductModel (C G : X → X) (T A : M → M) (B Q : L → L)
    (tensor : M → L → X) (m : M → M → K) (p : L → L → K) : Prop where
  factor : ∀ a b x y, r.ip (tensor a x) (tensor b y) = m a b * p x y
  clock : ∀ a x, C (tensor a x) = tensor (T a) x
  total : ∀ a x, G (tensor a x) =
      tensor a (B x) + (tensor (T a) x + tensor (A a) (Q x))
  add : ∀ x y, G (x + y) = G x + G y
  herm : ∀ x y, p x (B y) = p (B x) y
  isoQ : ∀ x y, p (Q x) (Q y) = p x y
  sqQ : ∀ x, Q (Q x) = x

/-- Endpoint lab map Y acts isometrically on the code with pairing g.
Q takes its image to an orthogonal subspace, as when Q flips a battery
at fixed input energy and the same compression vanishes at the output. -/
structure Branch (B Q : L → L) (Y : S → L) (f : S → S)
    (p : L → L → K) (g : S → S → K) : Prop where
  free : ∀ x, B (Y x) = Y (f x)
  metric : ∀ x y, p (Y x) (Y y) = g x y
  orth : ∀ x y, p (Y x) (Q (Y y)) = 0

variable {T A : M → M} {B Q : L → L} {tensor : M → L → X}
    {m : M → M → K} {p : L → L → K} {g : S → S → K} {Y Z : S → L}

private def D (tensor : M → L → X) (Q : L → L) (b a : M) (v : L) :=
  tensor b v + tensor a (Q v)

private theorem expand (k : ProductModel r C G T A B Q tensor m p)
    (e : Branch B Q Y f p g) (b a : M) (x y : S) :
    r.ip (D tensor Q b a (Y x)) (G (D tensor Q b a (Y y))) =
    ((m b b * g x (f y) + (m b (T b) * g x y + m b (A b) * 0)) +
      (m b a * 0 + (m b (T a) * 0 + m b (A a) * g x y))) +
    ((m a b * 0 + (m a (T b) * 0 + m a (A b) * g x y)) +
      (m a a * p (Q (Y x)) (B (Q (Y y))) +
        (m a (T a) * g x y + m a (A a) * 0))) := by
  have rev (u v : S) : p (Q (Y u)) (Y v) = 0 := by
    have l := k.isoQ (Y u) (Q (Y v))
    rwa [k.sqQ, e.orth] at l
  have cross : p (Y x) (B (Q (Y y))) = 0 := by
    rw [k.herm, e.free, e.orth]
  simp only [D, k.add, k.total, r.addL, r.addR, k.factor, k.sqQ,
    e.free, k.isoQ, e.metric, e.orth, rev, cross]

/-- U carries the second residual column D between the two branches.
This follows by applying G to the transported first derivative. -/
private theorem transport (h : Flight r G F C U i)
    (ready : ∀ x, F (i x) = i (f x))
    (k : ProductModel r C G T A B Q tensor m p)
    (s : Branch B Q Y f p g) (t : Branch B Q Z f p g) (c : M)
    (j : ∀ x, i x = tensor c (Y x)) (l : ∀ x, U (i x) = tensor c (Z x)) (x : S) :
    U (D tensor Q (T (T c)) (A (T c)) (Y x)) =
      D tensor Q (T (T c)) (A (T c)) (Z x) := by
  have deriv (y : S) := clockStep r h ready y
  simp only [l] at deriv
  simp only [j, k.clock] at deriv
  have a := h.commute (tensor (T c) (Y x))
  rw [← deriv, k.total, k.total, t.free, s.free, h.add, ← deriv] at a
  exact r.cancelX a.symm

/-- Nonzero clock overlap with the trigger on the first derivative makes
the compression of Q B Q invariant, even if the interaction is off at
the endpoints. The equality of D†GD carries fifth-order data. -/
theorem fifthMoment (h : Flight r G F C U i)
    (ready : ∀ x, F (i x) = i (f x))
    (k : ProductModel r C G T A B Q tensor m p)
    (s : Branch B Q Y f p g) (t : Branch B Q Z f p g) (c : M)
    (j : ∀ x, i x = tensor c (Y x)) (l : ∀ x, U (i x) = tensor c (Z x))
    (live : ∀ u v : K, m (A (T c)) (A (T c)) * u = m (A (T c)) (A (T c)) * v → u = v)
    (x y : S) :
    p (Q (Y x)) (B (Q (Y y))) = p (Q (Z x)) (B (Q (Z y))) := by
  let d := D tensor Q (T (T c)) (A (T c))
  have a : r.ip (d (Y x)) (G (d (Y y))) = r.ip (d (Z x)) (G (d (Z y))) := by
    have tr := transport r h ready k s t c j l
    unfold d
    rw [← tr x, ← tr y, h.commute, h.iso]
  unfold d at a
  rw [expand r k s, expand r k t] at a
  exact live _ _ (r.cancelR (r.cancelL (r.cancelL a)))

#print axioms fifthMoment
end Fifth

#print axioms firstMoment
#print axioms secondMoment
#print axioms intertwine
#print axioms clockStep
#print axioms derivativeContact
#print axioms offLevel

/- Consistency check with a live two-state clock and a nonzero contact.
Use integer coordinates, F=0, C=3X, V=8|1⟩⟨1|. At a return the sign
change U=-I is compatible with every hypothesis. Over the complex numbers
G has energies -1 and 9 so this is the propagator at π. Only the
algebraic endpoint statements are checked below. -/
namespace Example

abbrev Vec := Int × Int
local instance : Zero Vec := ⟨(0,0)⟩
local instance : Add Vec := ⟨fun x y => (x.1+y.1,x.2+y.2)⟩
local instance : Sub Vec := ⟨fun x y => (x.1-y.1,x.2-y.2)⟩

private theorem sq (a : Int) : 0 ≤ a*a := by
  by_cases h : a = 0
  · simp [h]
  by_cases hp : 0 < a
  · exact Int.le_of_lt (Int.mul_pos hp hp)
  have hn : 0 < -a := by omega
  have t := Int.mul_pos hn hn
  rw [Int.neg_mul_neg] at t
  omega

def dot : Geometry Vec Int where
  ip x y := x.1*y.1 + x.2*y.2
  addL := by
    intro x y z
    change (x.1+y.1)*z.1 + (x.2+y.2)*z.2 = _
    simp only [Int.add_mul]
    omega
  addR := by
    intro x y z
    change x.1*(y.1+z.1) + x.2*(y.2+z.2) = _
    simp only [Int.mul_add]
    omega
  subL := by
    intro x y z
    change (x.1-y.1)*z.1 + (x.2-y.2)*z.2 = _
    simp only [Int.sub_mul]
    omega
  subR := by
    intro x y z
    change x.1*(y.1-z.1) + x.2*(y.2-z.2) = _
    simp only [Int.mul_sub]
    omega
  reverse := by
    intro x y v w h
    rw [Int.mul_comm y.1, Int.mul_comm y.2, Int.mul_comm w.1, Int.mul_comm w.2]
    exact h
  definite := by
    rintro ⟨x,y⟩ h
    change x*x + y*y = 0 at h
    have hx := sq x
    have hy := sq y
    have a : x*x = 0 := by omega
    have b : y*y = 0 := by omega
    simp only [Int.mul_eq_zero, or_self] at a b
    exact Prod.ext a b
  zeroDiff := by
    intro x y h
    exact Prod.ext (Int.sub_eq_zero.mp (congrArg Prod.fst h))
      (Int.sub_eq_zero.mp (congrArg Prod.snd h))
  cancelX := by
    intro x y z h
    have a : x.1 + y.1 = x.1 + z.1 := congrArg Prod.fst h
    have b : x.2 + y.2 = x.2 + z.2 := congrArg Prod.snd h
    exact Prod.ext (by omega) (by omega)
  cancelL := by intros; omega
  cancelR := by intros; omega
  zeroAdd := Int.zero_add
  addZero := Int.add_zero
  subSelf := Int.sub_self

def free (_ : Vec) : Vec := 0
def clock (x : Vec) : Vec := (3*x.2,3*x.1)
def contact (x : Vec) : Vec := (0,8*x.2)
def total (x : Vec) : Vec := (3*x.2,3*x.1 + 8*x.2)
def evolve (x : Vec) : Vec := (-x.1,-x.2)
def start (x : Int) : Vec := (x,0)

private theorem endpoint (a : Int → Int) : Endpoint dot total free clock (start ∘ a) := by
  constructor
  · intro x
    change (3*(0:Int),3*a x + 8*0) = (0 + 3*0, 0 + 3*a x)
    simp
  · intro x y
    change a x * (3*0) + 0 * (3*a y) = 0
    simp
  · intro x
    change 3*0*0 + 3*a x*0 = 0
    simp
  · intro x
    change 0*(3*0) + 0*(3*a x) = 0
    simp

theorem ticking :
    Flight dot total free clock evolve start ∧
    (∀ x, free (start x) = start 0) ∧
    (∀ z, total z = clock z + contact z) ∧
    (∀ x y, dot.ip (clock (evolve (start x))) (clock (clock (evolve (start y)))) =
            dot.ip (clock (start x)) (clock (clock (start y)))) ∧
    contact (clock (start 1)) ≠ 0 := by
  refine ⟨?_, fun _ => rfl, ?_, ?_, by decide⟩
  · constructor
    · exact endpoint id
    · have same : evolve ∘ start = start ∘ (fun x => -x) := by
        funext x
        simp [evolve, start]
      rw [same]
      exact endpoint _
    · intro x
      simp [dot, start, clock, evolve, Int.mul_neg, Int.neg_mul_neg]
      rw [Int.neg_mul, Int.neg_neg]
    · intro x y
      simp [dot, evolve, Int.neg_mul_neg]
    · intro x y
      change (-(x.1+y.1),-(x.2+y.2)) = (-x.1 + -y.1, -x.2 + -y.2)
      exact Prod.ext (by dsimp; omega) (by dsimp; omega)
    · intro x
      simp [total, evolve, Int.mul_neg]
      omega
  · intro z
    change (3*z.2,3*z.1 + 8*z.2) = (3*z.2+0,3*z.1 + 8*z.2)
    simp
  · intro x y
    simp [dot, clock, evolve, start]

#print axioms ticking
end Example
end ObserverGravity.Autonomous
