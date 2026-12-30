import Std

/-!
The bare band, in a chosen sector, can be larger than the subspace of
physical states annihilated by the Gauss constraints. Right and left
eigenvalue equations below are hypotheses on real matrix components
in common integer units. No spectral or continuity argument is assumed
checked. Independent tests fix the reaction offsets and tensor symbol.
-/

namespace ObserverGravity.Charge

structure Band (State Label : Type) where
  total : State → State
  ket : Label → State
  bra : Label → State → Int
  q : Label → Int
  transition : Label → Label → State → State
  left : ∀ p v, bra p (total v) = q p * bra p v
  right : ∀ p r, bra r (transition p r (total (ket p))) =
    q p * bra r (transition p r (ket p))

variable {S L : Type}
def Band.edge (b : Band S L) (p r : L) :=
  b.bra r (b.transition p r (b.ket p)) ≠ 0

theorem vertex (b : Band S L) (p r : L) :
    b.bra r (b.total (b.transition p r (b.ket p))) -
      b.bra r (b.transition p r (b.total (b.ket p))) =
    (b.q r - b.q p) * b.bra r (b.transition p r (b.ket p)) := by
  rw [b.left, b.right, Int.sub_mul]

inductive Chain (b : Band S L) : L → L → Prop
  | here (p) : Chain b p p
  | step {p r t} : Chain b p r → b.edge r t → Chain b p t

theorem abelianFlat (b : Band S L)
    (abelian : ∀ p r, ∀ v, b.total (b.transition p r v) = b.transition p r (b.total v))
    {p r} (path : Chain b p r) : b.q r = b.q p := by
  induction path with
  | here => rfl
  | @step y z _ e ih =>
    have h := vertex b y z
    rw [abelian y z (b.ket y), Int.sub_self] at h
    have eq := (Int.mul_eq_zero.mp h.symm).resolve_right e
    exact (Int.sub_eq_zero.mp eq).trans ih

def flatExample : Band Int Int where
  total x := 3*x
  ket _ := 1
  bra _ v := v
  q _ := 3
  transition _ _ v := v
  left _ _ := rfl
  right _ _ := rfl

theorem nonzeroEdge :
    flatExample.edge 1 2 ∧
    (∀ p r, ∀ v, flatExample.total (flatExample.transition p r v) =
      flatExample.transition p r (flatExample.total v)) :=
  ⟨by change (1 : Int) ≠ 0; decide, fun _ _ _ => rfl⟩

/-- Approximate energy matching on a flat band bounds the energy width.
All factors including the requested normalization are folded into x,y. -/
theorem bandwidth (x y q e : Int) (lo : q-x ≤ e) (hi : y-q ≤ e) :
    y-x ≤ 2*e := by omega

/-- q_A(E)=a E + b, q_B(E)=c E + d. Pair conversion at two
energies plus particle production. Clearing common units is exact. -/
theorem reactions (a b c d : Int)
    (pair5 : 10*a + 2*b = 10*c + 2*d) (pair6 : 12*a + 2*b = 12*c + 2*d)
    (produce : 10*a + 2*b = 10*a + 3*b) :
    a = c ∧ b = 0 ∧ d = 0 := by omega

theorem offsetControl :
    ∃ a b c d : Int, 10*a + 2*b = 10*c + 2*d ∧
      12*a + 2*b = 12*c + 2*d ∧ b ≠ 0 :=
  ⟨1, 1, 1, 1, by decide⟩

#print axioms vertex
#print axioms abelianFlat
#print axioms nonzeroEdge
#print axioms bandwidth
#print axioms reactions
#print axioms offsetControl
end ObserverGravity.Charge
