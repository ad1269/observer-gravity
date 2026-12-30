import Std

/-!
One local Kramers pair. Work entrywise over an abstract commutative
scalar system. The equations on the second column are the first-column
part of M J = J conjugate(M), for J = [[0,-1],[1,0]].
The analytic interpretation (inner product, positivity, time reversal
and propagation) is outside this algebraic lemma.
-/
namespace ObserverGravity.Doublet

structure Laws (C : Type) [Add C] [Mul C] [Neg C] [Zero C] (bar : C → C) : Prop where
  invol : ∀ x, bar (bar x) = x
  barNeg : ∀ x, bar (-x) = -bar x
  negNeg : ∀ x : C, -(-x) = x
  mulComm : ∀ x y : C, x * y = y * x
  addComm : ∀ x y : C, x + y = y + x
  negMul : ∀ x y : C, (-x) * y = -(x * y)
  cancel : ∀ x : C, -x + x = 0

variable {C : Type} [Add C] [Mul C] [Neg C] [Zero C] {bar : C → C}

/-- Columns (a,b) and (c,d) have equal norms and zero cross terms. -/
theorem scalarGram (L : Laws C bar) (a b c d : C)
    (first : c = -bar b) (second : d = bar a) :
    bar a * a + bar b * b = bar c * c + bar d * d ∧
    bar a * c + bar b * d = 0 ∧ bar c * a + bar d * b = 0 := by
  subst c d
  rw [L.barNeg, L.invol, L.invol]
  refine ⟨?_, ?_, ?_⟩
  · rw [L.negMul, L.mulComm b, L.negMul, L.negNeg, L.mulComm a, L.addComm]
  · rw [L.mulComm (bar a), L.negMul, L.cancel]
  · rw [L.negMul, L.mulComm a, L.cancel]

/-- The hypotheses have a concrete real-entry model. -/
theorem integerExample (a b : Int) :
    a*a + b*b = (-b)*(-b) + a*a ∧
    a*(-b) + b*a = 0 ∧ (-b)*a + a*b = 0 :=
  scalarGram (bar := id) ⟨fun _ => rfl, fun _ => rfl, Int.neg_neg,
    Int.mul_comm, Int.add_comm, Int.neg_mul, Int.add_left_neg⟩ a b (-b) a rfl rfl

#print axioms scalarGram
#print axioms integerExample
end ObserverGravity.Doublet
