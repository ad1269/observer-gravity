import Std

/-!
Vacuum constraint tests at squared momenta 1 and 4. Every coefficient
has been rescaled to an integer. The rotation-invariant ansatz and the
reduction to these particular tests are external inputs.
-/
namespace ObserverGravity.Tensor

/-- A scalar constraint annihilating longitudinal gauge variations. -/
theorem scalar (r u v : Int)
    (one : r+u+v = 0) (four : r+4*(u+v) = 0) :
    r = 0 ∧ v = -u := by omega

/-- Generic potential on a mixed and a longitudinal component. -/
def mixed (m a b x : Int) := m + x*(a+b)
def longitudinal (m n a b g h x : Int) := m+n + x*(a+2*b+2*g+h)

theorem potential (m n a b g h : Int)
    (m1 : mixed m a b 1 = 0) (m4 : mixed m a b 4 = 0)
    (l1 : longitudinal m n a b g h 1 = 0)
    (l4 : longitudinal m n a b g h 4 = 0) :
    m = 0 ∧ n = 0 ∧ b = -a ∧ h = a - 2*g := by
  unfold mixed at *
  unfold longitudinal at *
  omega

/-- The constraints leave the spatial wave coefficient and a trace
improvement free, including zero wave stiffness. -/
theorem allStiffness (a d x : Int) :
    mixed 0 a (-a) x = 0 ∧
    longitudinal 0 0 a (-a) (a-d) (-a+2*d) x = 0 := by
  unfold mixed longitudinal
  have hx : a + 2 * -a + 2*(a-d) + (-a+2*d) = 0 := by omega
  simp [hx, Int.add_right_neg]

/-- A nonzero trace mixing error violates scalar propagation. -/
theorem traceTest (rate mix : Int)
    (vacuum : (rate-mix) + (-mix) = 0) : rate = 2*mix := by omega

theorem oneRadiusMissesMass :
    ∃ m n a b g h : Int, mixed m a b 1 = 0 ∧
      longitudinal m n a b g h 1 = 0 ∧ m ≠ 0 :=
  ⟨1,0,-1,0,0,0,by decide⟩

#print axioms scalar
#print axioms potential
#print axioms allStiffness
#print axioms traceTest
#print axioms oneRadiusMissesMass
end ObserverGravity.Tensor
