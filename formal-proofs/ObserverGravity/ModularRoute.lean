import Std

/-!
Three equal factors A, B, C and a spectator. Amplitudes are indexed
by a product basis, including arbitrary entangled inputs. P swaps
A with B and Q swaps B with C. Products act from the right.

The pulse proof starts at the phase-stripped swaps. The Lie bracket
proof checks a cleared polynomial on integer amplitudes, which tests
all columns of the corresponding integer matrices. Taking logs of
states and evaluating the scalar exponential remain analytic steps.
-/
namespace ObserverGravity.ModularRoute

abbrev Amp (D E K : Type) := D → D → D → E → K
variable {D E K : Type}

def P (v : Amp D E K) : Amp D E K := fun a b c e => v b a c e
def Q (v : Amp D E K) : Amp D E K := fun a b c e => v a c b e
def R (v : Amp D E K) := P (Q v)
def back (v : Amp D E K) := Q (P v)

theorem involutions (v : Amp D E K) : P (P v) = v ∧ Q (Q v) = v :=
  ⟨rfl, rfl⟩

theorem cycle (v : Amp D E K) :
    R (R v) = back v ∧ R (back v) = v ∧ back (R v) = v :=
  ⟨rfl, rfl, rfl⟩

/-- The group commutator P Q P⁻¹ Q⁻¹ after removing global phases. -/
def pulse (v : Amp D E K) := P (Q (P (Q v)))

theorem pulseValue (v : Amp D E K) (a b c : D) (e : E) :
    pulse v a b c e = v c a b e := rfl

/-- Act on each A fiber by an arbitrary kernel. Includes all local
linear maps without choosing a concrete representation of scalars. -/
def onA (F : (D → K) → D → K) (v : Amp D E K) : Amp D E K :=
  fun a b c e => F (fun x => v x b c e) a

def onC (F : (D → K) → D → K) (v : Amp D E K) : Amp D E K :=
  fun a b c e => F (fun x => v a b x e) c

theorem route (F : (D → K) → D → K) (v : Amp D E K) :
    pulse (onA F v) = onC F (pulse v) := rfl

/-- Signed group-algebra element T = P Q − Q P. -/
def T (v : Amp D E Int) : Amp D E Int :=
  fun a b c e => R v a b c e - back v a b c e

theorem square (v : Amp D E Int) (a b c : D) (e : E) :
    T (T v) a b c e = R v a b c e + back v a b c e - 2 * v a b c e := by
  simp only [T, R, back, P, Q]
  omega

theorem cubic (v : Amp D E Int) (a b c : D) (e : E) :
    T (T (T v)) a b c e = -3 * T v a b c e := by
  simp only [T, R, back, P, Q]
  omega

/-- Substitute 2 exp(±2π T/(3√3)) = 2I ± T + T² at both angles.
The identities here concern only the cleared polynomials. -/
theorem substitute (v : Amp D E Int) (a b c : D) (e : E) :
    2 * v a b c e + T v a b c e + T (T v) a b c e = 2 * R v a b c e ∧
    2 * v a b c e - T v a b c e + T (T v) a b c e = 2 * pulse v a b c e := by
  simp only [T, R, back, P, Q, pulse]
  omega

#print axioms involutions
#print axioms cycle
#print axioms pulseValue
#print axioms route
#print axioms square
#print axioms cubic
#print axioms substitute
end ObserverGravity.ModularRoute
