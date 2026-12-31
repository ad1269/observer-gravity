import Std

/-! T78–82. Integer checks with denominators cleared. The response model,
Gram representation and smooth scattering reduction are hypotheses. -/
namespace ObserverGravity.FilterMotion

/-- Energies in twelfths, velocities in units √11/12 on the output legs. -/
theorem mirror :
    (30 + 18 : Int) = 16 + 17 + 15 ∧
    (16*4 - 17*5 : Int) = -21 ∧ (17*5 - 16*4 : Int) = 21 := by decide

/-- A reference beat common to both shots drops out. -/
theorem subtractReference (u v a b r s : Int) :
    ((v + r) - (u + s)) - ((b + r) - (a + s)) = (v-u) - (b-a) := by omega

def play {X I : Type} (op : I → X → X) (x : X) : List I → X
  | [] => x
  | i::w => play op (op i x) w

/-- Intertwining every allowed step suffices for arbitrary histories. -/
theorem hidden {X Y I O : Type} (op : I → X → X) (op' : I → Y → Y)
    (W : X → Y) (f : X → O) (g : Y → O)
    (step : ∀ i x, W (op i x) = op' i (W x))
    (read : ∀ x, g (W x) = f x) (x : X) (w : List I) :
    g (play op' (W x) w) = f (play op x w) := by
  induction w generalizing x with
  | nil => exact read x
  | cons i w ih =>
    rw [play, play, ← step]
    exact ih _

theorem tagContrast :
    (27+27+9+1 : Int) = 64 ∧ (27+1 : Int) - (9+1) = 18 := by decide

/-- a,b,c are squared scales. The other entries are directed readings. -/
theorem cycle (a b c x y z u v w : Int)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (h : b*x = a*u) (k : c*y = b*v) (l : a*z = c*w) :
    x*y*z = u*v*w := by
  have eq : b*x*(c*y)*(a*z) = a*u*(b*v)*(c*w) := by rw [h,k,l]
  have ht : (a*b*c)*(x*y*z) = (a*b*c)*(u*v*w) := by
    simpa only [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc] using eq
  exact Int.eq_of_mul_eq_mul_left (Int.mul_ne_zero (Int.mul_ne_zero ha hb) hc) ht

/-- Cleared cycle defect for I, diag(2,1,…), diag(4,1,…). -/
theorem obstruction (d : Int) :
    (d+3)*(2*d-1)*(2*d-1) - (d+1)*(d+1)*(4*d-3) =
      3*(d-1)*(d-2) := by
  rw [show (2:Int)=1+1 by decide, show (3:Int)=1+1+1 by decide, show (4:Int)=1+1+1+1 by decide]
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_one,
    Int.one_mul, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
  omega

/-- A second difference detects a nonzero squared deviation given
    a strictly positive lower coefficient from the spectral estimate. -/
theorem flatTest (r s t w b : Int) (hb : 0 < b) (hw : 0 ≤ w)
    (test : b*w ≤ t-2*s+r) (h : r=s) (k : s=t) : w = 0 := by
  apply Classical.byContradiction
  intro bad
  have f := Int.mul_pos hb (show 0 < w by omega)
  omega

/-- Galilean kinetic energy acts as a second momentum coordinate. -/
theorem galilean (m k T : Int) (kinetic : k*k = 2*m*T) :
    (m+T)*(m+T) - k*k - T*T = m*m := by
  rw [kinetic, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm T m,
      Int.mul_assoc 2]
  omega

/-- Applied componentwise after the shell theorem. E and p agree on
    both sides, but the two total rest energies u and v differ. -/
theorem removeDrift (E p a b u v : Int) (defect : u ≠ v)
    (account : a*(E-u)+b*p = a*(E-v)+b*p) : a = 0 := by
  rw [Int.mul_sub, Int.mul_sub] at account
  apply Classical.byContradiction
  intro bad
  exact defect (Int.eq_of_mul_eq_mul_left bad (by omega))

/-- Two inferred components for the scalar dispersion reduction. -/
theorem dispersion (E m k b c : Int)
    (shell : E*E - (b*k)*(b*k) - (c*k)*(c*k) = m*m) :
    E*E = m*m + (b*b+c*c)*(k*k) := by
  simp only [Int.mul_add, Int.add_mul, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc] at *
  omega

/-- T79. Each row compares a shift of gap g and sum s to one origin.
    A common squared dispersion would keep their product constant. -/
theorem balance (S G g s : Int) (common : (S+s)*(G+g)=S*G) :
    g*s = -(S*g + G*s) := by
  rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm s G, Int.mul_comm s g] at common
  omega

/-- The general three-row determinant reduction. The physical third
    entries are products of the first two, as in balance. -/
theorem determinant (S G a b c d e f u v w : Int)
    (one : u = -(S*a + G*b)) (two : v = -(S*c + G*d)) (three : w = -(S*e + G*f)) :
    a*d*w + b*v*e + u*c*f - u*d*e - b*c*w - a*v*f = 0 := by
  rw [one, two, three]
  simp only [Int.mul_neg, Int.neg_mul, Int.mul_add, Int.add_mul, Int.mul_comm,
    Int.mul_left_comm, Int.mul_assoc]
  omega

#print axioms balance
#print axioms determinant
#print axioms mirror
#print axioms subtractReference
#print axioms hidden
#print axioms tagContrast
#print axioms cycle
#print axioms obstruction
#print axioms flatTest
#print axioms galilean
#print axioms removeDrift
#print axioms dispersion
end ObserverGravity.FilterMotion
