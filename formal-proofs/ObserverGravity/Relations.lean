import Std

/-! T91–94. Exact integer certificates. Use a common scale in each homogeneous
identity. Analytic, spectral and statistical hypotheses are external. -/
namespace ObserverGravity.Relations

/-- The alternating sum of four equal squared lengths eliminates both
one-body terms, leaving the cross term in the constant-gap test. -/
theorem rectangular (row₁ row₂ col₁ col₂ x y z w gap : Int)
    (a : row₁+col₁+2*x=gap) (b : row₁+col₂+2*y=gap)
    (c : row₂+col₁+2*z=gap) (d : row₂+col₂+2*w=gap) :
    x-y-z+w=0 := by omega

/-- Imaginary part of (b+ix)(b+iy)(b+iz) vanishes on a closed triangle. -/
theorem tangentClosure (b x y z : Int)
    (closed : (b*b-x*y)*z+(b*y+x*b)*b=0) :
    (x+y+z)*(b*b)=x*y*z := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at *
  omega

theorem gainUnique (s t p q : Int) (hs : s ≠ 0)
    (a : s*p=t) (b : s*q=t) : p=q := by
  exact Int.eq_of_mul_eq_mul_left hs (a.trans b.symm)

/-- The sign readout, for either real quadrature of the two amplitudes. -/
theorem ports (x y : Int) :
    (x+y)*(x+y)+(x-y)*(x-y)=2*(x*x+y*y) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  omega

theorem complementary (h k d : Int) : h+(d-h)=k+(d-k) := by omega

theorem recoil (q q' initial : Int) (a : 0 ≤ q) (b : q ≤ 1)
    (c : 0 ≤ q') (d : q' ≤ 1) (ready : initial=1) :
    let r := initial+q-q'
    0 ≤ r ∧ r ≤ 2 ∧ q'+r=q+initial ∧ (r=initial ↔ q'=q) := by
  dsimp
  omega

theorem reverse (x y u v : Int) :
    (x*v-y*u) = -(u*y-v*x) := by
  simp only [Int.mul_comm v x, Int.mul_comm u y]
  omega

theorem phaseCost (sum re im : Int) (h : re+im ≤ sum) (i : im > 0) :
    re < sum := by omega

/-- Three directions constrain the symmetric part of a 2 by 2 response. -/
theorem responseMatrix (a b c d gain : Int) (h₁ : a=gain) (h₂ : d=gain)
    (h₃ : a+b+c+d=2*gain) :
    a=d ∧ b= -c := by omega

theorem skewCancels (a b g w : Int) :
    a*(g*a-w*b)+b*(w*a+g*b)=g*(a*a+b*b) := by
  simp only [Int.mul_add, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem transverse (a b g w : Int) :
    a*(w*a+g*b)-b*(g*a-w*b)=w*(a*a+b*b) := by
  simp only [Int.mul_add, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

/-- Identity for three spins, p and q are unnormalized squared overlaps. -/
theorem catLoss (p q : Int) :
    (p+q)*(p+q)*(p+q)-(p*p*p+q*q*q)=3*((p*q)*(p+q)) := by
  simp only [show (3:Int)=1+1+1 by decide, Int.add_mul, Int.mul_add, Int.one_mul]
  simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem equalGround (a b x y : Int) (u : a ≤ x) (v : b ≤ y)
    (mid : x+y=a+b) : x=a ∧ y=b := by omega

/-- The isolated values of the three-spin partition difference operator.
Use 1 for the subset of reversed signs. -/
theorem polarized (a b c : Int) (total : a+b+c=0)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (x y z : Bool)
    (h : (if x then a else 0)+(if y then b else 0)+(if z then c else 0)=0) :
    x=y ∧ y=z := by
  cases x <;> cases y <;> cases z <;> simp at * <;> omega

/-- After clearing denominators, y/n is discarded weight, h is midpoint
excess, w the spectral width, d the squared separation and r hop loss. -/
theorem midpointBound (d r w h y n : Int) (hn : 0 < n) (hd : 0 ≤ d)
    (hW : 0 ≤ w*w+r) (spectral : d*y ≤ 4*w*h*n)
    (transport : r*n ≤ (w*w+r)*y) :
    d*r ≤ 4*w*h*(w*w+r) := by
  have key : d*r*n ≤ 4*w*h*(w*w+r)*n := by
    calc
      d*r*n = d*(r*n) := Int.mul_assoc _ _ _
      _ ≤ d*((w*w+r)*y) := Int.mul_le_mul_of_nonneg_left transport hd
      _ = (w*w+r)*(d*y) := Int.mul_left_comm _ _ _
      _ ≤ (w*w+r)*(4*w*h*n) := Int.mul_le_mul_of_nonneg_left spectral hW
      _ = 4*w*h*(w*w+r)*n := by
        simp only [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
  exact Int.le_of_mul_le_mul_right key hn

theorem aligned (d p q scale w : Int) (hd : 0 < d) (hs : 0 < scale)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (h : d*(scale*(p*q)) ≤ w*0) :
    p=0 ∨ q=0 := by
  rw [Int.mul_zero] at h
  by_cases a : p=0
  · exact Or.inl a
  by_cases b : q=0
  · exact Or.inr b
  have := Int.mul_pos hd (Int.mul_pos hs (Int.mul_pos (show 0 < p by omega)
    (show 0 < q by omega)))
  omega

end ObserverGravity.Relations

#print axioms ObserverGravity.Relations.rectangular
#print axioms ObserverGravity.Relations.tangentClosure
#print axioms ObserverGravity.Relations.gainUnique
#print axioms ObserverGravity.Relations.ports
#print axioms ObserverGravity.Relations.complementary
#print axioms ObserverGravity.Relations.recoil
#print axioms ObserverGravity.Relations.reverse
#print axioms ObserverGravity.Relations.phaseCost
#print axioms ObserverGravity.Relations.responseMatrix
#print axioms ObserverGravity.Relations.skewCancels
#print axioms ObserverGravity.Relations.transverse
#print axioms ObserverGravity.Relations.catLoss
#print axioms ObserverGravity.Relations.equalGround
#print axioms ObserverGravity.Relations.polarized
#print axioms ObserverGravity.Relations.midpointBound
#print axioms ObserverGravity.Relations.aligned
