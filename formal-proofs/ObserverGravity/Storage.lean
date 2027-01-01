import Std

/-! T87–90. Integer certificates after clearing common denominators.
Analytic hypotheses, operator inequalities and physical identifications are external. -/
namespace ObserverGravity.Storage

theorem channelCancel (a b c r s : Int) :
    (a*r*r)*(b*s*s)*(c*c) = a*b*(c*r*s)*(c*r*s) := by
  simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

theorem imaginary (a b c d : Int) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) : 0 < (-a)*(-d) + (-b)*(-c) := by
  simp only [Int.neg_mul_neg]
  exact Int.add_pos (Int.mul_pos ha hd) (Int.mul_pos hb hc)

theorem bothNull (x y u v : Int) (h : x*x+y*y+u*u+v*v=0) :
    x=0 ∧ y=0 ∧ u=0 ∧ v=0 := by
  have sq (z : Int) : 0 ≤ z*z := by
    by_cases h0 : 0 ≤ z
    · exact Int.mul_nonneg h0 h0
    have pos : 0 ≤ -z := by omega
    simpa only [Int.neg_mul_neg] using Int.mul_nonneg pos pos
  have zero (z : Int) (hz : z*z=0) : z=0 := (Int.mul_eq_zero.mp hz).elim id id
  have hx := sq x
  have hy := sq y
  have hu := sq u
  have hv := sq v
  exact ⟨zero x (by omega), zero y (by omega), zero u (by omega), zero v (by omega)⟩

theorem signSum (a b : Int) :
    (a+b)*(a+b)+(a-b)*(a-b)=2*(a*a+b*b) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  omega

theorem signContrast (a b : Int) :
    (a+b)*(a+b)-(a-b)*(a-b)=4*(a*b) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_comm b a]
  omega

def sine (i : Nat) : Int :=
  match i%6 with
  | 1 | 2 => 1
  | 4 | 5 => -1
  | _ => 0

theorem dark : sine 0 = 0 ∧ sine 3 = 0 ∧ sine 1 ≠ 0 ∧
    ∀ i : Fin 6, sine (i.val+5)+sine (i.val+1)=sine i.val := by decide

theorem recoverCounter (j r k : Int) (charge : j+r=2) (hk : 0 ≤ k) (hi : k ≤ 2) :
    r+j-k=2-k ∧ 0 ≤ r+j-k ∧ r+j-k ≤ 2 := by omega

theorem commonRecoil (a b r s k : Int) (ha : a+r=2) (hb : b+s=2) :
    r+a-k=s+b-k := by omega

theorem pathBound (N x steps : Nat) (fits : x+2*steps ≤ N) : steps ≤ N/2 := by
  omega

theorem clockBlind (pair shift lo hi : Int) :
    (pair+shift+hi)-(pair+shift+lo)=hi-lo := by omega

/-- x/d is the field. H and defect are scaled by d². -/
theorem fluxIdentity (k x d H defect : Int)
    (stationary : H=k*x*(d-x)+defect) :
    k*(d-x)*(d-x)+H - k*(d-x)*d=defect := by
  rw [stationary]
  simp only [Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem strictSource (g h a b : Int) (g0 : 0 < g) (gh : g < h)
    (a0 : 0 < a) (ab : a ≤ b) : g*a < h*b := by
  exact Int.lt_of_lt_of_le (Int.mul_lt_mul_of_pos_right gh a0)
    (Int.mul_le_mul_of_nonneg_left ab (by omega))

theorem matched (g h a b d E flux : Int) (g0 : 0 < g) (gh : g < h)
    (a0 : 0 < a) (ab : a ≤ b)
    (weak : flux-E=d*(g*a)) (strong : flux-E=d*(h*b)) : d=0 := by
  have h1 := strictSource g h a b g0 gh a0 ab
  have h2 : d*(g*a-h*b)=0 := by rw [Int.mul_sub, ← weak, ← strong, Int.sub_self]
  rcases Int.mul_eq_zero.mp h2 with hz | hz <;> omega

theorem reflection (p n : Int) :
    n*n-(n-2*p)*(n-2*p)=4*(p*(n-p)) := by
  simp only [show (4:Int)=2+2 by decide, show (2:Int)=1+1 by decide, Int.add_mul, Int.one_mul]
  simp only [Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add,
    Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem visibleReflection (p n : Int) (lo : 0 < p) (hi : p < n) :
    (n-2*p)*(n-2*p)<n*n := by
  have h := reflection p n
  have hp := Int.mul_pos lo (show 0 < n-p by omega)
  omega

theorem perfectHop (gap J loss lift : Int) (g : 0 < gap) (j : 0 < J)
    (l : 0 ≤ loss) (bound : gap*J*loss ≤ (gap+2*J)*lift)
    (saturates : lift=0) : loss=0 := by
  rw [saturates, Int.mul_zero] at bound
  by_cases z : loss=0
  · exact z
  have := Int.mul_pos (Int.mul_pos g j) (show 0 < loss by omega)
  omega

end ObserverGravity.Storage

#print axioms ObserverGravity.Storage.channelCancel
#print axioms ObserverGravity.Storage.imaginary
#print axioms ObserverGravity.Storage.bothNull
#print axioms ObserverGravity.Storage.signSum
#print axioms ObserverGravity.Storage.signContrast
#print axioms ObserverGravity.Storage.dark
#print axioms ObserverGravity.Storage.recoverCounter
#print axioms ObserverGravity.Storage.commonRecoil
#print axioms ObserverGravity.Storage.pathBound
#print axioms ObserverGravity.Storage.clockBlind
#print axioms ObserverGravity.Storage.fluxIdentity
#print axioms ObserverGravity.Storage.strictSource
#print axioms ObserverGravity.Storage.matched
#print axioms ObserverGravity.Storage.reflection
#print axioms ObserverGravity.Storage.visibleReflection
#print axioms ObserverGravity.Storage.perfectHop
