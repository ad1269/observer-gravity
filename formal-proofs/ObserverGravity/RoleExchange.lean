import Std

/-! T83–86. Finite algebra independent of the analytic scattering reduction.
For amplitudes or shell energies clear common denominators first. -/
namespace ObserverGravity.RoleExchange

theorem conserve {X : Type} (charge : X → Int) (a b : X) :
    charge (a,b).swap.1 + charge (a,b).swap.2 = charge a + charge b :=
  Int.add_comm _ _

theorem flags (a b : Int) :
    (a+b)*(a+b) + (a-b)*(a-b) = 2*(a*a+b*b) := by
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  omega

/-- Off-diagonal differences in two quadratures, after removing diagonals. -/
theorem polarize (x y u v : Int)
    (plusRe : x+u=0) (plusIm : y+v=0)
    (turnRe : -y+v=0) (turnIm : x-u=0) :
    x=0 ∧ y=0 ∧ u=0 ∧ v=0 := by omega

/-- Independent packet variance subtraction. a,b means, A,B second moments. -/
theorem packet (a b A B : Int) :
    2*(A+B-2*a*b) - (A+A-2*a*a) - (B+B-2*b*b) = 2*((a-b)*(a-b)) := by
  simp only [show (2:Int)=1+1 by decide, Int.add_mul, Int.one_mul]
  simp only [Int.sub_mul, Int.mul_sub, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
  omega

theorem offsets (a b c L R W : Int) (l : L=a+b) (r : R=b+c) (w : W=a+c) :
    L+R-W=2*b := by omega

theorem offsetsError (l r w e : Int) (hl : -e ≤ l ∧ l ≤ e)
    (hr : -e ≤ r ∧ r ≤ e) (hw : -e ≤ w ∧ w ≤ e) :
    -3*e ≤ l+r-w ∧ l+r-w ≤ 3*e := by omega

/-- Rationalization identity for both subtracted propagators. A=h(w), B=h(m). -/
theorem kernel (w m A B p : Int)
    (hw : A*A=w*w+p*p) (hm : B*B=m*m+p*p) :
    (w*B-m*A)*(w*B+m*A) = (w*w-m*m)*(p*p) := by
  calc
    _ = (w*w)*(B*B)-(m*m)*(A*A) := by
      simp only [Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
      omega
    _ = _ := by
      rw [hw, hm]
      simp only [Int.mul_add, Int.add_mul, Int.sub_mul, Int.mul_sub, Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]
      omega

theorem strictKernel (den₁ den₂ c : Int) (order : den₁ < den₂) (pos : 0 < c) :
    c*den₁ < c*den₂ := Int.mul_lt_mul_of_pos_left order pos

/-- Off-diagonal inverse fixes the same scaling at both energies. -/
theorem commonScale (x y u v : Int) (hu : u ≠ 0)
    (h : u*x=v) (k : u*y=v) : x=y :=
  Int.eq_of_mul_eq_mul_left hu (h.trans k.symm)

theorem noConstantRepair (x y a b : Int) (lt : x < y)
    (first : a+x=b) (second : a+y=b) : False := by omega

/-- Second-order elastic response for the secant vertex, denominators cleared. -/
theorem feedback (w m A B p : Int)
    (hw : A*A=w*w+p*p) (hm : B*B=m*m+p*p) :
    ((A+B)*(A+B)-(w+m)*(w+m))*(w-m) =
      2*((w*B-m*A)*(A+B)) := by
  have ha := congrArg (fun z => z*(w+m)) hw
  have hb := congrArg (fun z => z*(w+m)) hm
  rw [show (2:Int)=1+1 by decide, Int.add_mul 1 1, Int.one_mul]
  simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
    Int.mul_comm, Int.mul_left_comm, Int.mul_assoc] at ha hb ⊢
  omega

theorem clockScore (N p q : Int) (lo : q ≤ 2*p) (hi : p ≤ q) :
    max (2*p) q + max 0 q + max (2*N-2*p) (2*N-2*q) = 2*N+q := by omega

theorem hiddenParity (n h a b : Int) (ca : a=1 ∨ a= -1) (cb : b=1 ∨ b= -1) :
    (n+a+(h+b))%2=(n+h)%2 ∧ (n+a+h)%2 ≠ (n+h)%2 := by omega

theorem decode (a b c d e f h : Int)
    (x : (a+b)%2=(d+e)%2) (y : (a+c)%2=(d+f)%2)
    (z : (a+b+c+h)%2=(d+e+f+h)%2) :
    a%2=d%2 ∧ b%2=e%2 ∧ c%2=f%2 := by omega

/-- Congruent total shifts for two routes with identical occupations. -/
theorem winding (k r s t : Nat) (uses : r ≤ k) (hs : s ≤ r) (ht : t ≤ r)
    (balance : s%k=t%k) : s=t ∨ (r=k ∧ ((s=0 ∧ t=k) ∨ (s=k ∧ t=0))) := by
  by_cases sl : s<k
  · rw [Nat.mod_eq_of_lt sl] at balance
    by_cases tl : t<k
    · rw [Nat.mod_eq_of_lt tl] at balance
      omega
    · rw [show t=k by omega, Nat.mod_self] at balance
      omega
  · rw [show s=k by omega, Nat.mod_self] at balance
    by_cases tl : t<k
    · rw [Nat.mod_eq_of_lt tl] at balance
      omega
    · omega
#print axioms conserve
#print axioms flags
#print axioms polarize
#print axioms packet
#print axioms offsets
#print axioms offsetsError
#print axioms kernel
#print axioms strictKernel
#print axioms commonScale
#print axioms noConstantRepair
#print axioms feedback
#print axioms clockScore
#print axioms hiddenParity
#print axioms decode
#print axioms winding
/-- Finite positive quadrature analogue of the diagonal obstruction.
The values at a node are weighted and expressed with a common scale. -/
theorem summedGap {T : Type} (nodes : List T) (f g : T → Int)
    (strict : ∀ i, f i < g i) :
    (nodes.map f).sum + (nodes.length : Int) ≤ (nodes.map g).sum := by
  induction nodes with
  | nil => simp
  | cons i tail ih =>
    have := strict i
    simp only [List.map_cons, List.sum_cons, List.length_cons, Int.natCast_add,
      Int.natCast_one]
    omega

/-- A fixed diagonal counterterm fails already on any nonempty finite grid. -/
theorem twoEnergies {T : Type} (i : T) (nodes : List T) (f g : T → Int)
    (strict : ∀ j, f j < g j) (a b : Int)
    (eq : a+((i::nodes).map f).sum=b) :
    a+((i::nodes).map g).sum ≠ b := by
  have le := summedGap (i::nodes) f g strict
  rw [List.length_cons, Int.natCast_add, Int.natCast_one] at le
  omega

/-- Zero-cost paths in the reaction graph and one unit per comparison. -/
inductive Steps {T : Type} (R F : T → T → Prop) : T → T → Nat → Prop
  | start (a) : Steps R F a a 0
  | free {a b c k} : Steps R F a b k → R b c → Steps R F a c k
  | test {a b c k} : Steps R F a b k → F b c → Steps R F a c (k+1)

theorem along {T : Type} {R F : T → T → Prop} {a b : T} {k : Nat}
    (d : T → T → Nat) (e : Nat) (zero : ∀ x, d x x = 0)
    (tri : ∀ x y z, d x z ≤ d x y + d y z)
    (same : ∀ x y, R x y → d x y = 0) (test : ∀ x y, F x y → d x y ≤ e)
    (path : Steps R F a b k) : d a b ≤ k*e := by
  induction path with
  | start => simp [zero]
  | @free y z n _ edge ih =>
    have := tri a y z
    rw [same _ _ edge] at this
    omega
  | @test y z n _ edge ih =>
    have ht := tri a y z
    have he := test _ _ edge
    rw [Nat.succ_mul]
    omega

#print axioms summedGap
#print axioms twoEnergies
#print axioms along
end ObserverGravity.RoleExchange
