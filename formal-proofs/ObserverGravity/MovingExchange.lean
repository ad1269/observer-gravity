import Std

/-! T95–97. Integers after common scaling. No spectral or limiting arguments.
The three-channel result starts from equality of actual matrix products. -/
namespace ObserverGravity.MovingExchange

theorem returnDistance (d e : Nat) (same : 2*(2*d+1)=2*(2*e+1)) : d=e := by
  omega

theorem turnParity (forward back : Nat) (ends : forward=back+1) :
    forward+back=2*back+1 := by omega

/-- T95 normalized reciprocal intensity is a quadratic in inverse strength. -/
theorem inverseUnique (a b x y : Int) (ha : 0 < a) (hb : 0 < b)
    (hx : 0 < x) (hy : 0 < y) (same : a*x*x+b*x=a*y*y+b*y) : x=y := by
  have h : (a*(x+y)+b)*(x-y)=0 := by
    simp only [Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_assoc,
               Int.mul_comm, Int.mul_left_comm] at *
    omega
  have hp := Int.add_pos (Int.mul_pos ha (Int.add_pos hx hy)) hb
  rcases Int.mul_eq_zero.mp h with hz | hz <;> omega

/-- The two signs have equal quadratic forms for any *real symmetric* effect.
Use unnormalized real and imaginary components. -/
def energy (a b c u v : Int) := a*u*u+2*b*u*v+c*v*v

theorem conjugate (a b c x y u v : Int) :
    energy a b c x y + energy a b c (-u) (-v) =
    energy a b c x y + energy a b c u v := by
  simp only [energy, Int.mul_neg, Int.neg_mul, Int.neg_neg]

theorem crossDifference (p q : Int) :
    p*p-p*q-q*p+q*q=(p-q)*(p-q) := by
  simp only [Int.sub_mul, Int.mul_sub]
  omega

def power : List Int → Int
  | [] => 0
  | x :: xs => x*x + power xs

theorem powerNonneg (xs : List Int) : 0 ≤ power xs := by
  induction xs with
  | nil => exact Int.le_refl _
  | cons x xs ih =>
    have hs : 0 ≤ x*x := by
      by_cases h : 0 ≤ x
      · exact Int.mul_nonneg h h
      have hn : 0 ≤ -x := by omega
      simpa only [Int.neg_mul_neg] using Int.mul_nonneg hn hn
    exact Int.add_nonneg hs ih

/-- Group equal frequencies first. This is the discrete sum step. -/
theorem powerZero (xs : List Int) (zero : power xs=0) :
    ∀ x ∈ xs, x=0 := by
  induction xs with
  | nil => simp
  | cons u xs ih =>
    have h := powerNonneg xs
    have h1 := powerNonneg [u]
    simp only [power] at zero h1
    have hu : u*u=0 := by omega
    have hu0 : u=0 := (Int.mul_eq_zero.mp hu).elim id id
    have hz : power xs=0 := by omega
    intro x hx
    rcases List.mem_cons.mp hx with head | tail
    · exact head.trans hu0
    · exact ih hz x tail

theorem skewTest (weight u v : Int) (hw : weight ≠ 0)
    (zero : weight*(u-v)=0) : u=v := by
  rcases Int.mul_eq_zero.mp zero with h | h <;> omega

theorem mobileGain (f k : Int) (hf : 0 < f) (hk : 0 < k) :
    0 < 2*(4*f*k)*(4*f*k)+12*(4*f*k)+120 := by
  have h := Int.mul_pos (Int.mul_pos (show (0:Int)<4 by decide) hf) hk
  have t := Int.mul_pos (Int.mul_pos (show (0:Int)<2 by decide) h) h
  omega

/-- Propagate the same cross-multiplied scale across an isolated wedge. -/
theorem wedge (j k r s d a : Int) (hj : j ≠ 0)
    (comm : j*s=k*r) (fixed : d*r=a*j) : d*s=a*k := by
  apply Int.eq_of_mul_eq_mul_left hj
  calc
    j*(d*s) = d*(j*s) := Int.mul_left_comm _ _ _
    _ = d*(k*r) := by rw [comm]
    _ = k*(d*r) := Int.mul_left_comm _ _ _
    _ = k*(a*j) := by rw [fixed]
    _ = j*(a*k) := by simp only [Int.mul_comm, Int.mul_left_comm, Int.mul_assoc]

def chain (a b c r s : Int) : Fin 3 → Fin 3 → Int :=
  fun i l =>
    if i=0 then (if l=0 then a else if l=1 then r else 0)
    else if i=1 then (if l=0 then r else if l=1 then b else s)
    else (if l=0 then 0 else if l=1 then s else c)

def mm (A B : Fin 3 → Fin 3 → Int) (i j : Fin 3) : Int :=
  A i 0 * B 0 j + A i 1 * B 1 j + A i 2 * B 2 j

/-- A, B, AB. V has additive diagonal and independent exchange and reaction.
Commutation forces e V = a H, including both vertices. -/
theorem reaction (e j k a b r s : Int) (hj : j ≠ 0) (hk : k ≠ 0)
    (comm :
      mm (chain e e (e+e) j k) (chain a b (a+b) r s) =
      mm (chain a b (a+b) r s) (chain e e (e+e) j k)) :
    b=a ∧ e*r=a*j ∧ e*s=a*k ∧
    ∀ u v, e * chain a b (a+b) r s u v = a * chain e e (e+e) j k u v := by
  have p := congrFun (congrFun comm 0) 1
  have q := congrFun (congrFun comm 1) 2
  have t := congrFun (congrFun comm 0) 2
  change e*r+j*b+0*s = a*j+r*e+0*k at p
  change j*0+e*s+k*(a+b) = r*0+b*k+s*(e+e) at q
  change e*0+j*s+0*(a+b) = a*0+r*k+0*(e+e) at t
  simp only [Int.mul_zero, Int.zero_mul, Int.mul_add, Int.mul_comm, Int.add_zero,
    Int.zero_add] at p q t
  have hb : b=a := by
    apply Int.eq_of_mul_eq_mul_left hj
    omega
  have hs : e*s=a*k := by
    simp only [Int.mul_comm]
    omega
  have hr := wedge k j s r e a hk (by omega) hs
  refine ⟨hb,hr,hs,?_⟩
  intro u v
  have cases3 (x : Fin 3) : x=0 ∨ x=1 ∨ x=2 := by omega
  rcases cases3 u with p | p | p <;> subst u <;>
    rcases cases3 v with q | q | q <;> subst v <;>
    simp [chain,hb,Int.mul_add,hr,hs,Int.mul_comm e a]

/-- T98. With den proportional to 1+γ² and num to γ, a calibrated
upper bound γ ≤ 3/25 suffices for disjoint fast-capture bands. -/
theorem distanceBands (num den : Int) (hd : 0 < den)
    (gain : 25*num ≤ 3*den) :
    28*(den+2*num) < 35*den ∧ 50*den < 66*(den-2*num) := by
  omega

theorem insertClock (r : Nat) :
    (2*r+2)*(2*r+1)=2*((r+1)*(2*r+1)) := by
  rw [← Nat.mul_succ 2 r, Nat.mul_assoc]

#print axioms distanceBands
#print axioms insertClock
#print axioms returnDistance
#print axioms turnParity
#print axioms inverseUnique
#print axioms conjugate
#print axioms crossDifference
#print axioms powerNonneg
#print axioms powerZero
#print axioms skewTest
#print axioms mobileGain
#print axioms wedge
#print axioms reaction
end ObserverGravity.MovingExchange
