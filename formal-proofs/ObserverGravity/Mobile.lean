import Std

/-!
Mobile allocation links in the Z basis. Integer entries after clearing
denominators. The two real components are ready and flipped. A common
identity term in the clock drops out of commutators and flip readout.
Use P = i D and twice the clock so no complex arithmetic is needed.
-/
namespace ObserverGravity.Mobile

abbrev Ket := Int × Int

def ready : Ket := (1, 0)

def shift (b : Int) (x : Ket) : Ket := (b*x.2, -(b*x.1))

/-- Twice the nonscalar part of μ δf X + Δ (fL+fR)/2 |1⟩⟨1|. -/
def rate (μ Δ fL fR : Int) (x : Ket) : Ket :=
  (2*μ*(fR-fL)*x.2, 2*μ*(fR-fL)*x.1 + Δ*(fL+fR)*x.2)

def comm (p q : Ket → Ket) (x : Ket) : Ket :=
  ((p (q x)).1 - (q (p x)).1, (p (q x)).2 - (q (p x)).2)

/-- [2Q[f],2Q[g]] = −4μΔ(fL gR − gL fR) iY, on both columns. -/
theorem loop (μ Δ fL fR gL gR : Int) (x : Ket) :
    comm (rate μ Δ fL fR) (rate μ Δ gL gR) x =
      shift (-(4*μ*Δ*(fL*gR-gL*fR))) x := by
  have twice (a : Int) : 2*a = a+a := by omega
  have four (a : Int) : 4*a = a+a+a+a := by omega
  simp only [comm, rate, shift, Prod.mk.injEq, Int.add_mul, Int.sub_mul,
    Int.mul_add, Int.mul_sub, Int.mul_neg, Int.neg_mul, Int.mul_assoc,
    Int.mul_comm, Int.mul_left_comm, twice, four]
  constructor <;> omega

def allocation (x : Ket) : Ket := (x.2,x.1)

/-- The independently measured displacement calibration on one link. -/
theorem flow (b : Int) :
    comm (shift b) allocation ready = (2*b, 0) := by
  simp [comm, shift, allocation, ready]
  omega

/-- The nested commutator below equals −4 times the physical
allocation response i[i[Q[f],Q[g]],X] on the ready vector. -/
theorem loopFlow (μ Δ fL fR gL gR : Int) :
    comm (comm (rate μ Δ fL fR) (rate μ Δ gL gR)) allocation ready =
      (2 * (-(4*μ*Δ*(fL*gR-gL*fR))), 0) := by
  rw [show comm (rate μ Δ fL fR) (rate μ Δ gL gR) =
    shift (-(4*μ*Δ*(fL*gR-gL*fR))) by funext x; exact loop _ _ _ _ _ _ x]
  exact flow _

/-- Full ready column of i[D,2Q[f]], including the gap response. -/
theorem mixed (b μ Δ fL fR : Int) :
    comm (shift b) (rate μ Δ fL fR) ready =
      (4*b*μ*(fR-fL), b*Δ*(fL+fR)) := by
  have twice (a : Int) : 2*a = a+a := by omega
  have four (a : Int) : 4*a = a+a+a+a := by omega
  simp only [comm, shift, rate, ready, Prod.mk.injEq, Int.mul_one, Int.mul_zero,
    Int.zero_add, Int.add_zero, Int.add_mul, Int.sub_mul, Int.mul_add,
    Int.mul_sub, Int.neg_zero, Int.zero_sub, Int.mul_neg, Int.neg_mul,
    Int.mul_assoc, Int.mul_comm, Int.mul_left_comm, twice, four]
  constructor <;> omega

theorem reverse (b μ Δ : Int) :
    comm (shift b) (rate μ Δ 1 1) ready = (0, 2*b*Δ) := by
  rw [mixed]
  simp [Int.mul_add, Int.add_mul, Int.mul_comm, Int.mul_assoc, Int.mul_left_comm]

/-- Four times spacing times the off-ready mixed residual for v=1.
p,q,r,s are four successive cells. The two outputs r-p and s-q
are 2a times the centered first differences at q and r. -/
def defect (a b μ Δ p q r s : Int) : Int :=
  2*a*(comm (shift b) (rate μ Δ q r) ready).2 -
    (rate μ Δ (r-p) (s-q) ready).2

def lap (x y z : Int) : Int := z - 2*y + x

theorem stencil (a b μ Δ p q r s : Int) :
    defect a b μ Δ p q r s =
      (2*a*b*Δ)*(q+r) - (2*μ)*lap (p+q) (q+r) (r+s) := by
  unfold defect
  rw [mixed, show lap (p+q) (q+r) (r+s) = (s-q)-(r-p) by unfold lap; omega]
  simp only [rate, ready, Int.mul_zero, Int.mul_one, Int.add_zero, Int.mul_assoc]

abbrev sq (x : Int) := x*x

/-- Sum over current and remaining links. Right exterior value is zero.
x is the previous link sum and y the current link sum. -/
def cost (A B x y : Int) : List Int → Int
  | [] => sq (A*y - B*lap x y 0)
  | z :: zs => sq (A*y - B*lap x y z) + cost A B y z zs

def grad (x y : Int) : List Int → Int
  | [] => sq (x-y) + sq y
  | z :: zs => sq (x-y) + grad y z zs

theorem localSquare (A B x y z : Int) :
    sq (A*y - B*lap x y z) + 4*A*B*(x*(x-y)) =
      sq (A*y - (-B)*lap x y z) + 4*A*B*sq (x-y) + 4*A*B*(y*(y-z)) := by
  have twice (a : Int) : 2*a = a+a := by omega
  have four (a : Int) : 4*a = a+a+a+a := by omega
  simp only [sq, lap, Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub,
    Int.mul_neg, Int.neg_mul, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm,
    twice, four]
  omega

/-- Discrete summation by parts, keeping the left endpoint explicitly. -/
theorem squares (A B x y : Int) (zs : List Int) :
    cost A B x y zs + 4*A*B*(x*(x-y)) =
      cost A (-B) x y zs + 4*A*B*grad x y zs := by
  induction zs generalizing x y with
  | nil =>
    have h := localSquare A B x y 0
    rw [Int.sub_zero] at h
    rw [cost, cost, grad, Int.mul_add]
    unfold sq at *
    omega
  | cons z zs ih =>
    have step := localSquare A B x y z
    have tail := ih y z
    rw [cost, cost, grad, Int.mul_add]
    omega

theorem nonneg (A B x y : Int) (zs : List Int) : 0 ≤ cost A B x y zs := by
  have nn (a : Int) : 0 ≤ sq a := by
    rcases Int.le_total 0 a with h | h
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos h h
  induction zs generalizing x y with
  | nil => exact nn _
  | cons z zs ih => exact Int.add_nonneg (nn _) (ih y z)

/-- For profiles with zero exterior link sums, no gap/price rescaling
at fixed positive μΔ can lower the squared residual below this quantity. -/
theorem tradeoff (a b μ Δ y : Int) (zs : List Int) :
    4*(2*a*b*Δ)*(2*μ)*grad 0 y zs ≤ cost (2*a*b*Δ) (2*μ) 0 y zs := by
  have h := squares (2*a*b*Δ) (2*μ) 0 y zs
  rw [Int.zero_mul, Int.mul_zero, Int.add_zero] at h
  have n := nonneg (2*a*b*Δ) (-(2*μ)) 0 y zs
  omega

/-- Convert successive cell values into unnormalized link sums. -/
def sums (r : Int) : List Int → List Int
  | [] => []
  | s :: ss => (r+s) :: sums s ss

/-- Sum of the squared defects from the actual link operators.
Choose the last exterior cell so the exterior link sum vanishes.
In particular, zero end cells give zero exterior cells. -/
def chain (a b μ Δ p q r : Int) : List Int → Int
  | [] => sq (defect a b μ Δ p q r (-r))
  | s :: ss => sq (defect a b μ Δ p q r s) + chain a b μ Δ q r s ss

theorem linkSums (a b μ Δ p q r : Int) (ss : List Int) :
    chain a b μ Δ p q r ss =
      cost (2*a*b*Δ) (2*μ) (p+q) (q+r) (sums r ss) := by
  induction ss generalizing p q r with
  | nil => simp only [chain, stencil, sums, cost, Int.add_right_neg]
  | cons s ss ih => rw [chain, stencil, sums, cost, ih]

/-- The apparatus-only qubit test for any finite nonempty chain.
Inputs q,r,ss are cell values. Both exterior link sums are zero.
The cost uses 4a times each physical residual. -/
theorem chainBound (a b μ Δ q r : Int) (ss : List Int) :
    16*a*b*(μ*Δ)*grad 0 (q+r) (sums r ss) ≤ chain a b μ Δ (-q) q r ss := by
  rw [linkSums, show -q + q = 0 by omega]
  have coeff : 16*a*b*(μ*Δ) = 4*(2*a*b*Δ)*(2*μ) := by
    calc
      _ = (4*2*2)*a*b*(μ*Δ) := by rfl
      _ = _ := by simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  rw [coeff]
  exact tradeoff _ _ _ _ _ _

#print axioms loop
#print axioms flow
#print axioms loopFlow
#print axioms mixed
#print axioms reverse
#print axioms stencil
#print axioms localSquare
#print axioms squares
#print axioms nonneg
#print axioms tradeoff
#print axioms linkSums
#print axioms chainBound
end ObserverGravity.Mobile
