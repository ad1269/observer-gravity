import ObserverGravity.SurfaceReader

/-!
Finite boundary calculations for the scalar response. Integer values
after consistent clearing of denominators. Each internal edge and each
boundary spring is listed once, with its coefficient absorbing the
stiffness. For site and pair energies, the list records w x_i x_j.
No continuum limit, minimizer existence or spectral calculus is proved.
-/

namespace ObserverGravity.BoundaryLoad

variable {V : Type}

abbrev Links (V : Type) := List (V × V × Int)
abbrev Rim (V : Type) := List (V × Int)

def inner (E : Links V) (x y : V → Int) : Int :=
  (E.map fun (i,j,w) => w * (x i - x j) * (y i - y j)).sum

def outer (B : Rim V) (u v : Int) (x y : V → Int) : Int :=
  (B.map fun (i,w) => w * (x i - u) * (y i - v)).sum

def flux (B : Rim V) (u : Int) (x : V → Int) : Int :=
  (B.map fun (i,w) => w * (u - x i)).sum

def field (E : Links V) (B : Rim V) (u : Int) (x : V → Int) : Int :=
  inner E x x + outer B u u x x

def first (E : Links V) (B : Rim V) (u : Int) (x t : V → Int) : Int :=
  2 * (inner E x t + outer B u 0 x t)

theorem innerSymm (E : Links V) (x y : V → Int) :
    inner E x y = inner E y x := by
  unfold inner
  simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]

theorem rimSplit (B : Rim V) (u v : Int) (x y : V → Int) :
    outer B u v x y = outer B u 0 x y + v * flux B u x := by
  unfold outer flux
  induction B with
  | nil => simp
  | cons b bs ih =>
    rcases b with ⟨i,w⟩
    simp only [List.map_cons, List.sum_cons, Int.mul_add]
    rw [ih]
    simp only [Int.sub_zero, Int.mul_sub, Int.sub_mul, Int.mul_assoc,
      Int.mul_left_comm, Int.mul_comm]
    omega

theorem rimSymm (B : Rim V) (u v : Int) (x y : V → Int) :
    outer B u v x y = outer B v u y x := by
  unfold outer
  simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]

/-- Off-shell identity. The force in the scaling direction accounts for
    the energy not included in the boundary term. -/
theorem radial (E : Links V) (B : Rim V) (u : Int) (x : V → Int) :
    first E B u x x = 2 * (field E B u x - u * flux B u x) := by
  unfold first field
  rw [rimSplit B u u]
  omega

/-- General weak stationary equation. No homogeneity premise.
    H and D are the matter energy and its first variation at x. -/
theorem defect {E : Links V} {B : Rim V} {u H : Int} {x : V → Int}
    {D : (V → Int) → Int} (stat : ∀ t, first E B u x t + D t = 0) :
    2 * (field E B u x + H - u * flux B u x) = 2 * H - D x := by
  have s := stat x
  rw [radial] at s
  omega

theorem chargedIff {E : Links V} {B : Rim V} {u H : Int} {x : V → Int}
    {D : (V → Int) → Int} (stat : ∀ t, first E B u x t + D t = 0) :
    field E B u x + H = u * flux B u x ↔ D x = 2 * H := by
  have h := defect (H := H) stat
  omega

def matter (M : Links V) (x : V → Int) : Int :=
  (M.map fun (i,j,w) => w * (x i * x j)).sum

def change (M : Links V) (x t : V → Int) : Int :=
  (M.map fun (i,j,w) => w * (x i * t j + t i * x j)).sum

theorem euler (M : Links V) (x : V → Int) :
    change M x x = 2 * matter M x := by
  unfold change matter
  induction M with
  | nil => simp
  | cons m ms ih =>
    rcases m with ⟨i,j,w⟩
    simp only [List.map_cons, List.sum_cons]
    rw [ih]
    simp only [Int.mul_add]
    omega

theorem changeSymm (M : Links V) (x t : V → Int) :
    change M x t = change M t x := by
  simp only [change, Int.add_comm]

def Balanced (E : Links V) (B : Rim V) (u : Int) (M : Links V) (x : V → Int) :=
  ∀ t, first E B u x t + change M x t = 0

theorem charged {E M : Links V} {B : Rim V} {u : Int} {x : V → Int}
    (hx : Balanced E B u M x) :
    field E B u x + matter M x = u * flux B u x := by
  exact (chargedIff hx).mpr (euler M x)

/-- Changing a pair coefficient gives a mixed product of the two
    stationary profiles. There is no infinitesimal step in this law. -/
theorem reciprocity {E M N : Links V} {B : Rim V} {u : Int} {x y : V → Int}
    (hx : Balanced E B u M x) (hy : Balanced E B u N y) :
    2 * (u * (flux B u y - flux B u x)) = change N x y - change M x y := by
  have s := hx y
  have t := hy x
  unfold first at s t
  rw [innerSymm E y x, changeSymm N y x] at t
  have r := rimSymm B u u x y
  rw [rimSplit B u u x y, rimSplit B u u y x] at r
  rw [Int.mul_sub]
  omega

/-- Exact recalibration law when the only change adds one local level. -/
theorem singleSite {E M : Links V} {B : Rim V} {u w : Int} {i : V} {x y : V → Int}
    (hx : Balanced E B u M x) (hy : Balanced E B u ((i,i,w)::M) y) :
    u * (flux B u y - flux B u x) = w * (x i * y i) := by
  have h := reciprocity hx hy
  simp only [change, List.map_cons, List.sum_cons, Int.mul_comm (y i) (x i),
    Int.mul_add] at h
  omega

/-- A level label can be covered by a chain of calibrated, reversible
    comparisons. No completeness assumption on pairs of levels. -/
inductive Covered (link : V → V → Prop) (anchor : V) : V → Prop
  | start : Covered link anchor anchor
  | next {i j : V} : Covered link anchor i → (link i j ∨ link j i) →
      Covered link anchor j

/-- The offset is genuinely undetermined until a zero level is fixed. -/
theorem gapTransport {link : V → V → Prop} {u ψ : Int} {a i : V}
    {bare localLevel : V → Int}
    (cal : ∀ b c, link b c →
      (u*u) * (localLevel c - localLevel b) = (ψ*ψ) * (bare c - bare b))
    (chain : Covered link a i) :
    (u*u) * (localLevel i - localLevel a) = (ψ*ψ) * (bare i - bare a) := by
  induction chain with
  | start => simp
  | @next i j _ direction ih =>
    rcases direction with ij | ji
    · have step := cal i j ij
      simp only [Int.mul_sub] at ih step ⊢
      omega
    · have step := cal j i ji
      simp only [Int.mul_sub] at ih step ⊢
      omega

theorem calibrated {link : V → V → Prop} {u ψ : Int} {a : V}
    {bare localLevel : V → Int}
    (cal : ∀ b c, link b c →
      (u*u) * (localLevel c - localLevel b) = (ψ*ψ) * (bare c - bare b))
    (chain : ∀ i, Covered link a i) (ha : bare a = 0) (hb : localLevel a = 0) :
    ∀ i, (u*u) * localLevel i = (ψ*ψ) * bare i := by
  intro i
  simpa only [ha, hb, Int.sub_zero] using gapTransport cal (chain i)

section Trap
open SurfaceReader

/-- Discrete ground-state transform, avoiding division. -/
theorem edgeTransform (E : List (V × V)) (ψ z : V → Int) :
    (E.map (weighted ψ z)).sum =
    dot E (grad (physical ψ z)) (grad (physical ψ z)) -
    dot E (grad ψ) (grad (probe ψ z)) := by
  induction E with
  | nil => simp [dot]
  | cons e es ih =>
    simp only [List.map_cons, List.sum_cons, dot] at ih ⊢
    rw [bondSquare, ih]
    omega

/-- Weak (J Δ + W) ψ = -r. The loaded quadratic form on x = ψ z
    equals the weighted edge energy minus the explicit response term. -/
theorem trapTransform {X : List V} {E : List (V × V)} {J : Int}
    {ψ W r : V → Int} (z : V → Int)
    (balance : ∀ t, J * dot E (grad ψ) (grad t) +
      dot X (fun i => W i * ψ i) t = -dot X r t) :
    let x := physical ψ z
    J * dot E (grad x) (grad x) + dot X (fun i => W i * x i) x =
    J * (E.map (weighted ψ z)).sum - dot X r (probe ψ z) := by
  intro x
  have h := balance (probe ψ z)
  have eq : dot X (fun i => W i * x i) x =
      dot X (fun i => W i * ψ i) (probe ψ z) := by
    simp only [x, physical, probe, dot, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  rw [eq, edgeTransform, Int.mul_sub]
  unfold x
  omega

end Trap

/-- Two stationary states of a quadratic potential and canonical kinetic
    energy. T, V and P denote expectations of kinetic and potential energy
    and of the potential's derivative in the boundary parameter u.
    The quantum virial and derivative identities are analytic inputs. -/
theorem virialShift {T₁ T₂ V₁ V₂ P₁ P₂ u : Int}
    (v₁ : 2 * V₁ - u * P₁ = 2 * T₁)
    (v₂ : 2 * V₂ - u * P₂ = 2 * T₂) :
    u * (P₂ - P₁) = 2 * ((T₂ + V₂) - (T₁ + V₁)) - 4 * (T₂ - T₁) := by
  rw [Int.mul_sub]
  omega

private theorem squareNN (x : Int) : 0 ≤ x*x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

private theorem compareSquares {x y : Int} (y0 : 0 ≤ y) (h : x*x ≤ y*y) :
    x ≤ y := by
  by_cases xy : x ≤ y
  · exact xy
  · have k := Int.mul_pos (a := x-y) (b := x+y) (by omega) (by omega)
    rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm y x] at k
    omega

private theorem optimize (D Y : Int) : 8*(D*(Y-2*D)) ≤ Y*Y := by
  have h := squareNN (Y-4*D)
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub] at h
  have lin (x : Int) : 4*x = (x+x)+(x+x) := by omega
  have lin' (x : Int) : 2*x = x+x := by omega
  simp only [lin, lin', Int.mul_add, Int.add_mul, Int.mul_sub, Int.mul_comm] at h ⊢
  omega

/-- Local bound in rational units. Write K/Q = m κ and choose any
    nonnegative R/q with m κ (R/q)² ≤ 2z. The inputs are the sign
    of D := C - z A from the local virial identity and the cleared
    Cauchy inequality after eliminating the local energy. -/
theorem localDecay {A C S z K Q R q : Int}
    (a0 : 0 ≤ A) (s0 : 0 ≤ S) (z0 : 0 < z)
    (k0 : 0 < K) (Q0 : 0 < Q) (_r0 : 0 ≤ R) (q0 : 0 < q)
    (virial : z*A ≤ C)
    (cauchy : Q*(C*C) ≤ 4*K*z*(C-z*A)*(S-z*A-2*(C-z*A)))
    (rate : K*(R*R) ≤ 2*z*Q*(q*q)) :
    (q*z+R)*A ≤ q*S := by
  let D := C-z*A
  let Y := S-z*A
  have D0 : 0 ≤ D := Int.sub_nonneg_of_le virial
  have kpos := Int.mul_pos k0 z0
  have c0 := Int.mul_nonneg (Int.le_of_lt z0) a0
  have Y0 : 0 ≤ Y := by
    by_cases hy : 0 ≤ Y
    · exact hy
    · have neg : Y-2*D ≤ 0 := by omega
      have zle : 0 ≤ 4*K*z*D :=
        Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg (by decide) (by omega))
          (by omega)) D0
      have right := Int.mul_nonpos_of_nonneg_of_nonpos zle neg
      have cle : Q*(C*C) ≤ Q*0 := by
        rw [Int.mul_zero]
        exact Int.le_trans cauchy right
      have h := Int.le_of_mul_le_mul_left cle Q0
      have n := compareSquares (x := C) (y := 0) (by decide) (by omega)
      unfold Y at hy
      omega
  have mid : 2*z*Q*(A*A) ≤ K*(Y*Y) := by
    apply Int.le_of_mul_le_mul_left _ z0
    have l := Int.mul_le_mul_of_nonneg_left
      (Int.mul_self_le_mul_self c0 virial) (Int.le_of_lt Q0)
    have l' := Int.mul_le_mul_of_nonneg_left (Int.le_trans l cauchy)
      (show (0:Int) ≤ 2 by decide)
    have r' := Int.mul_le_mul_of_nonneg_left (optimize D Y) (Int.le_of_lt kpos)
    have h : 2*(4:Int) = 8 := by decide
    rw [← h] at r'
    unfold D at r'
    simpa only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] using
      (show 2*(Q*(z*A*(z*A))) ≤ K*z*(Y*Y) from
        Int.le_trans l' (by
          simpa only [Y, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] using r'))
  have comparison : R*A ≤ q*Y := by
    apply compareSquares (Int.mul_nonneg (Int.le_of_lt q0) Y0)
    apply Int.le_of_mul_le_mul_left _ k0
    have l := Int.mul_le_mul_of_nonneg_right rate (squareNN A)
    have r := Int.mul_le_mul_of_nonneg_right mid (squareNN q)
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at l r ⊢
    exact Int.le_trans l r
  unfold Y at comparison
  rw [Int.mul_sub] at comparison
  rw [Int.add_mul, Int.mul_assoc]
  omega

section Moments

/-- Finite spectral measure. Each entry records (gap, weight). -/
abbrev Lines := List (Int × Int)
def Positive (s : Lines) := ∀ p ∈ s, 0 ≤ p.1 ∧ 0 ≤ p.2

def m₁ (s : Lines) := (s.map fun (d,w) => w*d).sum
def m₂ (s : Lines) := (s.map fun (d,w) => w*d*d).sum
def m₃ (s : Lines) := (s.map fun (d,w) => w*d*d*d).sum

theorem momentSign {s : Lines} (hs : Positive s) :
    0 ≤ m₁ s ∧ (m₁ s = 0 → m₂ s = 0) := by
  induction s with
  | nil => simp [m₁,m₂]
  | cons p s ih =>
    rcases p with ⟨d,w⟩
    have head : 0 ≤ d ∧ 0 ≤ w := hs (d,w) (by simp)
    have tail : Positive s := fun q h => hs q (List.mem_cons_of_mem _ h)
    obtain ⟨nn, zero⟩ := ih tail
    have wd := Int.mul_nonneg head.2 head.1
    change 0 ≤ w*d + m₁ s ∧ (w*d + m₁ s = 0 → w*d*d + m₂ s = 0)
    constructor
    · omega
    · intro eq
      rw [show w*d = 0 by omega, Int.zero_mul, zero (by omega), Int.add_zero]

theorem visibleLine {s : Lines} (hs : Positive s) {p : Int × Int}
    (line : p ∈ s) (gap : 0 < p.1) (weight : 0 < p.2) : 0 < m₁ s := by
  induction s with
  | nil => simp at line
  | cons hd s ih =>
    have tail : Positive s := fun q h => hs q (List.mem_cons_of_mem _ h)
    change 0 < hd.2*hd.1 + m₁ s
    rcases List.mem_cons.mp line with eq | mem
    · rw [← eq]
      have nn := (momentSign tail).1
      have pos := Int.mul_pos weight gap
      omega
    · have nn := hs hd (by simp)
      have head := Int.mul_nonneg nn.2 nn.1
      have pos := ih tail mem
      omega

private theorem momentForm {s : Lines} (hs : Positive s) (a b : Int) :
    0 ≤ (a*a)*m₃ s - (a*b+b*a)*m₂ s + (b*b)*m₁ s := by
  induction s with
  | nil => simp [m₁,m₂,m₃]
  | cons p s ih =>
    rcases p with ⟨d,w⟩
    have head : 0 ≤ d ∧ 0 ≤ w := hs (d,w) (by simp)
    have tail := ih (fun q h => hs q (List.mem_cons_of_mem _ h))
    have wd := Int.mul_nonneg head.2 head.1
    have nonneg := Int.mul_nonneg wd (squareNN (a*d-b))
    change 0 ≤ (a*a)*(w*d*d*d + m₃ s) -
      (a*b+b*a)*(w*d*d + m₂ s) + (b*b)*(w*d + m₁ s)
    simp only [Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul, Int.mul_assoc,
      Int.mul_left_comm, Int.mul_comm] at nonneg tail ⊢
    omega

/-- Spectral variance with measure w Δ. The zero first moment
    is handled separately, so no strictly positive gap is required. -/
theorem spectralBound {s : Lines} (hs : Positive s) :
    m₂ s * m₂ s ≤ m₁ s * m₃ s := by
  obtain ⟨nn, zero⟩ := momentSign hs
  by_cases h : m₁ s = 0
  · simp [zero h, h]
  · have sq := momentForm hs (m₁ s) (m₂ s)
    apply Int.le_of_mul_le_mul_left _ (show 0 < m₁ s by omega)
    simp only [Int.add_mul, Int.mul_add, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] at sq ⊢
    omega

theorem spectralDefect {s : Lines} (hs : Positive s)
    {u Φ E : Int} (identity : u*Φ-E = m₁ s)
    {p : Int × Int} (line : p ∈ s) (gap : 0 < p.1) (weight : 0 < p.2) :
    E < u*Φ ∧ m₂ s * m₂ s ≤ (u*Φ-E) * m₃ s := by
  have pos := visibleLine hs line gap weight
  exact ⟨by omega, by rw [identity]; exact spectralBound hs⟩

end Moments

theorem expansion (M : Links V) (x t : V → Int) :
    matter M (fun i => x i + t i) = matter M x + change M x t + matter M t := by
  induction M with
  | nil => simp [matter,change]
  | cons m ms ih =>
    rcases m with ⟨i,j,w⟩
    change w * ((x i + t i)*(x j + t j)) + matter ms (fun i => x i + t i) =
      w * (x i*x j) + matter ms x +
      (w * (x i*t j+t i*x j) + change ms x t) + (w * (t i*t j) + matter ms t)
    rw [ih]
    simp only [Int.add_mul, Int.mul_add]
    omega

/-- Concavity in occupation for any minimized family with energy
    Base + n * Gap at a fixed profile. Minimizers need not be unique. -/
theorem relaxedIncrement {A : Type} (base gap : A → Int) (n : Int) (x y z : A)
    (low : ∀ t, base x + n * gap x ≤ base t + n * gap t)
    (high : ∀ t, base z + (n+2) * gap z ≤ base t + (n+2) * gap t) :
    base z + (n+2) * gap z - (base y + (n+1) * gap y) ≤
      base y + (n+1) * gap y - (base x + n * gap x) := by
  have l := low y
  have h := high y
  simp only [Int.add_mul, Int.one_mul] at h ⊢
  omega

section UpperBand
open SurfaceReader

theorem edgeCeiling {E : List (V × V)} {ψ : V → Int} {P : Int} (z : V → Int)
    (bounded : ∀ i, 0 ≤ ψ i ∧ ψ i ≤ P) :
    (E.map (weighted ψ z)).sum ≤ P * P * dot E (grad z) (grad z) := by
  induction E with
  | nil => simp [dot]
  | cons e es ih =>
    change ψ e.1 * ψ e.2 * (grad z e * grad z e) + (es.map (weighted ψ z)).sum ≤
      P * P * (grad z e * grad z e + dot es (grad z) (grad z))
    have coeff := Int.mul_le_mul (bounded e.1).2 (bounded e.2).2 (bounded e.2).1
      (Int.le_trans (bounded e.1).1 (bounded e.1).2)
    rw [Int.mul_add]
    exact Int.add_le_add (Int.mul_le_mul_of_nonneg_right coeff (squareNN _)) ih

/-- Comparison with the free quadratic form. A spectral edge statement
    additionally requires its free upper bound and a normalized test
    vector. This is a statement on the form in z, with x = ψ z. -/
theorem trapCeiling {X : List V} {E : List (V × V)} {J P : Int}
    {ψ W r : V → Int} (z : V → Int)
    (stiff : 0 ≤ J) (bounded : ∀ i, 0 ≤ ψ i ∧ ψ i ≤ P)
    (sign : ∀ i, 0 ≤ r i)
    (balance : ∀ t, J * dot E (grad ψ) (grad t) +
      dot X (fun i => W i * ψ i) t = -dot X r t) :
    let x := physical ψ z
    J * dot E (grad x) (grad x) + dot X (fun i => W i * x i) x ≤
      J * (P * P * dot E (grad z) (grad z)) := by
  have nonneg : 0 ≤ dot X r (probe ψ z) := by
    clear balance
    induction X with
    | nil => simp [dot]
    | cons i xs ih =>
      change 0 ≤ r i * (ψ i * z i * z i) + dot xs r (probe ψ z)
      rw [Int.mul_assoc (ψ i)]
      exact Int.add_nonneg (Int.mul_nonneg (sign i)
        (Int.mul_nonneg (bounded i).1 (squareNN _))) ih
  have h := Int.mul_le_mul_of_nonneg_left (edgeCeiling (E := E) z bounded) stiff
  have t := trapTransform z balance
  dsimp only at t ⊢
  omega

end UpperBand

#print axioms innerSymm
#print axioms rimSplit
#print axioms rimSymm
#print axioms radial
#print axioms defect
#print axioms chargedIff
#print axioms euler
#print axioms changeSymm
#print axioms charged
#print axioms reciprocity
#print axioms singleSite
#print axioms gapTransport
#print axioms calibrated
#print axioms edgeTransform
#print axioms trapTransform
#print axioms virialShift
#print axioms localDecay
#print axioms momentSign
#print axioms visibleLine
#print axioms spectralBound
#print axioms spectralDefect
#print axioms expansion
#print axioms relaxedIncrement
#print axioms edgeCeiling
#print axioms trapCeiling

end ObserverGravity.BoundaryLoad
