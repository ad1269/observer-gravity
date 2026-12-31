import ObserverGravity.Incidence

/-!
P09d.10 and R1h/R3h. Finite oriented links with integer flows. Rational
coefficients and amplitudes may be cleared consistently. All lists of
vertices representing regions must have no duplicates. Links may repeat.
The hypotheses on gradients are certificates, not an existence theorem.
No continuum limits, gauge quantization or measurement dynamics are proved.
-/

namespace ObserverGravity.GaussRecord
open Incidence

variable {V E : Type}

private theorem sumAdd (L : List E) (f g : E → Int) :
    total L (fun x => f x + g x) = total L f + total L g := by
  induction L with
  | nil => rfl
  | cons e es ih =>
    simp only [total, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih]
    omega

private theorem sumSub (L : List E) (f g : E → Int) :
    total L (fun x => f x - g x) = total L f - total L g := by
  induction L with
  | nil => rfl
  | cons e es ih =>
    simp only [total, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih]
    omega

private theorem sumAgree {L : List E} {f g : E → Int}
    (h : ∀ x ∈ L, f x = g x) : total L f = total L g := by
  unfold total
  rw [List.map_congr_left h]

private theorem zeros (L : List E) : total L (fun _ => 0) = 0 := by
  induction L with
  | nil => rfl
  | cons e es ih => simpa [total] using ih

section Graph
variable [DecidableEq V]

def pin (U : List V) (p : V → Int) (x : V) : Int := if x ∈ U then p x else 0

private theorem pick {U : List V} (hu : U.Nodup) (p : V → Int) (x : V) (q : Int) :
    total U (fun v => p v * (if x = v then q else 0)) = pin U p x * q := by
  induction U with
  | nil => simp [total, pin]
  | cons y ys ih =>
    obtain ⟨hy, ht⟩ := List.nodup_cons.mp hu
    change p y * (if x = y then q else 0) + total ys _ = _
    rw [ih ht]
    by_cases h : x = y
    · subst x
      simp [pin, hy]
    · simp [pin, h]

variable (L : List E) (src dst : E → V)

/-- Positive at a tail, negative at a head. -/
def div (f : E → Int) (v : V) : Int :=
  total L fun e => (if src e = v then f e else 0) - (if dst e = v then f e else 0)

def drop (U : List V) (p : V → Int) (e : E) := pin U p (src e) - pin U p (dst e)

/-- Discrete integration by parts, with p extended by zero outside U. -/
theorem adjoint {U : List V} (hu : U.Nodup) (p : V → Int) (f : E → Int) :
    total U (fun v => p v * div L src dst f v) =
      total L (fun e => drop src dst U p e * f e) := by
  induction L with
  | nil =>
    simp only [div,total,List.map_nil,List.sum_nil,Int.mul_zero]
    exact zeros U
  | cons e es ih =>
    let inc := fun v => (if src e = v then f e else 0) - (if dst e = v then f e else 0)
    change total U (fun v => p v * (inc v + div es src dst f v)) =
      drop src dst U p e * f e + total es _
    simp only [Int.mul_add]
    rw [sumAdd, ih]
    simp only [inc, Int.mul_sub]
    rw [sumSub, pick hu, pick hu, drop, Int.sub_mul]

def sign (U : List V) (e : E) : Int :=
  (if src e ∈ U then 1 else 0) - (if dst e ∈ U then 1 else 0)

def flux (U : List V) (f : E → Int) : Int :=
  total L fun e => sign src dst U e * f e

/-- Only links with one endpoint in U appear in the reading. -/
theorem interiorCancel (U : List V) (e : E) (h : src e ∈ U ↔ dst e ∈ U) :
    sign src dst U e = 0 := by simp [sign,h]

theorem gauss {U : List V} (hu : U.Nodup) (f : E → Int) :
    flux L src dst U f = total U (div L src dst f) := by
  simpa [flux, sign, drop, pin] using (adjoint L src dst hu (fun _ => 1) f).symm

theorem measuredCharge {U : List V} (hu : U.Nodup) (f : E → Int) (q : V → Int)
    (law : ∀ v ∈ U, div L src dst f v = q v) :
    flux L src dst U f = total U q := by
  rw [gauss L src dst hu]
  exact sumAgree law


/-- With a zero-pinned external terminal, fitting the divergence at
    interior vertices suffices. No constraint on the terminal is needed. -/
theorem potentialWork {U : List V} (hu : U.Nodup) (p : V → Int) (r f g : E → Int)
    (grad : ∀ e ∈ L, r e * f e = drop src dst U p e) :
    total L (fun e => r e * f e * g e) =
      total U (fun v => p v * div L src dst g v) := by
  rw [adjoint L src dst hu]
  exact sumAgree fun e he => by rw [grad e he]

theorem orthogonal {U : List V} (hu : U.Nodup) (p : V → Int) (r f g : E → Int)
    (grad : ∀ e ∈ L, r e * f e = drop src dst U p e)
    (law : ∀ v ∈ U, div L src dst g v = div L src dst f v) :
    total L (fun e => r e * f e * (g e - f e)) = 0 := by
  simp only [Int.mul_sub]
  rw [sumSub, potentialWork L src dst hu p r f g grad,
      potentialWork L src dst hu p r f f grad, Int.sub_eq_zero]
  exact sumAgree fun v hv => by rw [law v hv]

end Graph

def cost (L : List E) (r f : E → Int) := total L fun e => r e * f e * f e

private theorem scale (U : List V) (f : V → Int) (c : Int) :
    total U (fun v => f v * c) = total U f * c := by
  induction U with
  | nil => simp [total]
  | cons x xs ih =>
    simp only [total, List.map_cons, List.sum_cons, Int.add_mul] at ih ⊢
    rw [ih]

/-- For a reference flow f of strength D and an arbitrary physical
    field g of strength Q with the same divergence pattern, the weighted
    statistic is fixed. For a unit flow its response is the resistance.
    The test potential may be nonconstant within the detector. -/
theorem chargeStatistic [DecidableEq V] (L : List E) (src dst : E → V)
    {U : List V} (hu : U.Nodup) (p : V → Int) (r f g : E → Int) (D Q : Int)
    (grad : ∀ e ∈ L, r e * f e = drop src dst U p e)
    (law : ∀ v ∈ U, div L src dst g v * D = div L src dst f v * Q) :
    total L (fun e => r e * f e * g e) * D = cost L r f * Q := by
  unfold cost
  rw [potentialWork L src dst hu p r f g grad,
      potentialWork L src dst hu p r f f grad, ← scale, ← scale]
  apply sumAgree
  intro v hv
  rw [Int.mul_assoc, law v hv, Int.mul_assoc]

private theorem sqNN (x : Int) : 0 ≤ sq x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

theorem costNonneg (L : List E) (r f : E → Int) (hr : ∀ e ∈ L, 0 ≤ r e) :
    0 ≤ cost L r f := by
  induction L with
  | nil => exact Int.le_refl _
  | cons e es ih =>
    obtain ⟨h,t⟩ := List.forall_mem_cons.mp hr
    change 0 ≤ r e * f e * f e + cost es r f
    rw [Int.mul_assoc]
    exact Int.add_nonneg (Int.mul_nonneg h (sqNN (f e))) (ih t)

theorem costZero (L : List E) (r f : E → Int) (hr : ∀ e ∈ L, 0 < r e) :
    cost L r f = 0 ↔ ∀ e ∈ L, f e = 0 := by
  induction L with
  | nil => simp [cost,total]
  | cons e es ih =>
    obtain ⟨h,t⟩ := List.forall_mem_cons.mp hr
    rw [List.forall_mem_cons, ← ih t]
    change r e * f e * f e + cost es r f = 0 ↔ _
    have nn := costNonneg es r f (fun i hi => Int.le_of_lt (t i hi))
    have pos := Int.mul_nonneg (Int.le_of_lt h) (sqNN (f e))
    have hz : r e * f e * f e = 0 ↔ f e = 0 := by
      simp [Int.mul_eq_zero, Int.ne_of_gt h]
    rw [← hz, Int.mul_assoc]
    unfold sq at pos
    constructor
    · intro z
      exact ⟨by omega, by omega⟩
    · rintro ⟨hx, hy⟩
      omega

private theorem expandCost (L : List E) (r f g : E → Int) :
    cost L r g = cost L r f + 2 * total L (fun e => r e * f e * (g e - f e)) +
      cost L r (fun e => g e - f e) := by
  induction L with
  | nil => rfl
  | cons e es ih =>
    change r e * g e * g e + cost es r g =
      r e * f e * f e + cost es r f +
      2 * (r e * f e * (g e - f e) + total es _) +
      (r e * (g e - f e) * (g e - f e) + cost es r _)
    rw [ih]
    have twice (x : Int) : 2*x = x+x := by omega
    simp only [twice, Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_comm,
      Int.mul_left_comm]
    omega

section Minimum
variable [DecidableEq V] (L : List E) (src dst : E → V)
    {U : List V} (hu : U.Nodup) (p : V → Int) (r f g : E → Int)
    (grad : ∀ e ∈ L, r e * f e = drop src dst U p e)
    (law : ∀ v ∈ U, div L src dst g v = div L src dst f v)
include hu grad law

theorem pythagoras : cost L r g = cost L r f + cost L r (fun e => g e - f e) := by
  rw [expandCost L r f g, orthogonal L src dst hu p r f g grad law, Int.mul_zero,
      Int.add_zero]

theorem minimum (hr : ∀ e ∈ L, 0 ≤ r e) : cost L r f ≤ cost L r g := by
  rw [pythagoras L src dst hu p r f g grad law]
  have := costNonneg L r (fun e => g e - f e) hr
  omega

theorem uniqueMinimum (hr : ∀ e ∈ L, 0 < r e) :
    cost L r g = cost L r f ↔ ∀ e ∈ L, g e = f e := by
  rw [pythagoras L src dst hu p r f g grad law]
  have z (x y : Int) : x + y = x ↔ y = 0 := by
    constructor
    · intro eq
      exact Int.add_left_cancel (eq.trans (Int.add_zero x).symm)
    · intro eq
      rw [eq, Int.add_zero]
  rw [z, costZero L r _ hr]
  simp only [Int.sub_eq_zero]

end Minimum

section Compression
/-!
An energy obstruction for strictly commuting bulk and boundary operations,
including a correction if either operation leaks out of the code. Indices
are taken in a basis where the compressed boundary matrix is diagonal.
-/

abbrev Matrix (I : Type) := I → I → Int

variable {I : Type} (C X : List I) (B O : Matrix I) (i j : I)

def entry (S : List I) (A D : Matrix I) (u v : I) : Int :=
  total S fun k => A u k * D k v

private theorem splitEntry :
    entry (C ++ X) B O i j = entry C B O i j + entry X B O i j := by
  induction C with
  | nil => simp [entry,total]
  | cons k ks ih =>
    simp only [entry, total, List.cons_append, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih, Int.add_assoc]

variable [DecidableEq I]

/-- B is a boundary observable and O a proposed neutral bulk operation.
    Only one commutator entry and one in-code row and column of B are used.
    No diagonal condition is imposed on the exterior block. -/
theorem leakageIdentity (b a : Int)
    (hc : C.Nodup) (hi : i ∈ C) (hj : j ∈ C)
    (row : ∀ k ∈ C, B i k = if i = k then b else 0)
    (col : ∀ k ∈ C, B k j = if j = k then a else 0)
    (comm : entry (C ++ X) B O i j = entry (C ++ X) O B i j) :
    (b-a)*O i j = entry X O B i j - entry X B O i j := by
  have left : entry C B O i j = O i j * b := by
    have h := pick hc (fun k => O k j) i b
    rw [pin, if_pos hi] at h
    refine Eq.trans ?_ h
    exact sumAgree fun k hk => by rw [row k hk, Int.mul_comm]
  have right : entry C O B i j = O i j * a := by
    have h := pick hc (fun k => O i k) j a
    rw [pin, if_pos hj] at h
    refine Eq.trans ?_ h
    exact sumAgree fun k hk => by rw [col k hk]
  rw [splitEntry, splitEntry, left, right] at comm
  rw [Int.mul_comm, Int.mul_sub]
  omega

def outRow (S : List I) (A : Matrix I) (u : I) := total S fun k => sq (A u k)
def outCol (S : List I) (A : Matrix I) (v : I) := total S fun k => sq (A k v)

/-- Cleared squared bound on transition strength times squared gap. -/
theorem leakageBound (b a : Int)
    (hc : C.Nodup) (hi : i ∈ C) (hj : j ∈ C)
    (row : ∀ k ∈ C, B i k = if i = k then b else 0)
    (col : ∀ k ∈ C, B k j = if j = k then a else 0)
    (comm : entry (C ++ X) B O i j = entry (C ++ X) O B i j) :
    sq ((b-a)*O i j) ≤ 2*(outRow X O i * outCol X B j + outRow X B i * outCol X O j) := by
  rw [leakageIdentity C X B O i j b a hc hi hj row col comm]
  have h1 : sq (entry X O B i j) ≤ outRow X O i * outCol X B j :=
    cauchy X (O i) (fun k => B k j)
  have h2 : sq (entry X B O i j) ≤ outRow X B i * outCol X O j :=
    cauchy X (B i) (fun k => O k j)
  have h (x y : Int) : sq (x-y) ≤ 2*(sq x + sq y) := by
    have := sqNN (x+y)
    simp only [sq, Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_comm] at this ⊢
    omega
  have := h (entry X O B i j) (entry X B O i j)
  omega

theorem neutralObstruction (b a : Int)
    (hc : C.Nodup) (hi : i ∈ C) (hj : j ∈ C)
    (row : ∀ k ∈ C, B i k = if i = k then b else 0)
    (col : ∀ k ∈ C, B k j = if j = k then a else 0)
    (comm : entry (C ++ X) B O i j = entry (C ++ X) O B i j)
    (closed : ∀ k ∈ X, O i k = 0 ∧ O k j = 0) (edge : O i j ≠ 0) :
    b = a := by
  have left : entry X O B i j = 0 := by
    refine Eq.trans ?_ (zeros X)
    exact sumAgree fun k hk => by rw [(closed k hk).1, Int.zero_mul]
  have right : entry X B O i j = 0 := by
    refine Eq.trans ?_ (zeros X)
    exact sumAgree fun k hk => by rw [(closed k hk).2, Int.mul_zero]
  have h := leakageIdentity C X B O i j b a hc hi hj row col comm
  rw [left, right, Int.sub_self] at h
  exact Int.sub_eq_zero.mp ((Int.mul_eq_zero.mp h).resolve_right edge)

end Compression

/-- Commuting ambient matrices, O = B². Compression to coordinates 0,1
    leaves a nonzero transition and a gap of one through leakage. -/
def boundary : Matrix (Fin 3) := fun u v =>
  if u = 2 then (if v = 2 then 0 else 1)
  else if v = 2 then 1 else if u = 0 ∧ v = 0 then 1 else 0

def probe := entry [0,1,2] boundary boundary

theorem compressionWitness :
    (∀ i j, entry [0,1,2] boundary probe i j = entry [0,1,2] probe boundary i j) ∧
    boundary 0 0 = 1 ∧ boundary 1 1 = 0 ∧ boundary 0 1 = 0 ∧ boundary 1 0 = 0 ∧
    probe 0 1 = 1 ∧ entry [0,1] boundary probe 0 1 - entry [0,1] probe boundary 0 1 = 1 := by
  decide

section Plaquette
/-!
One oriented square. Vertices 0,1 are inside, 2,3 outside. Current q
leaves vertex 0 and enters the external terminal 2. The parameter t
adds a circulation along the square. The cut links are 1 and 3.
-/
abbrev square : List (Fin 4) := [0,1,2,3]
abbrev region : List (Fin 4) := [0,1]
def step (k : Fin 4) : Fin 4 := k+1
def current (q t : Int) (k : Fin 4) := if k.val < 2 then q+t else t

theorem squareLaw (q t : Int) :
    div square id step (current q t) 0 = q ∧ div square id step (current q t) 1 = 0 ∧
    div square id step (current q t) 2 = -q ∧ div square id step (current q t) 3 = 0 ∧
    flux square id step region (current q t) = q := by
  change ((q+t)-0) + ((0-0) + ((0-0) + ((0-t) + 0))) = q ∧
    (0-(q+t)) + (((q+t)-0) + ((0-0) + ((0-0) + 0))) = 0 ∧
    (0-0) + ((0-(q+t)) + ((t-0) + ((0-0) + 0))) = -q ∧
    (0-0) + ((0-0) + ((0-t) + ((t-0) + 0))) = 0 ∧
    0*(q+t) + (1*(q+t) + (0*t + ((-1)*t + 0))) = q
  repeat' apply And.intro
  all_goals omega

theorem squareCost (q t : Int) :
    cost square (fun _ => 1) (current q t) = sq q + sq (q+2*t) := by
  change 1*(q+t)*(q+t) + (1*(q+t)*(q+t) + (1*t*t + (1*t*t + 0))) = _
  have h (x : Int) : 2*x = x+x := by omega
  simp only [sq, h, Int.one_mul, Int.mul_one, Int.mul_add, Int.add_mul, Int.mul_comm]
  omega

/-- For either single retained cut link, a change of circulation masks
    a change of charge. This is an obstruction for arbitrary flows, not
    an indistinguishability statement about particular ground states. -/
theorem oneLinkAmbiguous (q r t : Int) :
    current q t 3 = current r t 3 ∧
    current q t 1 = current r (q+t-r) 1 ∧
    flux square id step region (current q t) -
      flux square id step region (current r (q+t-r)) = q-r := by
  rw [(squareLaw q t).2.2.2.2, (squareLaw r (q+t-r)).2.2.2.2]
  change t = t ∧ q+t = r+(q+t-r) ∧ q-r = q-r
  exact ⟨rfl, by omega, rfl⟩

end Plaquette

#print axioms adjoint
#print axioms interiorCancel
#print axioms gauss
#print axioms measuredCharge
#print axioms potentialWork
#print axioms orthogonal
#print axioms chargeStatistic
#print axioms costNonneg
#print axioms costZero
#print axioms pythagoras
#print axioms minimum
#print axioms uniqueMinimum
#print axioms leakageIdentity
#print axioms leakageBound
#print axioms neutralObstruction
#print axioms compressionWitness
#print axioms squareLaw
#print axioms squareCost
#print axioms oneLinkAmbiguous
end ObserverGravity.GaussRecord
