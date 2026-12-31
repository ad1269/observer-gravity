import ObserverGravity.Incidence

/-!
Finite P09d.9 estimates. Integers here allow common denominators to be
cleared before applying a theorem. In particular the two inverse moments
of a spectral line can be scaled by a common weight denominator.
The rank-one test acts on finite real amplitudes in a supplied exterior
basis. No spectral theorem, infinite-volume limit, oscillator truncation
estimate, physical gate, or complex polar decomposition is supplied here.
-/

namespace ObserverGravity.MatchedLoad
open Incidence

private theorem sqNN (x : Int) : 0 ≤ sq x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

private theorem four (a : Int) : 4*a = a+a+(a+a) := by omega

section Resolvent

/-- A centered spectral component, with `inv` its susceptibility
    contribution and `response` its squared resolvent contribution. -/
structure Line where
  gap : Int
  weight : Int
  inv : Int
  response : Int

def Line.valid (s : Int) (p : Line) : Prop :=
  0 < p.gap ∧ 0 ≤ p.response ∧
  p.gap * p.inv = p.weight ∧ sq (p.gap+s) * p.response = p.weight

/-- The error in the resolvent estimate is an explicit square. -/
theorem gapIdentity {s : Int} {p : Line} (h : p.valid s) :
    p.gap * (p.inv - 4 * (s*p.response)) = sq (p.gap-s) * p.response := by
  rw [Int.mul_sub, h.2.2.1, ← h.2.2.2]
  rw [four]
  simp only [sq, Int.sub_mul, Int.mul_sub, Int.mul_add, Int.add_mul,
    Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem lineBound {s : Int} {p : Line} (h : p.valid s) :
    4 * (s * p.response) ≤ p.inv := by
  have r := Int.mul_nonneg (sqNN (p.gap-s)) h.2.1
  rw [← gapIdentity h] at r
  have z : p.gap * 0 ≤ p.gap * (p.inv - 4 * (s*p.response)) := by
    rw [Int.mul_zero]
    exact r
  exact Int.le_of_sub_nonneg (Int.le_of_mul_le_mul_left z h.1)

/-- For positive s the constant 4 is attained on a line at gap s. -/
theorem lineSharp {s : Int} (hs : 0 < s) :
    ∃ p : Line, p.valid s ∧ 0 < p.response ∧ 4 * (s * p.response) = p.inv := by
  refine ⟨⟨s, sq (s+s), 4*s, 1⟩, ?_, Int.zero_lt_one, ?_⟩
  · refine ⟨hs, (show (0:Int) ≤ 1 by decide), ?_, ?_⟩
    · change s*(4*s) = sq (s+s)
      simp only [four, sq, Int.mul_add, Int.add_mul]
    · exact Int.mul_one _
  · exact congrArg (fun z : Int => 4*z) (Int.mul_one s)

/-- Sum w/(y+s)^2 ≤ (sum w/y)/(4s), if s>0. The statement
    does not use a lower bound on the smallest positive y. -/
theorem resolventBudget {s : Int} {m : List Line}
    (h : ∀ p ∈ m, p.valid s) :
    4 * (s * total m Line.response) ≤ total m Line.inv := by
  induction m with
  | nil => simp [total]
  | cons p m ih =>
    obtain ⟨hp,hm⟩ := List.forall_mem_cons.mp h
    change 4 * (s * (p.response + total m Line.response)) ≤ p.inv + total m Line.inv
    rw [Int.mul_add, Int.mul_add]
    exact Int.add_le_add (lineBound hp) (ih hm)

/-- Total centered spectral weight below a cutoff is bounded by
    that cutoff times the susceptibility. -/
theorem softWeight {s d : Int} {m : List Line}
    (h : ∀ p ∈ m, p.valid s ∧ p.gap ≤ d) :
    total m Line.weight ≤ d * total m Line.inv := by
  induction m with
  | nil => simp [total]
  | cons p m ih =>
    obtain ⟨⟨hp,hd⟩,hm⟩ := List.forall_mem_cons.mp h
    have pos := Int.mul_nonneg (sqNN (p.gap+s)) hp.2.1
    rw [hp.2.2.2, ← hp.2.2.1] at pos
    have invNN : 0 ≤ p.inv := Int.le_of_mul_le_mul_left
      (show p.gap * 0 ≤ p.gap * p.inv by rw [Int.mul_zero]; exact pos) hp.1
    change p.weight + total m Line.weight ≤ d * (p.inv + total m Line.inv)
    rw [← hp.2.2.1, Int.mul_add]
    exact Int.add_le_add (Int.mul_le_mul_of_nonneg_right hd invNN) (ih hm)

end Resolvent

section Dipole
variable {ι X : Type}

def pairing (I : List ι) (a b : ι → Int) := total I fun i => a i * b i
def mass (I : List ι) (a : ι → Int) := total I fun i => sq (a i)

theorem massNN (I : List ι) (a : ι → Int) : 0 ≤ mass I a := by
  induction I with
  | nil => exact Int.le_refl _
  | cons i I ih => exact Int.add_nonneg (sqNN (a i)) ih

/-- Split a source difference q into its total and its kernel gradients. -/
theorem splitSource (I : List ι) (q k : ι → Int) (z : Int) :
    pairing I q k = z * total I q + pairing I q (fun i => k i - z) := by
  induction I with
  | nil => simp [pairing,total]
  | cons i I ih =>
    change q i * k i + pairing I q k =
      z * (q i + total I q) + (q i * (k i - z) + pairing I q (fun j => k j - z))
    rw [ih, Int.mul_add, Int.mul_sub, Int.mul_comm z (q i)]
    omega

/-- Exact matching removes the constant part even if its norm grows
    with the mask size. The remaining constants are finite kernel data. -/
theorem dipoleBudget {I : List ι} (M : List X) (q : ι → Int)
    (k : X → ι → Int) (z : X → Int) (equalCharge : total I q = 0) :
    mass M (fun x => pairing I q (k x)) ≤
      mass I q * total M (fun x => mass I (fun i => k x i - z x)) := by
  induction M with
  | nil => simp [mass,total]
  | cons x M ih =>
    change sq (pairing I q (k x)) + mass M (fun y => pairing I q (k y)) ≤
      mass I q * (mass I (fun i => k x i - z x) +
        total M (fun y => mass I (fun i => k y i - z y)))
    rw [Int.mul_add, splitSource I q (k x) (z x), equalCharge, Int.mul_zero, Int.zero_add]
    exact Int.add_le_add (cauchy I q (fun i => k x i - z x)) ih

private theorem doubleSquare (a b : Int) : sq (a+b) ≤ 2 * (sq a + sq b) := by
  have h := sqNN (a-b)
  simp only [sq, Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_comm b a] at h ⊢
  omega

theorem driftBudget (I : List ι) (M : List X) (q : ι → Int)
    (k : X → ι → Int) (z : X → Int) :
    mass M (fun x => pairing I q (k x)) ≤
      2 * (sq (total I q) * mass M z +
        mass I q * total M (fun x => mass I (fun i => k x i - z x))) := by
  induction M with
  | nil => simp [mass,total]
  | cons x M ih =>
    change sq (pairing I q (k x)) + mass M (fun y => pairing I q (k y)) ≤
      2 * (sq (total I q) * (sq (z x) + mass M z) +
        mass I q * (mass I (fun i => k x i - z x) +
        total M (fun y => mass I (fun i => k y i - z y))))
    rw [splitSource I q (k x) (z x)]
    have h := doubleSquare (z x * total I q) (pairing I q (fun i => k x i - z x))
    have eq : sq (z x * total I q) = sq (total I q) * sq (z x) := by
      simp only [sq, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    rw [eq] at h
    have row : sq (pairing I q (fun i => k x i - z x)) ≤
        mass I q * mass I (fun i => k x i - z x) := cauchy _ _ _
    rw [Int.mul_add (sq (total I q)), Int.mul_add (mass I q)]
    omega

end Dipole

section Exterior
variable {ι X : Type} (I : List ι)

/-- After projecting onto the same exterior reference, a and b are the
    two vectors left inside. The candidate local map is |b><a|. -/
def localMap (a b r : ι → Int) : ι → Int := fun i => b i * pairing I a r

theorem localEntry (a b r t : ι → Int) :
    pairing I t (localMap I a b r) = pairing I b t * pairing I a r := by
  generalize h : pairing I a r = s
  unfold localMap
  rw [h]
  clear h
  induction I with
  | nil => simp [pairing,total]
  | cons i I ih =>
    change t i * (b i * s) + pairing I t (fun j => b j*s) =
      (b i*t i + pairing I b t) * s
    rw [ih, Int.add_mul]
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

theorem mapBudget (a b r : ι → Int) :
    mass I (localMap I a b r) ≤ mass I b * mass I a * mass I r := by
  have fact : ∀ s, mass I (fun i => b i*s) = mass I b * sq s := by
    intro s
    induction I with
    | nil => simp [mass,total]
    | cons i I ih =>
      change sq (b i*s) + mass I (fun j => b j*s) = (sq (b i) + mass I b) * sq s
      rw [ih, Int.add_mul]
      simp only [sq, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  unfold localMap
  rw [fact, Int.mul_assoc]
  exact Int.mul_le_mul_of_nonneg_left (cauchy I a r) (massNN I b)

/-- x ranges over exterior labels other than the common reference.
    The interior vector on that label is r x or t x. -/
def outside (M : List X) (r : X → ι → Int) := total M fun x => mass I (r x)

def remainder (M : List X) (a b : ι → Int) (r t : X → ι → Int) :=
  total M fun x => pairing I (t x) (localMap I a b (r x))

def transition (M : List X) (a b : ι → Int) (r t : X → ι → Int) :=
  pairing I b (localMap I a b a) + remainder I M a b r t

theorem tailBudget (M : List X) (a b : ι → Int) (r t : X → ι → Int) :
    0 ≤ 2 * remainder I M a b r t + mass I a * outside I M r +
      mass I b * outside I M t := by
  induction M with
  | nil => simp [remainder,outside,total]
  | cons x M ih =>
    have ra : sq (pairing I a (r x)) ≤ mass I a * mass I (r x) := cauchy _ _ _
    have tb : sq (pairing I b (t x)) ≤ mass I b * mass I (t x) := cauchy _ _ _
    have z := sqNN (pairing I b (t x) + pairing I a (r x))
    change 0 ≤ 2 * (pairing I (t x) (localMap I a b (r x)) + remainder I M a b r t) +
      mass I a * (mass I (r x) + outside I M r) +
      mass I b * (mass I (t x) + outside I M t)
    rw [localEntry, Int.mul_add (mass I a), Int.mul_add (mass I b)]
    simp only [sq, Int.add_mul, Int.mul_add, Int.mul_comm (pairing I a (r x))
      (pairing I b (t x))] at z ra tb
    omega

/-- Lower bound on the transition numerator. Divide by
    d (mass I a + mass I b) and double the numerator to use the
    contraction in rationalContraction. -/
theorem transitionBudget {M : List X} {a b : ι → Int} {r t : X → ι → Int}
    {d : Int} (ha : mass I a + outside I M r = d) (hb : mass I b + outside I M t = d) :
    (mass I a + mass I b) * (d - (outside I M r + outside I M t)) ≤
      2 * transition I M a b r t := by
  have z := tailBudget I M a b r t
  have ia := congrArg (fun u : Int => mass I b * u) ha
  have ib := congrArg (fun u : Int => mass I a * u) hb
  change mass I b * (mass I a + outside I M r) = mass I b * d at ia
  change mass I a * (mass I b + outside I M t) = mass I a * d at ib
  unfold transition
  rw [localEntry]
  change (mass I a + mass I b) * (d - (outside I M r + outside I M t)) ≤
    2 * (mass I b * mass I a + remainder I M a b r t)
  simp only [Int.add_mul, Int.mul_sub, Int.mul_add, Int.mul_comm (mass I a) (mass I b)]
    at ia ib ⊢
  omega

/-- If both states have combined leakage below one in units of
    normalized probability, there is a nonzero local matrix element. -/
theorem positiveTransition {M : List X} {a b : ι → Int} {r t : X → ι → Int}
    {d : Int} (dn : 0 < d)
    (ha : mass I a + outside I M r = d) (hb : mass I b + outside I M t = d)
    (small : outside I M r + outside I M t < d) :
    0 < transition I M a b r t := by
  have z := transitionBudget I ha hb
  have p := Int.mul_pos (show 0 < mass I a + mass I b by omega)
    (show 0 < d - (outside I M r + outside I M t) by omega)
  omega

/-- Twice the rank-one map divided by the combined vacuum weight is
    a contraction when that weight is positive. No square root is needed. -/
theorem rationalContraction (a b z : ι → Int) :
    4 * mass I (localMap I a b z) ≤ sq (mass I a + mass I b) * mass I z := by
  have am : 4 * (mass I b * mass I a) ≤ sq (mass I a + mass I b) := by
    have h := sqNN (mass I a - mass I b)
    simp only [sq, Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
      Int.mul_comm (mass I a) (mass I b)] at h ⊢
    omega
  have z0 := Int.mul_le_mul_of_nonneg_right am (massNN I z)
  rw [Int.mul_assoc 4] at z0
  have h := mapBudget I a b z
  omega

def count (M : List X) (r : X → ι → Int) (n : X → Int) :=
  total M fun x => n x * mass I (r x)

/-- If the exterior basis resolves number, the weight off its
    vacuum is bounded by the expected exterior occupation. -/
theorem leakage {M : List X} (r : X → ι → Int) {n : X → Int}
    (excited : ∀ x ∈ M, 1 ≤ n x) :
    outside I M r ≤ count I M r n := by
  induction M with
  | nil => exact Int.le_refl _
  | cons x M ih =>
    obtain ⟨head,tail⟩ := List.forall_mem_cons.mp excited
    have z := Int.mul_le_mul_of_nonneg_right head (massNN I (r x))
    rw [Int.one_mul] at z
    exact Int.add_le_add z (ih tail)

/-- With normalized states and the rational contraction, the amplitude
    is at least one minus the combined mean occupation of those exterior
    modes. A positive right side ensures the denominator is positive. -/
theorem numberTransition {M : List X} {a b : ι → Int} {r t : X → ι → Int}
    {d : Int} (dn : 0 < d)
    (ha : mass I a + outside I M r = d) (hb : mass I b + outside I M t = d)
    {n : X → Int} (excited : ∀ x ∈ M, 1 ≤ n x)
    (small : count I M r n + count I M t n < d) :
    0 < mass I a + mass I b ∧
    (mass I a + mass I b) * (d - (count I M r n + count I M t n)) ≤
      2 * transition I M a b r t := by
  have c₁ := leakage I r excited
  have c₂ := leakage I t excited
  have pos : 0 < mass I a + mass I b := by omega
  refine ⟨pos, Int.le_trans ?_ (transitionBudget I ha hb)⟩
  exact Int.mul_le_mul_of_nonneg_left (by omega) (Int.le_of_lt pos)

end Exterior

section Branch

/-- For a balanced classical label with values a,b the variance is
    (a-b)^2/4. Matching the first moment need not match the second. -/
theorem pairSpread (a b : Int) :
    2 * (sq a + sq b) - sq (a+b) = sq (a-b) := by
  simp only [sq, Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  omega

/-- Two equiprobable pairs of sharp readings with the same mean but
    different variances are distinguishable by one exact reading. This
    says nothing about realizability or concentration of such readings. -/
theorem disjointSupport {a b c d : Int} (mean : a+b = c+d)
    (spread : sq (a-b) ≠ sq (c-d)) :
    ∀ x : Int, x = a ∨ x = b → x ≠ c ∧ x ≠ d := by
  have z : sq a + sq b ≠ sq c + sq d := by
    intro h
    apply spread
    rw [← pairSpread, ← pairSpread, mean, h]
  intro x hx
  rcases hx with rfl | rfl <;> constructor <;> intro h <;> apply z
  · rw [h, show b = d by omega]
  · rw [h, show b = c by omega, Int.add_comm]
  · rw [h, show a = d by omega, Int.add_comm]
  · rw [h, show a = c by omega]

theorem positiveExample :
    ∃ a b c d : Int, 0 < a ∧ a < c ∧ c < d ∧ d < b ∧
      a+b = c+d ∧ sq (a-b) ≠ sq (c-d) := by
  exact ⟨1,5,2,4,by decide⟩

end Branch

#print axioms gapIdentity
#print axioms lineBound
#print axioms lineSharp
#print axioms resolventBudget
#print axioms softWeight
#print axioms massNN
#print axioms splitSource
#print axioms dipoleBudget
#print axioms driftBudget
#print axioms localEntry
#print axioms mapBudget
#print axioms tailBudget
#print axioms transitionBudget
#print axioms positiveTransition
#print axioms rationalContraction
#print axioms leakage
#print axioms numberTransition
#print axioms pairSpread
#print axioms disjointSupport
#print axioms positiveExample

end ObserverGravity.MatchedLoad
