import ObserverGravity.HarmonicBinding

/-!
T55, T57 and T58 under A58, A60 and A61. Finite identities over integers, with denominators cleared
consistently. The leading surface amplitudes, the site shift bound and
the weak source equations are inputs. No probability limit, exponential,
oscillator representation or detector implementation is formalized.
-/
namespace ObserverGravity.SurfaceReader

open HarmonicBinding

/-- Sum of the squared leading amplitudes on a patch. -/
def intensity (w : List Int) (Q : Int) : Int :=
  (w.map fun x => (x*Q)*(x*Q)).sum

theorem factor (w : List Int) (Q : Int) :
    intensity w Q = (w.map fun x => x*x).sum * (Q*Q) := by
  unfold intensity
  induction w with
  | nil => simp
  | cons x xs ih =>
    rw [List.map_cons, List.sum_cons, List.map_cons, List.sum_cons, Int.add_mul, ih]
    simp only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]

theorem sameIntensity {w : List Int} (live : (w.map fun x => x*x).sum ≠ 0)
    (Q R : Int) :
    intensity w Q = intensity w R ↔ Q = R ∨ Q = -R := by
  rw [factor, factor, Int.mul_eq_mul_left_iff live]
  constructor
  · intro h
    have zero : (Q-R)*(Q+R) = 0 := by
      rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm R Q]
      omega
    rcases Int.mul_eq_zero.mp zero with e | e
    · exact Or.inl (by omega)
    · exact Or.inr (by omega)
  · rintro (rfl | rfl)
    · rfl
    · rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]

/-- Fix *one* witness pair with different binding integrals. The
    nonnegative-charge hypothesis rules out the sign ambiguity. -/
theorem surfaceSelection {w : List Int} (live : (w.map fun x => x*x).sum ≠ 0)
    {a b d S₁ S₂ T₁ T₂ : Int} (ha : a ≠ 0)
    (e : energy a b S₁ T₁ = energy a b S₂ T₂)
    (q₁ : 0 ≤ charge d S₁ T₁) (q₂ : 0 ≤ charge d S₂ T₂)
    (different : T₁ ≠ T₂) :
    intensity w (charge d S₁ T₁) = intensity w (charge d S₂ T₂) ↔
      a*d = b*b := by
  rw [sameIntensity live]
  constructor
  · intro h
    exact necessary e (by omega) different
  · intro tune
    rw [tuned tune, tuned tune] at e
    exact Or.inl ((Int.mul_eq_mul_left_iff ha).mp e)

/-- Finite squared-shift budget. For a face with at most k R² sites,
    this gives a k C² / R² bound for nonzero R after division. -/
theorem squaredBudget (R C : Int) (xs : List Int)
    (small : ∀ x ∈ xs, -C ≤ R*R*x ∧ R*R*x ≤ C) :
    (R*R)*(R*R)*(xs.map fun x => x*x).sum ≤ (xs.length : Int)*(C*C) := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    obtain ⟨lo, hi⟩ := small x (by simp)
    have tail := ih fun y hy => small y (List.mem_cons_of_mem _ hy)
    have sq : (R*R*x)*(R*R*x) ≤ C*C := by
      by_cases h : 0 ≤ R*R*x
      · exact Int.mul_le_mul hi hi h (by omega)
      · have h' : -(R*R*x) ≤ C := by omega
        simpa only [Int.neg_mul, Int.mul_neg, Int.neg_neg] using Int.mul_le_mul h' h' (by omega) (by omega)
    rw [List.map_cons, List.sum_cons, List.length_cons, Int.natCast_succ,
      Int.mul_add, Int.add_mul, Int.one_mul, Int.add_comm _ (C*C)]
    apply Int.add_le_add _ tail
    simpa only [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] using sq

section Graph

variable {V : Type}

def dot (xs : List V) (u t : V → Int) : Int :=
  (xs.map fun i => u i * t i).sum

theorem dotSub (xs : List V) (u v t : V → Int) :
    dot xs (fun i => u i - v i) t = dot xs u t - dot xs v t := by
  unfold dot
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    rw [Int.sub_mul]
    omega

theorem dotNonneg (xs : List V) (u : V → Int) : 0 ≤ dot xs u u := by
  unfold dot
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rw [List.map_cons, List.sum_cons]
    apply Int.add_nonneg _ ih
    rcases Int.le_total 0 (u x) with h | h
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

theorem dotZero (xs : List V) (u : V → Int) (h : dot xs u u = 0) :
    ∀ x ∈ xs, u x = 0 := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have split : dot (x::xs) u u = u x*u x + dot xs u u := rfl
    rw [split] at h
    have xnn : 0 ≤ u x * u x := by simpa [dot] using dotNonneg [x] u
    have tnn := dotNonneg xs u
    intro y hy
    rcases List.mem_cons.mp hy with rfl | hm
    · have sq : u y * u y = 0 := by omega
      exact (Int.mul_eq_zero.mp sq).elim id id
    · exact ih (by omega) y hm

def grad (u : V → Int) (e : V × V) : Int := u e.1 - u e.2

/-- Weak operator ΩI + JΔ. Each undirected edge occurs once. -/
def form (X : List V) (E : List (V × V)) (Ω J : Int) (u t : V → Int) :=
  Ω * dot X u t + J * dot E (grad u) (grad t)

theorem formSub (X : List V) (E : List (V × V)) (Ω J : Int)
    (u v t : V → Int) :
    form X E Ω J (fun i => u i - v i) t =
    form X E Ω J u t - form X E Ω J v t := by
  have edge : grad (fun i => u i - v i) = fun e => grad u e - grad v e := by
    funext e
    simp only [grad]
    omega
  unfold form
  rw [edge, dotSub, dotSub, Int.mul_sub, Int.mul_sub]
  omega

/-- For a given effective source difference q and field difference h,
    suppose q is also L v for a zero-sum v. Testing with the constant
    function gives equal charges. Testing with h - v gives agreement of
    the fields everywhere outside the support of v. -/
theorem exterior {X : List V} {E : List (V × V)} {Ω J : Int}
    (gap : 0 < Ω) (bond : 0 ≤ J)
    {q h v : V → Int} (neutral : (X.map v).sum = 0)
    (response : ∀ t, form X E Ω J h t = dot X q t)
    (design : ∀ t, form X E Ω J v t = dot X q t) :
    (X.map q).sum = 0 ∧ ∀ i ∈ X, v i = 0 → h i = 0 := by
  constructor
  · have d := design (fun _ => 1)
    have zeros : (E.map fun _ => (0 : Int)).sum = 0 := by
      clear d response design
      induction E <;> simp_all
    simpa [form, dot, grad, neutral, zeros] using d.symm
  · let u := fun i => h i - v i
    have exactZero : form X E Ω J u u = 0 := by
      unfold u
      rw [formSub, response, design, Int.sub_self]
    have bound := Int.mul_nonneg bond (dotNonneg E (grad u))
    unfold form at exactZero
    have le : Ω * dot X u u ≤ Ω * 0 := by rw [Int.mul_zero]; omega
    have nonpos := Int.le_of_mul_le_mul_left le gap
    have nn := dotNonneg X u
    have H := dotZero X u (by omega)
    intro i hi hz
    simpa [u, hz] using H i hi

end Graph

/-- T57. Lower bound for the preparation time, with all quantities
    represented by nonnegative numerators over a common denominator n.
    The displayed inputs are D f ≤ B z³ t + 1, c ≤ D z and 2 z ≤ c f
    after clearing denominators. The low-band estimates are analytic. -/
theorem prepTime {D f B z t c n : Nat} (_scale : 0 < n) (_gap : 0 < z)
    (reach : D * f * n^3 ≤ B * z^3 * t + n^5)
    (distance : c * n ≤ D * z)
    (small : 2*z*n ≤ c*f) :
    c*f*n^4 ≤ 2 * B * z^4 * t := by
  have h : c*f*n^4 ≤ B*z^4*t + z*n^5 := by
    have h₁ := Nat.mul_le_mul_right (f*n^3) distance
    have h₂ := Nat.mul_le_mul_left z reach
    rw [Nat.mul_add] at h₂
    rw [Nat.pow_succ n 3, Nat.pow_succ z 3]
    simp only [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] at h₁ h₂ ⊢
    exact Nat.le_trans h₁ h₂
  have h₃ : 2 * (z * n^5) ≤ c * f * n^4 := by
    rw [Nat.pow_succ n 4, Nat.mul_comm (n^4) n]
    simpa only [Nat.mul_assoc] using
      Nat.mul_le_mul_right (n^4) small
  rw [Nat.mul_assoc 2, Nat.mul_assoc 2]
  omega

section Wave

/-! T58. Write x_i = ψ_i z_i. The weighted bond square becomes
    ψ_i ψ_j (z_i - z_j)². This removes division and all square roots.
    P represents the unit field after clearing scales. -/
variable {V : Type}

def field (P d : Int) (v : V → Int) (i : V) := P - d*v i

def physical (ψ z : V → Int) (i : V) := ψ i * z i

def probe (ψ z : V → Int) (i : V) := ψ i * z i * z i

def weighted (ψ z : V → Int) (e : V × V) : Int :=
  ψ e.1 * ψ e.2 * (grad z e * grad z e)

theorem bondSquare (ψ z : V → Int) (e : V × V) :
    weighted ψ z e = grad (physical ψ z) e * grad (physical ψ z) e -
      grad ψ e * grad (probe ψ z) e := by
  simp only [weighted, grad, physical, probe, Int.sub_mul, Int.mul_sub,
    Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem bondSum (E : List (V × V)) (P d : Int) (v z : V → Int) :
    let ψ := field P d v
    let x := physical ψ z
    (E.map (weighted ψ z)).sum = dot E (grad x) (grad x) +
      d * dot E (grad v) (grad (probe ψ z)) := by
  intro ψ x
  induction E with
  | nil => simp [dot]
  | cons e es ih =>
    have edge : grad ψ e = -(d * grad v e) := by
      simp only [ψ, field, grad, Int.mul_sub]
      omega
    simp only [dot, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih, bondSquare, edge, Int.neg_mul, Int.mul_assoc, Int.mul_add]
    unfold x
    omega

theorem siteSum (X : List V) (P d : Int) (v z : V → Int) :
    let ψ := field P d v
    let x := physical ψ z
    P * (X.map (probe ψ z)).sum = dot X x x + d * dot X v (probe ψ z) := by
  intro ψ x
  induction X with
  | nil => simp [dot]
  | cons i xs ih =>
    have h : P = ψ i + d*v i := by simp [ψ, field]
    have term : P * probe ψ z i = x i * x i + d * (v i * probe ψ z i) := by
      rw [h, Int.add_mul]
      simp only [x, physical, probe, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
    simp only [dot, List.map_cons, List.sum_cons] at ih ⊢
    rw [Int.mul_add, ih, term, Int.mul_add d]
    omega

/-- With L v = k ψ in weak form, the finite quadratic form is a sum
    of local squares when Ω, J, P and ψ are positive. The identity
    itself holds without sign restrictions. -/
theorem graphFactor {X : List V} {E : List (V × V)} {Ω J P d : Int}
    {v k : V → Int} (z : V → Int)
    (solve : ∀ t, form X E Ω J v t =
      dot X (fun i => k i * field P d v i) t) :
    let ψ := field P d v
    let x := physical ψ z
    form X E Ω J x x + d * dot X (fun i => k i * x i) x =
      Ω * (P * (X.map (probe ψ z)).sum) + J * (E.map (weighted ψ z)).sum := by
  intro ψ x
  have source : dot X (fun i => k i * x i) x =
      dot X (fun i => k i * ψ i) (probe ψ z) := by
    simp only [dot, x, physical, probe, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  have vol := siteSum X P d v z
  have edge := bondSum E P d v z
  change P * (X.map (probe ψ z)).sum = dot X x x + d * dot X v (probe ψ z) at vol
  change (E.map (weighted ψ z)).sum = dot E (grad x) (grad x) +
    d * dot E (grad v) (grad (probe ψ z)) at edge
  have H : dot X (fun i => k i * ψ i) (probe ψ z) = form X E Ω J v (probe ψ z) :=
    (solve _).symm
  rw [source, H, vol, edge]
  simp only [form, Int.mul_add, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]
  omega

/-- Two oscillator half-energies and the filled negative partner.
    With a rescaled partner n/m, the residual is proportional to m-n. -/
theorem pairedResidual (m n : Int) (freq : List Int) :
    (freq.map fun w => m*w + m*w - 2*(n*w)).sum = 2*((m-n)*freq.sum) := by
  induction freq with
  | nil => simp
  | cons w ws ih =>
    rw [List.map_cons, List.sum_cons, List.sum_cons, ih, Int.mul_add (m-n),
      Int.mul_add 2, Int.sub_mul m n w, Int.mul_sub]
    omega

end Wave

#print axioms factor
#print axioms sameIntensity
#print axioms surfaceSelection
#print axioms squaredBudget
#print axioms dotSub
#print axioms dotNonneg
#print axioms dotZero
#print axioms formSub
#print axioms exterior
#print axioms prepTime
#print axioms bondSquare
#print axioms bondSum
#print axioms siteSum
#print axioms graphFactor
#print axioms pairedResidual

end ObserverGravity.SurfaceReader
