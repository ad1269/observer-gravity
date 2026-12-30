import Std

/-!
Serial observation with positive integer times. A step transports a record
and allows a fresh continuation at its destination. The model assumes
this composition law, reciprocity and reachability. It does not derive
them from unitary dynamics. Step multiplicity and the vertex set can be
infinite. Rational timings on a common grid use the grid tick as unit.
-/
namespace ObserverGravity.Relay

variable {V : Type} {x y z : V} {t k : Nat}

structure Network (V : Type) where
  step : V → V → Nat → Prop
  positive : ∀ {x y n}, step x y n → 0 < n
  reverse : ∀ {x y n}, step x y n → step y x n

/-- Exactly the costs of finite serial protocols, including the empty one. -/
inductive Walk (G : Network V) : V → V → Nat → Prop
  | stay (x) : Walk G x x 0
  | cons {x y z t k} : G.step x y t → Walk G y z k → Walk G x z (t + k)

variable {G : Network V}

theorem Walk.one (h : G.step x y t) : Walk G x y t :=
  .cons h (.stay y)

theorem Walk.append (p : Walk G x y t) (q : Walk G y z k) :
    Walk G x z (t + k) := by
  induction p with
  | stay => simpa using q
  | cons h _ ih =>
    rw [Nat.add_assoc]
    exact .cons h (ih q)

theorem Walk.reverse (p : Walk G x y t) : Walk G y x t := by
  induction p with
  | stay => exact .stay _
  | cons h _ ih =>
    rw [Nat.add_comm]
    exact ih.append (.one (G.reverse h))

theorem Walk.zero (p : Walk G x y t) (h : t = 0) : x = y := by
  cases p with
  | stay => rfl
  | cons e _ =>
    have := G.positive e
    omega

/-- A common step has the same endpoints and duration in both menus.
Parallel physical implementations of such a step are interchangeable. -/
def Network.common (G H : Network V) : Network V where
  step u v n := G.step u v n ∧ H.step u v n
  positive h := G.positive h.1
  reverse h := ⟨G.reverse h.1, H.reverse h.2⟩

/-- A perturbation from G to H may raise times or remove steps. -/
def Network.noFaster (G H : Network V) : Prop :=
  ∀ u v n, H.step u v n → ∃ m, m ≤ n ∧ G.step u v m

variable {H : Network V}

theorem Walk.before (p : Walk (G.common H) x y t) : Walk G x y t := by
  induction p with
  | stay => exact .stay _
  | cons e _ ih => exact .cons e.1 ih

theorem Walk.after (p : Walk (G.common H) x y t) : Walk H x y t := by
  induction p with
  | stay => exact .stay _
  | cons e _ ih => exact .cons e.2 ih

theorem Walk.common_or_cheaper (h : G.noFaster H) (p : Walk H x y t) :
    Walk (G.common H) x y t ∨ ∃ m, m < t ∧ Walk G x y m := by
  induction p with
  | stay => exact .inl (.stay _)
  | @cons u v w n k e _ ih =>
    obtain ⟨m, le, em⟩ := h u v n e
    rcases ih with tail | ⟨j, lt, q⟩
    · by_cases eq : m = n
      · subst m
        exact .inl (.cons ⟨em, e⟩ tail)
      · exact .inr ⟨m + k, by omega, .cons em tail.before⟩
    · exact .inr ⟨m + j, by omega, .cons em q⟩

structure Space (V : Type) extends Network V where
  connected : ∀ x y, ∃ n, Walk toNetwork x y n

private theorem least {P : Nat → Prop} {n : Nat} (h : P n) :
    ∃ m, P m ∧ ∀ k, P k → m ≤ k := by
  classical
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases smaller : ∃ k, k < n ∧ P k
    · obtain ⟨k, lt, hk⟩ := smaller
      exact ih k lt hk
    · exact ⟨n, h, fun k hk => Nat.le_of_not_gt (fun lt => smaller ⟨k, lt, hk⟩)⟩

namespace Space

variable (A B : Space V)

private theorem minimum (x y : V) :
    ∃ m, Walk A.toNetwork x y m ∧ ∀ k, Walk A.toNetwork x y k → m ≤ k := by
  obtain ⟨_, h⟩ := A.connected x y
  exact least h

noncomputable def dist (x y : V) : Nat := Classical.choose (A.minimum x y)

theorem attained (x y : V) : Walk A.toNetwork x y (A.dist x y) :=
  (Classical.choose_spec (A.minimum x y)).1

theorem optimal (p : Walk A.toNetwork x y t) : A.dist x y ≤ t :=
  (Classical.choose_spec (A.minimum x y)).2 t p

theorem zero_iff : A.dist x y = 0 ↔ x = y := by
  constructor
  · exact (A.attained x y).zero
  · rintro rfl
    exact Nat.eq_zero_of_le_zero (A.optimal (.stay x))

theorem symmetric (x y : V) : A.dist x y = A.dist y x :=
  Nat.le_antisymm (A.optimal (A.attained y x).reverse) (A.optimal (A.attained x y).reverse)

theorem triangle (x y z : V) : A.dist x z ≤ A.dist x y + A.dist y z :=
  A.optimal ((A.attained x y).append (A.attained y z))

/-- A potential gives a certified lower bound using only single steps. -/
def Potential (f : V → Nat) : Prop :=
  ∀ u v n, A.step u v n → f v ≤ f u + n

theorem lower {f : V → Nat} (hf : A.Potential f) (x y : V) :
    f y ≤ f x + A.dist x y := by
  suffices ∀ {u v n}, Walk A.toNetwork u v n → f v ≤ f u + n from
    this (A.attained x y)
  intro u v n p
  induction p with
  | stay => exact Nat.le_refl _
  | cons e _ ih =>
    have := hf _ _ _ e
    omega

/-- A matching protocol and potential certify the exact answer.
Conversely, the distance from the starting point is always a witness. -/
theorem certificate_iff :
    A.dist x y = t ↔ Walk A.toNetwork x y t ∧
      ∃ f, A.Potential f ∧ f x = 0 ∧ f y = t := by
  constructor
  · rintro rfl
    refine ⟨A.attained x y, A.dist x, ?_, A.zero_iff.mpr rfl, rfl⟩
    intro u v n e
    exact Nat.le_trans (A.triangle x u v)
      (Nat.add_le_add_left (A.optimal (.one e)) _)
  · rintro ⟨p, f, hf, hx, hy⟩
    apply Nat.le_antisymm (A.optimal p)
    simpa only [hy, hx, Nat.zero_add] using A.lower hf x y

/-- Calibrate two sets of costs with integer multipliers. A step of B
may be replaced by a multistep route in A. The observers need not have
the same steps or use the same minimizing route. -/
theorem comparison_iff (a b : Nat) :
    (∀ x y, a * A.dist x y ≤ b * B.dist x y) ↔
    (∀ u v n, B.step u v n → a * A.dist u v ≤ b * n) := by
  constructor
  · intro h u v n e
    exact Nat.le_trans (h u v) (Nat.mul_le_mul_left b (B.optimal (.one e)))
  · intro h x y
    suffices ∀ {u v n}, Walk B.toNetwork u v n → a * A.dist u v ≤ b * n from
      this (B.attained x y)
    intro u v n p
    induction p with
    | stay => simp [A.zero_iff.mpr rfl]
    | cons e _ ih =>
      apply Nat.le_trans (Nat.mul_le_mul_left a (A.triangle _ _ _))
      rw [Nat.mul_add, Nat.mul_add]
      exact Nat.add_le_add (h _ _ _ e) ih

/-- Exact two-sided distortion test. For q positive the interval of
allowed ratios of B to A is [lo/q, hi/q] away from the diagonal. -/
theorem sandwich_iff (lo q hi : Nat) :
    (∀ x y, lo * A.dist x y ≤ q * B.dist x y ∧ q * B.dist x y ≤ hi * A.dist x y) ↔
    (∀ u v n, B.step u v n → lo * A.dist u v ≤ q * n) ∧
    (∀ u v n, A.step u v n → q * B.dist u v ≤ hi * n) := by
  rw [← A.comparison_iff B, ← B.comparison_iff A]
  exact ⟨fun h => ⟨fun x y => (h x y).1, fun x y => (h x y).2⟩,
    fun ⟨l, r⟩ x y => ⟨l x y, r x y⟩⟩

/-- A time increase is invisible to a pair precisely when an old
minimizer survives. This allows ties and changes of optimal route. -/
theorem unchanged_iff (h : A.toNetwork.noFaster B.toNetwork) :
    A.dist x y = B.dist x y ↔
    Walk (A.toNetwork.common B.toNetwork) x y (A.dist x y) := by
  have test := (B.attained x y).common_or_cheaper h
  constructor
  · intro eq
    rw [eq]
    rcases test with p | ⟨m, lt, q⟩
    · exact p
    · have := A.optimal q
      omega
  · intro p
    apply Nat.le_antisymm _ (B.optimal p.after)
    rcases test with q | ⟨m, lt, q⟩
    · exact A.optimal q.before
    · exact Nat.le_trans (A.optimal q) (Nat.le_of_lt lt)

#print axioms attained
#print axioms optimal
#print axioms zero_iff
#print axioms symmetric
#print axioms triangle
#print axioms lower
#print axioms certificate_iff
#print axioms comparison_iff
#print axioms sandwich_iff
#print axioms unchanged_iff

end Space
end ObserverGravity.Relay
