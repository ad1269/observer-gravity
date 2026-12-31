import Std

/-!
Relational wave echo. The rule takes only incoming contacts, a driven
port and the current and previous fields. A distance and shortest-walk
count certificate enters the proof alone. Residues are represented by
integers. A nonzero live lane uses a unit pulse. The other lane can be
kept at zero. No measurement, Hamiltonian or history state is encoded here.
-/
namespace ObserverGravity.RelationalEcho

variable {V : Type}

/-- One modular update, with any function of the current fields.
The index type can include all vertices, lanes and stages. -/
def step (m : Int) (f : (V → Int) → V → Int) (u : (V → Int) × (V → Int)) :=
  (u.2, fun v => (f u.2 v - u.1 v) % m)

def back (m : Int) (f : (V → Int) → V → Int) (u : (V → Int) × (V → Int)) :=
  (fun v => (f u.1 v - u.2 v) % m, u.1)

theorem reversible (m : Int) (f : (V → Int) → V → Int)
    (u : (V → Int) × (V → Int))
    (h₁ : ∀ v, u.1 v % m = u.1 v) (h₂ : ∀ v, u.2 v % m = u.2 v) :
    back m f (step m f u) = u ∧ step m f (back m f u) = u := by
  have cancel (x y : Int) : (x - (x - y) % m) % m = y % m := by
    rw [Int.sub_emod_emod, show x - (x - y) = y by omega]
  exact ⟨Prod.ext (funext fun v => (cancel (f u.2 v) _).trans (h₁ v)) rfl,
    Prod.ext rfl (funext fun v => (cancel (f u.1 v) _).trans (h₂ v))⟩

/-- A rooted shortest-walk certificate. For undirected graphs the two
orientations have the same count by path reversal (outside this file). -/
structure Chart (adj : V → List V) (root : V) where
  d : V → Nat
  n : V → Int
  origin : ∀ v, d v = 0 ↔ v = root
  start : n root = 1
  near : ∀ v w, w ∈ adj v → d v ≤ d w + 1
  count : ∀ v, v ≠ root →
    n v = ((adj v).map fun w => if d w + 1 = d v then n w else 0).sum

def Leading (m : Int) (f : Nat → Int) (t : Nat) (a : Int) : Prop :=
  ∀ k, k ≤ t → f k = if k = t then a % m else 0

def First (f : Nat → Int) (t : Nat) : Prop :=
  (∀ k, k < t → f k = 0) ∧ f t ≠ 0

def prev (u : Nat → V → Int) : Nat → V → Int
  | 0 => fun _ => 0
  | k+1 => u k

def delay (f : Nat → Int) : Nat → Int
  | 0 => 0
  | k+1 => f k

variable [DecidableEq V]

/-- Zero past, with the external or relayed drive injected at root.
The initial drive includes the launch if it occurs at index zero. -/
structure Wave (adj : V → List V) (root : V) (m : Int)
    (f : Nat → Int) (u : Nat → V → Int) : Prop where
  init : ∀ v, u 0 v = if v = root then f 0 % m else 0
  next : ∀ k v, u (k+1) v = (((adj v).map (u k)).sum +
    (if v = root then f (k+1) else 0) - prev u k v) % m

variable {adj : V → List V} {root : V} {m : Int} {f : Nat → Int}
  {u : Nat → V → Int} {t : Nat} {a : Int}

/-- The recurrence has a realization for every driving sequence.
A one-port drive enters the reversible second-order update. -/
theorem realize (contacts : V → List V) (source : V) (M : Int)
    (signal : Nat → Int) : ∃ x, Wave contacts source M signal x := by
  let seed : (V → Int) × (V → Int) :=
    (fun _ => 0, fun w => if w = source then signal 0 % M else 0)
  let force (k : Nat) (field : V → Int) (v : V) :=
    ((contacts v).map field).sum + (if v = source then signal (k+1) else 0)
  let pairs (k : Nat) : (V → Int) × (V → Int) := Nat.rec seed (fun i xy => step M (force i) xy) k
  let x := fun k => (pairs k).2
  refine ⟨x, fun _ => rfl, ?_⟩
  intro k v
  have prior : prev x k v = (pairs k).1 v := by cases k <;> rfl
  rw [prior]
  rfl

omit [DecidableEq V] in
private theorem scaled (vs : List V) (g h : V → Int) (b M : Int)
    (eq : ∀ w, w ∈ vs → g w = (h w * b) % M) :
    (vs.map g).sum % M = ((vs.map h).sum * b) % M := by
  induction vs with
  | nil => simp
  | cons x xs ih =>
    have rest := ih (fun w hw => eq w (List.mem_cons_of_mem _ hw))
    simp only [List.map_cons, List.sum_cons, Int.add_mul]
    rw [eq x (by simp), Int.emod_add_emod]
    rw [← Int.add_emod_emod (_ * b) (xs.map g).sum M, rest, Int.add_emod_emod]

omit [DecidableEq V] in
private theorem zeroSum (xs : List V) (g : V → Int)
    (eq : ∀ w, w ∈ xs → g w = 0) : (xs.map g).sum = 0 := by
  rw [List.map_congr_left (g := fun _ => (0 : Int)) eq]
  clear eq
  induction xs <;> simp_all

/-- No predecessor contributes before the front. At the front the
previous field vanishes, leaving precisely the shortest-walk sum. -/
theorem front (D : Chart adj root) (W : Wave adj root m f u)
    (drive : Leading m f t a) (v : V) :
    Leading m (fun k => u k v) (t + D.d v) (D.n v * a) := by
  intro k
  induction k using Nat.strongRecOn generalizing v with
  | ind k ih =>
    change ∀ i, i < k → ∀ w, i ≤ t + D.d w →
      u i w = if i = t + D.d w then D.n w * a % m else 0 at ih
    intro hk
    change u k v = _
    cases k with
    | zero =>
      rw [W.init]
      by_cases h : v = root
      · subst v
        simp [D.start, (D.origin root).mpr rfl, drive 0 (by omega)]
        split <;> simp_all
      · have hd := mt (D.origin v).mp h
        simp [h, show 0 ≠ t + D.d v by omega]
    | succ j =>
      have past : prev u j v = 0 := by
        cases j with
        | zero => rfl
        | succ i =>
          exact (ih i (by omega) v (by omega)).trans (if_neg (by omega))
      rw [W.next, past, Int.sub_zero]
      by_cases atFront : j + 1 = t + D.d v
      · rw [if_pos atFront]
        by_cases h : v = root
        · subst v
          have hd := (D.origin root).mpr rfl
          have js : j+1 = t := by omega
          have early (w : V) (_ : w ∈ adj root) : u j w = 0 :=
            (ih j (by omega) w (by omega)).trans (if_neg (by omega))
          rw [if_pos rfl, zeroSum _ _ early, Int.zero_add, js,
            drive t (by omega), if_pos rfl, Int.emod_emod, D.start, Int.one_mul]
        · rw [if_neg h, Int.add_zero, D.count v h]
          apply scaled
          intro w hw
          have near := D.near v w hw
          rw [ih j (by omega) w (by omega)]
          by_cases pre : D.d w + 1 = D.d v
          · rw [if_pos pre, if_pos (by omega)]
          · rw [if_neg pre, if_neg (by omega), Int.zero_mul, Int.zero_emod]
      · rw [if_neg atFront]
        have zero (w : V) (hw : w ∈ adj v) : u j w = 0 := by
          have near := D.near v w hw
          exact (ih j (by omega) w (by omega)).trans (if_neg (by omega))
        rw [zeroSum _ _ zero, Int.zero_add]
        by_cases h : v = root
        · subst v
          have hd := (D.origin root).mpr rfl
          rw [if_pos rfl, drive (j+1) (by omega), if_neg (by omega), Int.zero_emod]
        · rw [if_neg h, Int.zero_emod]

omit [DecidableEq V] in
theorem relay (h : Leading m f t a) : Leading m (delay f) (t+1) a := by
  intro k hk
  cases k with
  | zero => simp [delay]
  | succ k => simpa [delay] using h k (by omega)

theorem detected (h : Leading m f t a) (pos : 0 < a) (bound : a < m) :
    First f t := by
  constructor
  · exact fun k hk => (h k (by omega)).trans (if_neg (by omega))
  · rw [h t (by omega), if_pos rfl, Int.emod_eq_of_lt (by omega) bound]
    omega

def pulse (m : Int) (k : Nat) : Int := if k = 0 then 1 % m else 0

/-- Three stages use the same contacts. Drive Y one update after X
at B, then drive Z one update after Y at A. Only the leading pulse
is constrained. Later reflections and cancellations are unrestricted. -/
theorem echo {A B : V} (aRoot : Chart adj A) (bRoot : Chart adj B)
    {d : Nat} {N : Int}
    (da : aRoot.d B = d) (db : bRoot.d A = d)
    (na : aRoot.n B = N) (nb : bRoot.n A = N)
    {X Y Z : Nat → V → Int}
    (wx : Wave adj A m (pulse m) X)
    (wy : Wave adj B m (delay fun k => X k B) Y)
    (wz : Wave adj A m (delay fun k => Y k A) Z) :
    Leading m (fun k => X k B) d N ∧
    Leading m (fun k => Y k A) (2*d+1) (N*N) ∧
    Leading m (fun k => Z k B) (3*d+2) (N*(N*N)) := by
  have hp : Leading m (pulse m) 0 1 := fun _ _ => rfl
  have x := front aRoot wx hp B
  rw [da, na, Nat.zero_add, Int.mul_one] at x
  have y := front bRoot wy (relay x) A
  rw [db, nb, show d+1+d = 2*d+1 by omega] at y
  have z := front aRoot wz (relay y) B
  rw [da, na, show 2*d+1+1+d = 3*d+2 by omega] at z
  exact ⟨x,y,z⟩

/-- A non-prime modulus suffices. Only the leading coefficients
need be nonzero, regardless of the size of the later walk counts. -/
theorem live {N : Int} {d : Nat} {x y z : Nat → Int}
    (hx : Leading m x d N) (hy : Leading m y (2*d+1) (N*N))
    (hz : Leading m z (3*d+2) (N*(N*N)))
    (pos : 0 < N) (bound : N*(N*N) < m) :
    First x d ∧ First y (2*d+1) ∧ First z (3*d+2) := by
  have pos2 := Int.mul_pos pos pos
  have le (v : Int) (hv : 0 < v) : v ≤ N*v := by
    simpa using Int.mul_le_mul_of_nonneg_right (show 1 ≤ N by omega)
      (show 0 ≤ v by omega)
  have lo := le N pos
  have hi := le (N*N) pos2
  exact ⟨detected hx pos (by omega), detected hy pos2 (by omega),
    detected hz (Int.mul_pos pos pos2) bound⟩

/-- Local differences remove additive offsets. The formulas assume
a common increment per update and no counter wrap. -/
theorem decode (d startA startB : Nat) :
    (startA + (2*d+1) - startA - 1)/2 = d ∧
    (startB + (3*d+2) - (startB+d) - 2)/2 = d := by
  omega

#print axioms reversible
#print axioms realize
#print axioms front
#print axioms relay
#print axioms detected
#print axioms echo
#print axioms live
#print axioms decode

/-! Reducing the alphabet to two values with a nonlinear recurrence.
The control is a disjunction, applied by XOR to the previous bit. -/
namespace Binary

structure Layers (contacts : V → List V) (source : V) where
  d : V → Nat
  origin : ∀ v, d v = 0 ↔ v = source
  near : ∀ v w, w ∈ contacts v → d v ≤ d w + 1
  parent : ∀ v, v ≠ source → ∃ w, w ∈ contacts v ∧ d w + 1 = d v

def earlier (x : Nat → V → Bool) : Nat → V → Bool
  | 0 => fun _ => false
  | k+1 => x k

def oneLater (signal : Nat → Bool) : Nat → Bool
  | 0 => false
  | k+1 => signal k

structure Signal (contacts : V → List V) (source : V)
    (f : Nat → Bool) (x : Nat → V → Bool) : Prop where
  init : ∀ v, x 0 v = if v = source then f 0 else false
  next : ∀ k v, x (k+1) v = (earlier x k v ^^
    ((contacts v).any (x k) || (if v = source then f (k+1) else false)))

def Hit (signal : Nat → Bool) (time : Nat) : Prop :=
  ∀ k, k ≤ time → (signal k = true ↔ k = time)

/-- The inverse uses the same disjunction on the retained slice. -/
theorem cancel (old control : Bool) : ((old ^^ control) ^^ control) = old := by
  cases old <;> cases control <;> rfl

theorem existsSignal (contacts : V → List V) (source : V) (f : Nat → Bool) :
    ∃ x, Signal contacts source f x := by
  let seed : (V → Bool) × (V → Bool) :=
    (fun _ => false, fun v => if v = source then f 0 else false)
  let pairs (k : Nat) : (V → Bool) × (V → Bool) := Nat.rec seed (fun i xy =>
    (xy.2, fun v => xy.1 v ^^ ((contacts v).any xy.2 ||
      (if v = source then f (i+1) else false)))) k
  let x := fun j => (pairs j).2
  refine ⟨x, fun _ => rfl, ?_⟩
  intro k v
  have prior : earlier x k v = (pairs k).1 v := by cases k <;> rfl
  rw [prior]

theorem arrive {drive : Nat → Bool} {x : Nat → V → Bool} (D : Layers adj root)
    (S : Signal adj root drive x) (h : Hit drive t) (v : V) :
    Hit (fun k => x k v) (t + D.d v) := by
  intro k
  induction k using Nat.strongRecOn generalizing v with
  | ind k ih =>
    change ∀ i, i < k → ∀ w, i ≤ t + D.d w →
      (x i w = true ↔ i = t + D.d w) at ih
    intro hk
    change x k v = true ↔ _
    cases k with
    | zero =>
      rw [S.init]
      by_cases hv : v = root
      · rw [if_pos hv, (D.origin v).mpr hv, Nat.add_zero]
        exact h 0 (by omega)
      · have hd := mt (D.origin v).mp hv
        simp [hv, show 0 ≠ t + D.d v by omega]
    | succ j =>
      have past : earlier x j v = false := by
        cases j with
        | zero => rfl
        | succ i =>
          apply Bool.eq_false_iff.mpr
          intro eq
          have := (ih i (by omega) v (by omega)).mp eq
          omega
      rw [S.next, past, Bool.false_xor]
      by_cases hv : v = root
      · have hd := (D.origin v).mpr hv
        have quiet : (adj v).any (x j) = false := by
          apply List.any_eq_false.mpr
          intro w _ eq
          have := (ih j (by omega) w (by omega)).mp eq
          omega
        rw [if_pos hv, quiet, Bool.false_or, hd, Nat.add_zero]
        exact h _ (by omega)
      · rw [if_neg hv, Bool.or_false, List.any_eq_true]
        constructor
        · rintro ⟨w,hw,eq⟩
          have := D.near v w hw
          have := (ih j (by omega) w (by omega)).mp eq
          omega
        · intro eq
          obtain ⟨w,hw,hp⟩ := D.parent v hv
          exact ⟨w,hw,(ih j (by omega) w (by omega)).mpr (by omega)⟩

theorem lag {g : Nat → Bool} (h : Hit g t) : Hit (oneLater g) (t+1) := by
  intro k hk
  cases k with
  | zero => simp [oneLater]
  | succ k => simpa [oneLater] using h k (by omega)

theorem exchange {A B : V} (aRoot : Layers adj A) (bRoot : Layers adj B)
    {d : Nat} (da : aRoot.d B = d) (db : bRoot.d A = d)
    {X Y Z : Nat → V → Bool} {input : Nat → Bool} (start : input 0 = true)
    (wx : Signal adj A input X)
    (wy : Signal adj B (oneLater fun k => X k B) Y)
    (wz : Signal adj A (oneLater fun k => Y k A) Z) :
    Hit (fun k => X k B) d ∧
    Hit (fun k => Y k A) (2*d+1) ∧
    Hit (fun k => Z k B) (3*d+2) := by
  have launch : Hit input 0 := by
    intro k hk
    rw [show k = 0 by omega]
    simp [start]
  have x := arrive aRoot wx launch B
  rw [da, Nat.zero_add] at x
  have y := arrive bRoot wy (lag x) A
  rw [db, show d+1+d = 2*d+1 by omega] at y
  have z := arrive aRoot wz (lag y) B
  rw [da, show 2*d+1+1+d = 3*d+2 by omega] at z
  exact ⟨x,y,z⟩

#print axioms cancel
#print axioms existsSignal
#print axioms arrive
#print axioms lag
#print axioms exchange
end Binary
end ObserverGravity.RelationalEcho
