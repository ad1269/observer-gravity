import Std

/-!
P01. Exact ambiguity of a reduced classical record. A,D are visible bits
and P,Q are conserved signs. Dynamics within the integer shell preserve
K = cost w A + cost v D + level. No claim about a quantum implementation.
-/
namespace ObserverGravity.Ladder

def cost (w : Int) (a : Bool) : Int := if a then w else 0
def signed (g : Int) (p : Bool) : Int := if p then g else -g
def radius (L j : Int) := min j (L - j)
def room (L j : Int) (a : Bool) := if a then L - j else j
def tight (L j : Int) := decide (L - j < j)

/-- Both (1,b,ℓ) and (0,b,ℓ+w) occur on shell k, for positive w. -/
def CanFlip (w v L k : Int) : Prop :=
  ∃ (b : Bool) (ℓ : Int), 0 ≤ ℓ ∧ ℓ ≤ L ∧ 0 ≤ ℓ + w ∧ ℓ + w ≤ L ∧
    k = cost v b + ℓ + w

variable {w v L j g h : Int}

theorem directFlip (hw : 0 < w) (hj : 0 ≤ j) (hL : j ≤ L)
    (a d : Bool) (fits : w ≤ room L j a) :
    CanFlip w v L (cost w a + cost v d + j) := by
  cases a
  · refine ⟨d, j - w, ?_⟩
    simp [cost, room] at fits ⊢
    omega
  · refine ⟨d, j, ?_⟩
    simp [cost, room] at fits ⊢
    omega

/-- With both bits at the tight end, even changing the other bit anywhere
on the shell cannot evade the smaller of the two ladder margins. -/
theorem tightShell (hv : 0 < v)
    (flip : CanFlip w v L (cost w (tight L j) + cost v (tight L j) + j)) :
    w ≤ radius L j := by
  obtain ⟨b, ℓ, hl, _, _, hu, hk⟩ := flip
  unfold radius
  by_cases ht : L - j < j <;> cases b <;>
    simp [cost, tight, ht] at hk <;> omega

/-- This also allows a reachable subset of the shell as long as every
direct flip reveals the sign and disclosure requires some shell flip. -/
structure Test (w v L j : Int) where
  shows : Bool → Bool → Prop
  direct : ∀ a d, w ≤ room L j a → shows a d
  sound : ∀ a d, shows a d → CanFlip w v L (cost w a + cost v d + j)

def shellTest {v : Int} (hw : 0 < w) (hj : 0 ≤ j) (hL : j ≤ L) : Test w v L j where
  shows a d := CanFlip w v L (cost w a + cost v d + j)
  direct := directFlip hw hj hL
  sound _ _ h := h

structure State where
  a : Bool
  d : Bool
  p : Bool
  q : Bool

def energy (w v g h : Int) (x : State) :=
  cost w x.a + cost v x.d + signed g x.p + signed h x.q

def Same (A : Test w v L j) (D : Test v w L j) (x y : State) : Prop :=
  x.a = y.a ∧ x.d = y.d ∧
  (A.shows x.a x.d → x.p = y.p) ∧ (D.shows x.d x.a → x.q = y.q)

def hidden (w g L j : Int) : Int := if radius L j < w then g else 0

theorem signBound (A : Test w v L j) (hg : 0 < g) {a d p q : Bool}
    (agree : A.shows a d → p = q) :
    signed g p - signed g q ≤ 2 * hidden w g L j := by
  by_cases hm : radius L j < w
  · cases p <;> cases q <;> simp [signed, hidden, hm] <;> omega
  · have fit : w ≤ room L j a := by
      unfold radius at hm
      cases a <;> simp [room] <;> omega
    rw [agree (A.direct a d fit)]
    simp [hidden, hm]

def rival (w L j : Int) := decide (w ≤ radius L j)

theorem signMatch (A : Test w v L j) (hv : 0 < v)
    (showing : A.shows (tight L j) (tight L j)) :
    true = rival w L j := by
  simp [rival, tightShell hv (A.sound _ _ showing)]

theorem signDiff (w g L j : Int) :
    signed g true - signed g (rival w L j) = 2 * hidden w g L j := by
  by_cases hw : w ≤ radius L j
  · simp [signed, rival, hidden, hw, Int.not_lt.mpr hw]
  · simp [signed, rival, hidden, hw, Int.lt_of_not_ge hw]
    omega

/-- Ordered differences suffice because the record fibers are symmetric. -/
def IsGap (A : Test w v L j) (D : Test v w L j) (g h gap : Int) : Prop :=
  (∀ x y, Same A D x y → energy w v g h x - energy w v g h y ≤ gap) ∧
  (∃ x y, Same A D x y ∧ energy w v g h x - energy w v g h y = gap)

/-- The witnesses use the same tight endpoint for both bits. -/
theorem exactGap (A : Test w v L j) (D : Test v w L j)
    (hw : 0 < w) (hv : 0 < v) (hg : 0 < g) (hh : 0 < h) :
    IsGap A D g h (2 * (hidden w g L j + hidden v h L j)) := by
  constructor
  · intro x y heq
    obtain ⟨ha, hd, hp, hq⟩ := heq
    have bp := signBound A hg hp
    have bq := signBound D hh hq
    unfold energy
    rw [ha, hd]
    omega
  · let z := tight L j
    refine ⟨⟨z,z,true,true⟩, ⟨z,z,rival w L j,rival v L j⟩,
      ⟨rfl,rfl,signMatch A hv,signMatch D hw⟩, ?_⟩
    simp only [energy]
    have hp := signDiff w g L j
    have hq := signDiff v h L j
    omega

theorem exactShellGap (hw : 0 < w) (hv : 0 < v) (hg : 0 < g) (hh : 0 < h)
    (hj : 0 ≤ j) (hL : j ≤ L) :
    IsGap (shellTest hw hj hL) (shellTest hv hj hL) g h
      (2 * (hidden w g L j + hidden v h L j)) :=
  exactGap _ _ hw hv hg hh

#print axioms directFlip
#print axioms tightShell
#print axioms signBound
#print axioms signMatch
#print axioms signDiff
#print axioms exactGap
#print axioms exactShellGap

end ObserverGravity.Ladder
