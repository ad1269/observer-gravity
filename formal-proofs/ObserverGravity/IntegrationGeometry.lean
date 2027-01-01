import Std

/-! T106. Arithmetic of normalized directional cuts and the graph step
from crossings to reachability. The probabilistic and metric premises
are in the note. C is the global connection budget, D a denominator. -/
namespace ObserverGravity.IntegrationGeometry

/-- P/D is the reported raw score. M and m are the normalizers for
the winning partition and the comparison cut. L/D bounds the latter's
loss, e counts available directed influences. -/
theorem inverseCut (P D L M m e C : Nat)
    (win : P*m ≤ L*M) (limited : L ≤ e*D) (budget : M ≤ C) :
    P*m ≤ e*D*C :=
  Nat.le_trans win (Nat.mul_le_mul limited budget)

theorem positiveCut (P D m e C : Nat) (hp : 0 < P) (hm : 0 < m)
    (cut : P*m ≤ e*D*C) : 0 < e := by
  have h := Nat.lt_of_lt_of_le (Nat.mul_pos hp hm) cut
  by_cases he : 0 < e
  · exact he
  have hz : e = 0 := by omega
  simp [hz] at h

theorem saturated (D m e C : Nat) (hd : 0 < D) (hc : 0 < C)
    (cut : C*D*m ≤ e*D*C) (bound : e ≤ m) : e = m := by
  have aux : m * (D*C) ≤ e * (D*C) := by
    simpa only [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using cut
  exact Nat.le_antisymm bound (Nat.le_of_mul_le_mul_right aux (Nat.mul_pos hd hc))

inductive Reach {V : Type} (E : V → V → Prop) (start : V) : V → Prop
  | here : Reach E start start
  | step {u v : V} : Reach E start u → E u v → Reach E start v

/-- An actual directed edge must leave each nonempty proper set. -/
theorem connected {V : Type} (E : V → V → Prop)
    (outward : ∀ S : V → Prop, (∃ x, S x) → (∃ y, ¬S y) →
        ∃ i j, S i ∧ ¬S j ∧ E i j)
    (x y : V) : Reach E x y := by
  apply Classical.byContradiction
  intro missing
  obtain ⟨i,j,hi,hj,edge⟩ := outward (Reach E x) ⟨x,.here⟩ ⟨y,missing⟩
  exact hj (.step hi edge)

def tri : Nat → Nat
  | 0 => 0
  | q+1 => tri q + (q+1)

theorem twiceTri (q : Nat) : 2*tri q = q*(q+1) := by
  induction q with
  | zero => rfl
  | succ q ih =>
    rw [tri, Nat.mul_add, ih]
    simp only [Nat.mul_add, Nat.add_mul, Nat.one_mul, Nat.mul_one]
    omega

/-- For a balanced nonempty split into a and b, a+b = N. -/
theorem balanced (a b : Nat) (ha : 0 < a) (hb : b = a ∨ b = a+1) :
    (a+b)*(a+b-1) < 4*(a*b) := by
  have pred : a+b-1+1 = a+b := by omega
  have eq : (a+b)*(a+b-1) + (a+b) = (a+b)*(a+b) := by
    calc
      _ = (a+b)*(a+b-1+1) := by rw [Nat.mul_add, Nat.mul_one]
      _ = _ := by rw [pred]
  rcases hb with h|h <;> subst b <;>
    simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one] at eq ⊢ <;> omega

/-- Strict bound P/D < 2q(q+1) at nonzero range. When e=0,
positiveCut already rules out positive score. -/
theorem lineBound (P D e a b q : Nat)
    (ha : 0 < a) (hb : b = a ∨ b = a+1)
    (hd : 0 < D) (hq : 0 < q)
    (cut : P*(a*b) ≤ e*D*((a+b)*(a+b-1))) (limited : e ≤ tri q) :
    P < 2*(q*(q+1))*D := by
  have ht : 0 < tri q := by cases q <;> simp [tri] at * <;> omega
  have hs := Nat.lt_of_le_of_lt cut
    (Nat.mul_lt_mul_of_le_of_lt (Nat.mul_le_mul_right D limited)
      (balanced a b ha hb) (Nat.mul_pos ht hd))
  have hu : P*(a*b) < 2*(q*(q+1))*D*(a*b) := by
    rw [← twiceTri, ← Nat.mul_assoc 2 2, show (2 : Nat) * 2 = 4 from rfl]
    simpa only [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using hs
  exact Nat.lt_of_mul_lt_mul_right hu

/-- Any list of integer-scaled optical gaps bounded
per link gives the stated total travel budget. -/
theorem gapBudget (gaps : List Nat) (tick : Nat) (h : ∀ x ∈ gaps, x ≤ tick) :
    gaps.sum ≤ gaps.length * tick := by
  induction gaps with
  | nil => simp
  | cons x xs ih =>
    have hx := h x (by simp)
    have hs := ih (fun y hy => h y (by simp [hy]))
    simp only [List.sum_cons, List.length_cons, Nat.succ_mul]
    omega

/-- Three sequential conditional flips, in place. -/
abbrev Triple := Bool × Bool × Bool

def gate (x : Triple) : Triple :=
  let (a,b,c) := x
  let d := xor a (b && c)
  let e := xor b (d && c)
  (d, e, xor c (d && e))

def bit (x : Triple) (i : Fin 3) : Bool :=
  if i = 0 then x.1 else if i = 1 then x.2.1 else x.2.2

def flip (x : Triple) (i : Fin 3) : Triple :=
  (xor x.1 (i == 0), xor x.2.1 (i == 1), xor x.2.2 (i == 2))

theorem fullSupport :
    ∀ i j : Fin 3, i ≠ j → ∃ a b c : Bool,
      bit (gate (a,b,c)) j ≠ bit (gate (flip (a,b,c) i)) j := by
  decide +kernel

/-- Replacing the first input on its outward cut at 000 leaves both
other outputs at their intact values for every realization of the noise. -/
theorem dormantAtZero :
    gate (false,false,false) = (false,false,false) ∧
    ∀ a : Bool, (gate (a,false,false)).2 = (false,false) := by
  decide +kernel

#print axioms fullSupport
#print axioms dormantAtZero
#print axioms inverseCut
#print axioms positiveCut
#print axioms saturated
#print axioms connected
#print axioms twiceTri
#print axioms balanced
#print axioms lineBound
#print axioms gapBudget
end ObserverGravity.IntegrationGeometry
