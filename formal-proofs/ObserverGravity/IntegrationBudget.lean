import Std

/-! T105. Reversible saturator, replacement test, part of the cycle MIP proof
and finite structure accounting. No assumption identifying a score with experience. -/
namespace ObserverGravity.IntegrationBudget
open Classical

abbrev Word (n : Nat) := Fin n → Bool
def flat {n : Nat} (b : Bool) : Word n := fun _ => b
def flip {n : Nat} (x : Word n) : Word n := fun i => !(x i)
noncomputable def gate {n : Nat} (x : Word n) : Word n :=
  if x = flat false ∨ x = flat true then x else flip x

variable {n : Nat}

theorem flipTwice (x : Word n) : flip (flip x) = x := by
  funext i
  simp [flip]

theorem reversible (x : Word n) : gate (gate x) = x := by
  have h0 : flip (flat (n:=n) false) = flat true := rfl
  have h1 : flip (flat (n:=n) true) = flat false := rfl
  by_cases h : x = flat false ∨ x = flat true
  · simp [gate, h]
  · have h' : ¬ (flip x = flat false ∨ flip x = flat true) := by
      rintro (hz|ho)
      · apply h
        right
        rw [← flipTwice x, hz, h0]
      · apply h
        left
        rw [← flipTwice x, ho, h1]
    simp only [gate, if_neg h, if_neg h', flipTwice]

/-- Each target keeps its own zero. Only the unperturbed assignment to
the other inputs preserves that target's selected output. -/
theorem targetZero (x : Word n) (i : Fin n) (own : x i = false) :
    gate x i = false ↔ x = flat false := by
  have hn : x ≠ flat true := by
    intro h
    rw [h] at own
    contradiction
  by_cases h : x = flat false <;> simp [gate, hn, h, flip, own, flat] at *

/-- Rows carry separate draws at different targets, including when a
single source is severed more than once. A replacement mask only allows
assignments supported off the diagonal. -/
theorem uniqueSuccessfulNoise (rows : Fin n → Word n)
    (diag : ∀ i, rows i i = false) :
    (∀ i, gate (rows i) i = false) ↔ rows = fun _ => flat false := by
  constructor
  · intro hall
    exact funext fun i => (targetZero _ i (diag i)).mp (hall i)
  · intro h i
    exact (targetZero _ i (diag i)).mpr (congrFun h i)

/-- Input-only and output-only runs that form h >= 2 uncut changes.
U,V are their masses, Q the sum of their individual squares.
The uncut cross term U*V strengthens the square penalty. -/
theorem uncutPenalty (h u v q : Nat) (hh : 2 ≤ h)
    (cs : u*u + v*v ≤ h*q) :
    (u+v)*(u+v) ≤ h*(q+u*v) := by
  have hp := Nat.mul_le_mul_right (u*v) hh
  rw [Nat.mul_add h, Nat.add_mul, Nat.mul_add u, Nat.mul_add v, Nat.mul_comm v u]
  omega

/-- The r=3, h=1 case after scaling Cauchy-Schwarz. -/
theorem onePair (a b c d : Int) :
    3*(a+b+c+d)*(a+b+c+d) ≤ 10*(a*a+b*b+a*b+c*c+d*d) := by
  have sq (x : Int) : 0 ≤ x*x := by
    by_cases h : 0 ≤ x
    · exact Int.mul_nonneg h h
    have hn : 0 ≤ -x := by omega
    simpa only [Int.neg_mul_neg] using Int.mul_nonneg hn hn
  have h₁ := sq (a-b)
  have h₂ := sq (c-d)
  have h₃ := sq ((a+b)+(a+b)+(a+b)-((c+d)+(c+d)))
  have three (x : Int) : 3*x = x+x+x := by omega
  have ten (x : Int) : 10*x = x+x+x+x+x+x+x+x+x+x := by omega
  rw [Int.mul_assoc 3, three, ten]
  simp only [Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_assoc,
    Int.mul_left_comm, Int.mul_comm] at *
  omega

/-- Cross multiplication after the directed-run bounds. The balanced
two-way cut achieves 2/(2b). The maximal raw value wins normalized ties. -/
theorem cycleWinner (r m b n2 : Nat) (pos : 1 ≤ r) (size : 16 ≤ n2)
    (half : n2 ≤ 4*b+1) (cap : m < 4*b)
    (one : r=1 → m ≤ b) (three : r=3 → 10*m ≤ 7*n2)
    (beatsBalanced : r*b ≤ m)
    (tie : r*b = m → 2 ≤ r) : r = 2 := by
  by_cases h : 4 ≤ r
  · have h' := Nat.mul_le_mul_right b h
    omega
  rcases (show r = 1 ∨ r = 2 ∨ r = 3 by omega) with h1|h2|h3
  · subst r
    have lo := one rfl
    rw [Nat.one_mul] at beatsBalanced tie
    exact False.elim (by have := tie (Nat.le_antisymm beatsBalanced lo); omega)
  · exact h2
  · subst r
    have := three rfl
    omega

/-- At an all-equal state each of n overlaps contributes half an ibit.
Count twice the structured score, without assuming distinct overlap pairs. -/
theorem copyTotal (dist pairs n : Nat)
    (hd : dist = n) (hr : pairs = n) :
    2*dist + pairs = 3*n := by omega

/-- Coarse envelope for a fixed binary complex. -/
theorem structureBudget (n d r sumD sumR : Nat)
    (hd : d ≤ 2^n-1) (hr : r ≤ 2^d-1)
    (sd : sumD ≤ d*(n*n)) (sr : sumR ≤ r*(n*n)) :
    sumD+sumR ≤ (2^n-1+(2^(2^n-1)-1))*(n*n) := by
  have hp : 2^d ≤ 2^(2^n-1) := Nat.pow_le_pow_right (by decide) hd
  have hm : d + r ≤ 2^n-1+(2^(2^n-1)-1) := by omega
  have h := Nat.mul_le_mul_right (n*n) hm
  rw [Nat.add_mul d r] at h
  omega

#print axioms flipTwice
#print axioms reversible
#print axioms targetZero
#print axioms uniqueSuccessfulNoise
#print axioms uncutPenalty
#print axioms onePair
#print axioms cycleWinner
#print axioms copyTotal
#print axioms structureBudget
end ObserverGravity.IntegrationBudget
