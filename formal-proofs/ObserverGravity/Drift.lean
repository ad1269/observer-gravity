import Std

/-! T104. Three hidden settings and an exact noiseless finite-horizon
decision recursion. Conditional on completed contacts; no wave or IIT axiom. -/
namespace ObserverGravity.Drift

abbrev P := Fin 5

theorem intact : ∀ t u : P, (2*u = t ↔ u = 3*t) := by decide +kernel

theorem repairs : ∀ u : P,
    (u+1 = 2 ↔ u=1) ∧ (2*u+1 = 2 ↔ u=3) ∧
    (u+1 = 3*2 ↔ u=0) := by decide +kernel

def record (fit : Bool) (x y : Bool) := (x, if fit then y else x)

theorem unequal (fit x y : Bool) :
    ((record fit x y).1 ≠ (record fit x y).2 ↔ fit = true ∧ x ≠ y) := by
  revert fit x y
  decide +kernel

theorem balance (n k : Nat) (h : 0 < k) :
    4*(n+1) + k = 3 + 2 + (4*n + (k-1)) := by omega

/-- Lowest expected number of missed second bits, scaled by
(a+b+c) * 2^n. Weights are unchanged, body and world. No test cap.
The first three options read. If unequal the state is known and future
loss vanishes, if equal the other two weights double. The last two
options test the unchanged and body hypotheses respectively. -/
def loss : Nat → Nat → Nat → Nat → Nat
  | 0, _, _, _ => 0
  | n+1, a, b, c =>
    min ((b+c)*2^(n+1) + loss n a (2*b) (2*c))
    (min ((a+c)*2^(n+1) + loss n (2*a) b (2*c))
    (min ((a+b)*2^(n+1) + loss n (2*a) (2*b) c)
    (min ((a+b+c)*2^(n+1) + 2*loss n 0 b c)
         ((a+b+c)*2^(n+1) + 2*loss n a 0 c))))

private theorem pair {a b c d : Nat} (h : a ≥ 2*c) (j : b ≥ 2*d) :
    min a b ≥ 2*min c d := by omega

theorem monotone (n a b c : Nat) : loss (n+1) a b c ≥ 2*loss n a b c := by
  induction n generalizing a b c with
  | zero => simp [loss]
  | succ n ih =>
    rw [loss, Nat.pow_succ 2 (n+1)]
    conv => rhs; rw [loss]
    apply pair
    · rw [← Nat.mul_assoc]
      have := ih a (2*b) (2*c)
      omega
    apply pair
    · rw [← Nat.mul_assoc]
      have := ih (2*a) b (2*c)
      omega
    apply pair
    · rw [← Nat.mul_assoc]
      have := ih (2*a) (2*b) c
      omega
    apply pair
    · rw [← Nat.mul_assoc]
      have := ih 0 b c
      omega
    · rw [← Nat.mul_assoc]
      have := ih a 0 c
      omega

theorem short :
    (loss 1 2 1 1, loss 2 2 1 1, loss 3 2 1 1) = (4,16,44) := by
  decide +kernel

theorem driftOpt (n : Nat) : loss (n+4) 0 1 1 = 2 * 2^(n+4) := by
  induction n with
  | zero => decide +kernel
  | succ n ih =>
    change loss (n+4+1) 0 1 1 = 2 * 2^(n+4+1)
    have lo := monotone (n+4) 0 1 1
    have hi : loss (n+4+1) 0 1 1 ≤ 2 * 2^(n+4+1) := by
      rw [loss]
      have z : loss (n+4) 0 0 1 = 0 := by
        clear lo ih
        generalize n+4 = k
        induction k with
        | zero => rfl
        | succ k hk => simp [loss, hk]
      omega
    rw [Nat.pow_succ 2 (n+4)] at hi ⊢
    omega

theorem optimum (n : Nat) : loss (n+4) 2 1 1 = 6 * 2^(n+4) := by
  induction n with
  | zero => decide +kernel
  | succ n ih =>
    change loss (n+4+1) 2 1 1 = 6 * 2^(n+4+1)
    have lo := monotone (n+4) 2 1 1
    have hi : loss (n+4+1) 2 1 1 ≤ 6*2^(n+4+1) := by
      rw [loss]
      have hd := driftOpt n
      rw [Nat.pow_succ 2 (n+4)]
      omega
    rw [Nat.pow_succ 2 (n+4)] at hi ⊢
    omega

#print axioms intact
#print axioms repairs
#print axioms unequal
#print axioms balance
#print axioms monotone
#print axioms short
#print axioms driftOpt
#print axioms optimum
end ObserverGravity.Drift
