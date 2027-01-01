import Std

/-! T101. Count cut likelihoods over the fair replacement bits.
The scalar energy test here checks the diagonal of the flag involution
and the two odd phase multipliers. No matrix exponential or IIT axiom. -/
namespace ObserverGravity.CausalPair

abbrev Pair := Bool × Bool
def gate (swap : Bool) (x : Pair) : Pair := if swap then (x.2, x.1) else x

-- Cut 0 breaks A -> B, cut 1 breaks B -> A, cut 2 breaks both.
def cutOutput (swap : Bool) (k : Fin 3) (x r : Pair) : Pair :=
  let a := if k = 1 then x.1 else r.1
  let b := if k = 0 then x.2 else r.2
  ((gate swap (x.1, b)).1, (gate swap (a, x.2)).2)

def ok (s : Bool) (k : Fin 3) (x r : Pair) : Nat :=
  if cutOutput s k x r = gate s x then 1 else 0

def count (s : Bool) (k : Fin 3) (x : Pair) :=
  ok s k x (false,false) + ok s k x (false,true) +
  ok s k x (true,false) + ok s k x (true,true)

theorem inverse : ∀ (s a b : Bool), gate s (gate s (a,b)) = (a,b) := by
  decide +kernel

theorem cuts : ∀ (a b : Bool) (k : Fin 3),
    count false k (a,b) = 4 ∧ count true k (a,b) = (if k=2 then 1 else 2) := by
  decide +kernel

-- exponents in the dyadic likelihood, normalizer counts potential influences
def loss (s : Bool) (k : Fin 3) (x : Pair) : Nat :=
  match count s k x with
  | 4 => 0
  | 2 => 1
  | _ => 2

def norm (k : Fin 3) : Nat := if k = 2 then 2 else 1

theorem tied (s a b : Bool) (k : Fin 3) :
    loss s k (a,b) * norm 2 = loss s 2 (a,b) * norm k ∧
    loss s k (a,b) ≤ loss s 2 (a,b) ∧
    loss s 2 (a,b) = (if s then 2 else 0) := by
  revert s a b k
  decide +kernel

/-- T102. For a fixed readout port, SWAP exposes both bits. Moving the
readout on the second tick reverses that comparison. -/
def tap (sw moved : Bool) (x : Pair) : Pair :=
  (x.1, if moved then (gate sw x).2 else (gate sw x).1)

theorem bufferAccess : ∀ sw moved a b : Bool,
    tap sw moved (a,b) = if sw = moved then (a,a) else (a,b) := by
  decide +kernel

def flagged (s : Bool) (x : Pair × Bool) := (gate s x.1, !x.2)

theorem noFixed : ∀ s a b flag : Bool,
    flagged s ((a,b),flag) ≠ ((a,b),flag) := by decide +kernel

theorem sameNumber : ∀ s a b : Bool,
    (gate s (a,b)).1.toNat + (gate s (a,b)).2.toNat = a.toNat + b.toNat := by
  decide +kernel

theorem pulse : ∀ z : Int, z = -1 ∨ z = 1 → (3+2*z)%2 = 1 := by
  intro z hz
  omega

/-- T103. Identical local update rules on the two compressed paths preserve
every finite iterate under a relabeling. Continuous-time extension external. -/
theorem allPowers {A B : Type} (f : A → A) (g : B → B) (w : A → B)
    (h : ∀ a, w (f a) = g (w a)) (x : A) (n : Nat) :
    w (Nat.repeat f n x) = Nat.repeat g n (w x) := by
  induction n with
  | zero => rfl
  | succ n ih => simpa [Nat.repeat, h] using congrArg g ih

#print axioms inverse
#print axioms cuts
#print axioms tied
#print axioms bufferAccess
#print axioms noFixed
#print axioms sameNumber
#print axioms pulse
#print axioms allPowers
end ObserverGravity.CausalPair
