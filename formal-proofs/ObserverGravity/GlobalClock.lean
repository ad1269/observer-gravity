import Std

/-!
T42. Work in the larger operator space. Small modular powers are
already embedded. Orthogonal projection gives a splitting of squared
norms. A scalar type with right cancellation at zero is enough here.
Modular spectral measures, compression, interpolation coefficients
and the clock-rate argument are separate analytic steps.
-/
namespace ObserverGravity.GlobalClock

variable {V S : Type}

/-- Compression on consecutive small powers, plus full moments. -/
structure Comparison (step : V → V) (v : V) (localP : Nat → V)
    (sq : V → S) (plus : S → S → S) (zero : S) where
  proj : V → V
  residual : V → S
  split : ∀ x, sq x = plus (sq (proj x)) (residual x)
  cancel : ∀ a b, a = plus a b → b = zero
  faithful : ∀ x, residual x = zero → x = proj x
  start : localP 0 = v
  compress : ∀ n, proj (step (localP n)) = localP (n+1)
  moments : ∀ n, sq (Nat.rec v (fun _ x => step x) n) = sq (localP n)

variable {step : V → V} {v : V} {localP : Nat → V}
  {sq : V → S} {plus : S → S → S} {zero : S}

/-- Equality of even moments leaves no orthogonal residual at any step. -/
theorem lift (c : Comparison step v localP sq plus zero) (n : Nat) :
    Nat.rec v (fun _ x => step x) n = localP n := by
  induction n with
  | zero => exact c.start.symm
  | succ n ih =>
    have m := c.moments (n+1)
    change sq (step (Nat.rec v (fun _ x => step x) n)) = sq (localP (n+1)) at m
    rw [ih, c.split, c.compress] at m
    have z := c.cancel _ _ m.symm
    change step (Nat.rec v (fun _ x => step x) n) = localP (n+1)
    rw [ih, c.faithful _ z, c.compress]

/-- A common functional of the lifted powers must coincide. -/
theorem shared {p q : Nat → V} (a : Comparison step v p sq plus zero)
    (e : Comparison step v q sq plus zero) {T : Type} (read : (Nat → V) → T) :
    read p = read q := by
  exact congrArg read (funext fun n => (lift a n).symm.trans (lift e n))

/-- Diagonal entries of the twice-cycled C readout on four basis bits.
The two named outer factors are independently addressable. -/
abbrev Diag := Bool → Bool → Bool → Bool → Bool
def onA : Diag := fun a _ _ _ => a
def onE : Diag := fun _ _ _ e => e

theorem obstruction {p q : Nat → V} (a : Comparison step v p sq plus zero)
    (e : Comparison step v q sq plus zero) (read : (Nat → V) → Diag)
    (ra : read p = onA) (re : read q = onE) : False := by
  have eq := ra.symm.trans ((shared a e read).trans re)
  have bad : true = false := congrArg (fun f : Diag => f true false false false) eq
  contradiction

#print axioms lift
#print axioms shared
#print axioms obstruction
end ObserverGravity.GlobalClock
