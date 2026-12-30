import Std

/-!
T31 on the three links touching a bulk hopping term. Work in the X basis.
Use unnormalized constant ready amplitudes, integer link commands, and
clear the common scale factors. iY maps f(x) to -x f(-x).
-/
namespace ObserverGravity.Slot

abbrev Amp := Bool → Bool → Bool → Int
def s (b : Bool) : Int := if b then 1 else -1
def ready : Amp := fun _ _ _ => 1
def mul (w f : Amp) : Amp := fun x y z => w x y z * f x y z

def turn (u v w : Int) (f : Amp) : Amp := fun x y z =>
  -(u * s x) * f (!x) y z - (v * s y) * f x (!y) z -
    (w * s z) * f x y (!z)

def response (u v w : Int) (a : Amp) : Amp := fun x y z =>
  turn u v w (mul a ready) x y z - mul a (turn u v w ready) x y z

/-- The full outgoing amplitude, including its component off the ready ray. -/
theorem flips (u v w : Int) (a : Amp) (x y z : Bool) :
    response u v w a x y z =
      u * s x * (a x y z - a (!x) y z) +
      v * s y * (a x y z - a x (!y) z) +
      w * s z * (a x y z - a x y (!z)) := by
  simp only [response, mul, ready, turn, Int.mul_one, Int.one_mul, Int.sub_mul, Int.mul_sub,
    Int.mul_neg, Int.neg_mul, Int.mul_comm, Int.mul_assoc, Int.mul_left_comm]
  omega

def left (n : Int) : Amp := fun x y _ => n + s x - s y
def right (n : Int) : Amp := fun _ y z => n + s y - s z

/-- The shared link cancels in the sum of two neighboring counts. -/
theorem telescope (n : Int) (x y z : Bool) :
    left n x y z + right n x y z = 2*n + s x - s z := by
  unfold left right
  omega

/-- Counts respond to inflow minus outflow. -/
theorem transport (u v w n : Int) :
    response u v w (left n) = fun _ _ _ => 2*(u-v) := by
  funext x y z
  rw [flips]
  cases x <;> cases y <;> cases z <;>
    simp [s, left, Int.mul_sub, Int.mul_add, Int.add_mul, Int.sub_mul,
      Int.mul_neg, Int.neg_mul] <;> omega

/-- Linearized bond amplitude times 2n, before multiplying by the bare hop. -/
def firstBond (n : Int) : Amp := fun x y z =>
  4*n - left n x y z - right n x y z

theorem bondResponse (u v w n : Int) :
    response u v w (firstBond n) = fun _ _ _ => 2*(w-u) := by
  funext x y z
  rw [flips]
  cases x <;> cases y <;> cases z <;>
    simp [s, left, right, firstBond, Int.mul_sub, Int.mul_add, Int.add_mul,
      Int.sub_mul, Int.mul_neg, Int.neg_mul] <;> omega

/-- A fixed contact has no such response. -/
theorem frozen (u v w n : Int) :
    response u v w (fun _ _ _ => 2*n) = fun _ _ _ => 0 := by
  funext x y z
  rw [flips]
  simp

#print axioms flips
#print axioms telescope
#print axioms transport
#print axioms bondResponse
#print axioms frozen
end ObserverGravity.Slot
