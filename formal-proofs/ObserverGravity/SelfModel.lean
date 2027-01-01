import Std

/-! T99–100. Reversible turn bookkeeping, five-port identification and
strict gain of a binary channel. The wave estimate is outside Lean. -/
namespace ObserverGravity.SelfModel

def writeIndex (n : Nat) := 2*n*n + 3*n

theorem nextWrite (n : Nat) : writeIndex (n+1) = writeIndex n + 4*n+5 := by
  simp only [writeIndex, Nat.mul_add, Nat.mul_one, Nat.add_mul, Nat.one_mul]
  omega

theorem savedTurn {Q X D : Type} (f : Q → X → Q × D) (x : X)
    (q r : Q) (eq : (q, f q x) = (r, f r x)) : q = r :=
  congrArg Prod.fst eq

abbrev Port := Fin 5
def wire (a b u : Port) := a*u+b
def interp (x y t : Port) := x+t*(y-x)
def plan (x y s t d : Port) := interp x y t + s*d

-- Finite arithmetic identities. Prove separately to avoid a large product.
theorem uniquePort : ∀ a b u v : Port, a ≠ 0 →
    (wire a b u = wire a b v ↔ u = v) := by decide +kernel

theorem scale : ∀ a x y t : Port,
    a * interp x y t = interp (a*x) (a*y) t := by decide +kernel

theorem translate : ∀ x y t b : Port,
    interp x y t + b = interp (x+b) (y+b) t := by decide +kernel

theorem pilotTransfer (a b x y t : Port) :
    wire a b (interp x y t) = interp (wire a b x) (wire a b y) t := by
  unfold wire
  rw [scale, translate]

theorem linearWorld : ∀ m c t : Port,
    interp (wire m c 0) (wire m c 1) t = wire m c t := by decide +kernel

theorem selfTest : ∀ a b s : Port,
    (wire a b s + 1 = wire a b 0 ↔ a*s+1 = 0) := by decide +kernel

theorem shiftLaw : ∀ a s u d : Port, a*s+1 = 0 →
    a*(u+s*d)+d = a*u := by decide +kernel

theorem swapSum : ∀ x b d : Port, x+b+d = x+d+b := by decide +kernel

/-- Two successful pilot detents and one internal differential comparison
imply a correct command at every untested context and displacement. -/
theorem fit (a b m c x y s t d : Port)
    (p : wire a b x = wire m c 0) (q : wire a b y = wire m c 1)
    (h : wire a b s + 1 = wire a b 0) :
    wire a b (plan x y s t d) + d = wire m c t := by
  have base := pilotTransfer a b x y t
  rw [p, q, linearWorld] at base
  unfold plan wire at *
  rw [swapSum, shiftLaw a s _ d ((selfTest a b s).mp h)]
  exact base

theorem forecast (a b m c x y s t d u : Port) (ha : a ≠ 0)
    (p : wire a b x = wire m c 0) (q : wire a b y = wire m c 1)
    (h : wire a b s + 1 = wire a b 0) :
    (wire a b u + d = wire m c t ↔ u = plan x y s t d) := by
  rw [← fit a b m c x y s t d p q h]
  have cancel : ∀ i j k : Port, (i+k = j+k ↔ i = j) := by decide +kernel
  rw [cancel, uniquePort a b _ _ ha]

/-- The controller observes equality bits only. A dummy default is never
used on the admissible rigs. Uniqueness licenses either scan order. -/
def seek (test : Port → Bool) : Port :=
  if test 4 then 4 else if test 3 then 3 else if test 2 then 2
  else if test 1 then 1 else 0

def pilot (a b target : Port) := seek fun u => wire a b u == target
def gauge (a b : Port) := seek fun u => wire a b u + 1 == wire a b 0

theorem hit : ∀ a b z : Port, a ≠ 0 → wire a b (pilot a b z) = z := by
  decide +kernel

theorem ruler : ∀ a b : Port, a ≠ 0 →
    gauge a b ≠ 0 ∧ wire a b (gauge a b) + 1 = wire a b 0 := by
  decide +kernel

theorem learned (a b m c t d u : Port) (ha : a ≠ 0) :
    (wire a b u + d = wire m c t ↔
      u = plan (pilot a b (wire m c 0)) (pilot a b (wire m c 1)) (gauge a b) t d) :=
  forecast _ _ _ _ _ _ _ _ _ _ ha (hit _ _ _ ha) (hit _ _ _ ha) (ruler _ _ ha).2

theorem differentShift : ∀ w s r d : Port, d ≠ 0 →
    (w+s*d = w+r*d ↔ s = r) := by decide +kernel

/-- A family of physically different worlds that agree on the full intact
steering table. Each nonzero slope needs a different response after a shift. -/
theorem samePassive (a t u : Port) (ha : a ≠ 0) :
    (wire a 0 u = wire a 0 t ↔ u = t) := uniquePort a 0 u t ha

theorem singleWinner : ∀ a e t u d : Port, d ≠ 0 →
    wire a 0 u+d = wire a 0 t → wire e 0 u+d = wire e 0 t → a = e := by
  decide +kernel

def readPair (active : Bool) (x y : Bool) := (x, if active then y else x)

theorem strictRefinement (x : Bool) :
    readPair false x false = readPair false x true ∧
    readPair true x false ≠ readPair true x true := by
  simp [readPair]

theorem followUp (x : Bool) (f : Bool → Bool) (diff : f false ≠ f true) :
    f (readPair true x false).2 ≠ f (readPair true x true).2 ∧
    f (readPair false x false).2 = f (readPair false x true).2 := by
  simp [readPair, diff]

#print axioms nextWrite
#print axioms savedTurn
#print axioms uniquePort
#print axioms scale
#print axioms translate
#print axioms pilotTransfer
#print axioms linearWorld
#print axioms selfTest
#print axioms shiftLaw
#print axioms swapSum
#print axioms fit
#print axioms forecast
#print axioms hit
#print axioms ruler
#print axioms learned
#print axioms differentShift
#print axioms samePassive
#print axioms singleWinner
#print axioms strictRefinement
#print axioms followUp
end ObserverGravity.SelfModel
