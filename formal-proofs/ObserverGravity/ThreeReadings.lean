import Std

/-! T108. A controller sees only three masked local readings per shot.
A sign switch tests its own bias. A new source setting tests its model.
No assumption about subjective experience. -/
namespace ObserverGravity.ThreeReadings

abbrev T := Fin 3
abbrev Row := T × T × T

-- The observer's middle site has signed bias b. The right end responds w.
def raw (a d b w : T) : Row := (a, a+d+b, a+2*d+w)
def total (r : Row) : T := r.1 + r.2.1 + r.2.2

theorem cancel : ∀ a d b w : T, total (raw a d b w) = w+b := by decide +kernel

def dropSite (i : T) (r : Row) : T × T :=
  if i = 0 then (r.2.1, r.2.2) else if i = 1 then (r.1, r.2.2) else (r.1, r.2.1)

def fitMask (i b w x y : T) : T × T :=
  if i = 0 then
    let d := y-x-w+b
    (x-d-b, d)
  else if i = 1 then (x, 2*(y-x-w)) else (x, y-x-b)

-- Every specified pair of readings is possible at *every* signal and bias.
theorem blindPair : ∀ i b w x y : T, ∃ a d : T,
    dropSite i (raw a d b w) = (x,y) := by
  intro i b w x y
  refine ⟨(fitMask i b w x y).1, (fitMask i b w x y).2, ?_⟩
  exact (show ∀ j s z p q : T,
    dropSite j (raw (fitMask j s z p q).1 (fitMask j s z p q).2 s z) = (p,q)
    by decide +kernel) i b w x y

-- A fixed polarity cannot distinguish a shift of the body from a shift
-- of every source value, even before compression to a sum.
theorem passiveTwin : ∀ a d b w : T,
    raw a d b w = raw a (d-1) (b+1) (w-1) := by decide +kernel

structure Model where
  bias : T
  world : T → T

def signed (b : T) (reverse : Bool) : T := if reverse then 0-b else b

def response (m : Model) (u : T) (v : Bool) : T :=
  m.world u + signed m.bias v

def readShot (m : Model) (u : T) (v : Bool) (noise : T × T) : T :=
  total (raw noise.1 noise.2 (signed m.bias v) (m.world u))

theorem clean (m : Model) (u : T) (v : Bool) (e : T × T) :
    readShot m u v e = response m u v := cancel ..

-- The provisional model attributes everything to the world.
def revise (plus minus : T) := minus - plus

theorem reversal : ∀ b w : T,
    revise (w+b) (w+(0-b)) = b ∧ ((w+b = w+(0-b)) ↔ b = 0) := by decide +kernel

def affine (x y : T) := 2*y-x

-- Four answers in chronological order: 0+, 0-, 1+, 2-.
def forecast (p n q : T) : T :=
  let b := revise p n
  affine (p-b) (q-b) + signed b true

def learn (p n q r : T) : Model :=
  let b := revise p n
  ⟨b, fun u => if u = 0 then p-b else if u = 1 then q-b else r+b⟩

theorem errorSignal : ∀ b x y z : T,
    (z+(0-b)) - forecast (x+b) (x+(0-b)) (y+b) = z-affine x y := by decide +kernel

theorem modelTest (m : Model) (e f g h : T × T) :
    readShot m 2 true h - forecast (readShot m 0 false e)
      (readShot m 0 true f) (readShot m 1 false g) =
    m.world 2 - affine (m.world 0) (m.world 1) := by
  simp only [clean, response, signed, Bool.false_eq_true, ↓reduceIte]
  exact errorSignal ..

private theorem undo : ∀ w b : T, w+b-b = w ∧ w+(0-b)+b = w := by decide +kernel

theorem recover (m : Model) :
    learn (response m 0 false) (response m 0 true)
      (response m 1 false) (response m 2 true) = m := by
  cases m with
  | mk b w =>
    simp only [learn, response, signed, Bool.false_eq_true, ↓reduceIte,
      (reversal b (w 0)).1, (undo _ _).1, (undo _ _).2]
    congr 1
    funext u
    have cases3 : u = 0 ∨ u = 1 ∨ u = 2 := (show ∀ i : T, i = 0 ∨ i = 1 ∨ i = 2 by decide +kernel) u
    rcases cases3 with rfl | rfl | rfl <;> rfl

def train (m : Model) (e f g h : T × T) :=
  learn (readShot m 0 false e) (readShot m 0 true f)
    (readShot m 1 false g) (readShot m 2 true h)

def command (estimate : Model) (u : T) (v : Bool) (target : T) :=
  target - response estimate u v

theorem transfer (m : Model) (e f g h j : T × T) (u : T) (v : Bool) (target : T) :
    readShot m u v j + command (train m e f g h) u v target = target := by
  simp only [command, train, clean, recover]
  exact (show ∀ x t : T, x + (t-x) = t by decide +kernel) _ _

-- Any exact common code that can answer all delayed questions separates models.
theorem separates {S : Type} (encode : Model → S) (ask : S → T → Bool → T)
    (ok : ∀ m u v, ask (encode m) u v = response m u v) :
    ∀ m n, encode m = encode n → m = n := by
  intro m n eq
  have agree : ∀ u v, response m u v = response n u v := by
    intro u v
    rw [← ok m, ← ok n, eq]
  calc
    m = _ := (recover m).symm
    _ = n := by simp only [agree, recover]

-- After training, two observers on either side of an alleged common source
-- can compare the corrected tables despite unrelated internal biases.
theorem commonTable (m n : Model) (e f g h i j k l : T × T) :
    (train m e f g h).world = (train n i j k l).world ↔ m.world = n.world := by
  simp only [train, clean, recover]

-- Sender adds a private trit to a register at the source. The receiver
-- only has the trained code and its own fresh reading, with fixed u and v.
def shifted (m : Model) (x : T) : Model := ⟨m.bias, fun i => m.world i + x⟩

theorem otherWrites (m : Model) (e f g h j : T × T) (u : T) (v : Bool) (x : T) :
    readShot (shifted m x) u v j - response (train m e f g h) u v = x := by
  simp only [train, clean, recover]
  simp only [response, shifted]
  exact (show ∀ w t b : T, w+t+b-(w+b) = t by decide +kernel) _ _ _

-- Holding all other inputs fixed, an isolated receiver gives one
-- answer for the three possible writes. Exactly one trial succeeds.
theorem isolated {S : Type} (answer : S → T) (s : S) :
    (if answer s = 0 then 1 else 0) + (if answer s = 1 then 1 else 0) +
    (if answer s = 2 then 1 else 0) = (1 : Nat) := by
  exact (show ∀ z : T, (if z = 0 then 1 else 0) + (if z = 1 then 1 else 0) +
    (if z = 2 then 1 else 0) = (1 : Nat) by decide +kernel) (answer s)

-- At one repeated setting, allow any unknown effective body response b.
-- Even a broken switch is harmless if the response stays fixed.
def delta (before after : Row) : T := total after - total before

theorem stableDifference (a d c f b w x : T) :
    delta (raw a d b w) (raw c f b (w+x)) = x := by
  rw [delta, cancel, cancel]
  exact (show ∀ w t b : T, w+t+b-(w+b) = t by decide +kernel) _ _ _

-- With no pre-write sample the unknown world value can absorb the write.
theorem singleTwin : ∀ w x y : T, w+x = (w+x-y)+y := by decide +kernel

-- The post-write triple can be identical under a body change with no
-- write. The unobserved slope differs. Both hypotheses share the past.
theorem driftTwin : ∀ a d b w x : T,
    raw a d b (w+x) = raw a (d-x) (b+x) w := by decide +kernel

#print axioms stableDifference
#print axioms singleTwin
#print axioms driftTwin
#print axioms otherWrites
#print axioms isolated
#print axioms cancel
#print axioms blindPair
#print axioms passiveTwin
#print axioms clean
#print axioms reversal
#print axioms errorSignal
#print axioms modelTest
#print axioms recover
#print axioms transfer
#print axioms separates
#print axioms commonTable

end ObserverGravity.ThreeReadings
