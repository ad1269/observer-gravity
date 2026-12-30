import Std

/-!
T11 · A concrete rotated Ising chain, in integer units.

The four sites form the open path 0–1–2–3. The two dimers are 01 and 23.
The matrix rotation is 5 times the physical rotation on one dimer, hence
25 times on the chain. Energies in the rotated matrix are scaled by 625.

Apparatus blocks can be arbitrary complex matrices. We keep only the
algebraic laws used in the proof. The contact equation even permits
arbitrary residual terms that are diagonal on the untouched sites.
-/

namespace ObserverGravity.Ising

abbrev Pair := Bool × Bool
abbrev Chain := Pair × Pair

def z (b : Bool) : Int := if b then -1 else 1

def rotation : Pair → Pair → Int
  | (false, true), (true, false) => -4
  | (true, false), (false, true) => 4
  | x, y => if x = y then (if x.1 = x.2 then 5 else 3) else 0

def pairSum {K : Type} [Add K] (f : Pair → K) : K :=
  (f (false,false) + f (false,true)) + (f (true,false) + f (true,true))

def chainSum {K : Type} [Add K] (f : Chain → K) : K :=
  pairSum fun x => pairSum fun y => f (x,y)

def W (x y : Chain) := rotation x.1 y.1 * rotation x.2 y.2
def mag (x : Chain) := z x.1.1 + z x.1.2 + z x.2.1 + z x.2.2
def E (x : Chain) := -(z x.1.1 * z x.1.2 + z x.1.2 * z x.2.1 + z x.2.1 * z x.2.2)
def H (x y : Chain) := chainSum fun u => W x u * E u * W y u

theorem dimer (a b : Pair) :
    pairSum (fun u => rotation u a * rotation u b) = (if a = b then 25 else 0) ∧
    (z a.1 + z a.2) * rotation a b = rotation a b * (z b.1 + z b.2) := by
  rcases a with ⟨a,b'⟩
  rcases b with ⟨c,d⟩
  cases a <;> cases b' <;> cases c <;> cases d <;> decide

-- Enumerate the actual 16 by 16 identities. No oracle or native evaluator.
set_option maxRecDepth 4096 in
set_option maxHeartbeats 1500000 in
theorem orthogonal (x y : Chain) :
    chainSum (fun u => W u x * W u y) = (if x = y then 625 else 0) ∧
    mag x * W x y = W x y * mag y := by
  rcases x with ⟨⟨a,b⟩,⟨c,d⟩⟩
  rcases y with ⟨⟨e,f⟩,⟨g,h⟩⟩
  cases a <;> cases b <;> cases c <;> cases d <;>
    cases e <;> cases f <;> cases g <;> cases h <;> decide

-- Place a contacted bit i, its untouched partner p and the opposite dimer r.
def atSite (left first i p : Bool) (r : Pair) : Chain :=
  let localPair := if first then (i,p) else (p,i)
  if left then (localPair,r) else (r,localPair)

set_option maxHeartbeats 600000 in
theorem seam (left first p i j : Bool) :
    H (atSite left first i p (false,true)) (atSite left first j (!p) (true,false)) =
      (if i = (!p) ∧ j = p then 576 else 0) := by
  cases left <;> cases first <;> cases p <;> cases i <;> cases j <;> decide

variable {K : Type} [Zero K] [Add K]

/-- K is the algebra of the whole apparatus, including memory and battery.
The only cancellation needed is for the explicit nonzero seam entry. -/
structure Scale (K : Type) [Zero K] [Add K] where
  act : Int → K → K
  zeroAct : ∀ x, act 0 x = 0
  actZero : ∀ n, act n 0 = 0
  cancel : ∀ {x y}, act 576 x = act 576 y → x = y
  addZero : ∀ x : K, x + 0 = x
  zeroAdd : ∀ x : K, 0 + x = x

def bitSum (f : Bool → K) := f false + f true

/-- Necessary entry equation for [H+apparatus, U]=0. The residual blocks
L,R include the products with the apparatus Hamiltonian. They cannot
change any of the other three sites. We do not require U to be unitary. -/
def Balanced (s : Scale K) (left first : Bool) (U : Bool → Bool → K) :=
  ∃ L R : Bool → Bool → K, ∀ i j p q r t,
    (bitSum fun a => s.act (H (atSite left first i p r) (atSite left first a q t)) (U a j))
       + (if p = q ∧ r = t then L i j else 0) =
    (bitSum fun a => s.act (H (atSite left first a p r) (atSite left first j q t)) (U i a))
       + (if p = q ∧ r = t then R i j else 0)

theorem contact {s : Scale K} {left first : Bool} {U : Bool → Bool → K}
    (h : Balanced s left first U) (i j : Bool) :
    U i j = if i = j then U false false else 0 := by
  obtain ⟨_, _, eq⟩ := h
  have cut (p i j : Bool) := eq i j p (!p) (false,true) (true,false)
  have h₁ := cut false true true
  have h₂ := cut true false false
  have h₃ := cut false true false
  have c0 := seam left first false
  have c1 := seam left first true
  simp at c0 c1
  simp [bitSum, c0, c1, s.zeroAct, s.zeroAdd, s.addZero] at h₁ h₂ h₃
  cases i <;> cases j
  · rfl
  · exact s.cancel (h₁.trans (s.actZero _).symm)
  · exact s.cancel (h₂.trans (s.actZero _).symm)
  · exact s.cancel h₃.symm


-- The rest of the argument uses noncommutative apparatus matrices.
variable [OfNat K 1] [Mul K]

structure Ops (K : Type) [Zero K] [Add K] [OfNat K 1] [Mul K] extends Scale K where
  actAdd : ∀ m n F, act (m + n) F = act m F + act n F
  star : K → K
  starZero : star 0 = 0
  zeroMul : ∀ x : K, 0 * x = 0
  mulZero : ∀ x : K, x * 0 = 0
  mulOne : ∀ x : K, x * 1 = x
  assoc : ∀ x y z : K, x * y * z = x * (y * z)
  distrib : ∀ x y z : K, x * (y + z) = x * y + x * z

abbrev Mat (K : Type) := Chain → Chain → K

def liftApp (F : K) : Mat K := fun x y => if x = y then F else 0

def pick (left first : Bool) (x : Chain) : Bool × Bool × Pair :=
  let pair := if left then x.1 else x.2
  let rest := if left then x.2 else x.1
  if first then (pair.1,pair.2,rest) else (pair.2,pair.1,rest)

def expand (left first : Bool) (U : Bool → Bool → K) : Mat K := fun x y =>
  let a := pick left first x
  let b := pick left first y
  if a.2 = b.2 then U a.1 b.1 else 0

omit [OfNat K 1] [Mul K] in
theorem expandContact {s : Scale K} {left first : Bool} {U : Bool → Bool → K}
    (h : Balanced s left first U) : expand left first U = liftApp (U false false) := by
  funext x y
  have inv (v : Chain) :
      atSite left first (pick left first v).1 (pick left first v).2.1
        (pick left first v).2.2 = v := by
    cases left <;> cases first <;> rfl
  simp only [expand, liftApp]
  rw [contact h]
  by_cases hxy : x = y
  · subst y
    simp
  · simp only [if_neg hxy]
    split
    · next hr =>
      split
      · next ht =>
        have he : pick left first x = pick left first y := Prod.ext ht hr
        apply False.elim
        apply hxy
        exact (inv x).symm.trans (by rw [he, inv])
      · rfl
    · rfl

def pull (s : Ops K) (U M : Mat K) : Mat K := fun x y =>
  chainSum fun a => s.star (U a x) * chainSum fun b => M a b * U b y

private theorem select (s : Ops K) (x : Chain) (f : Chain → K) :
    chainSum (fun a => if x = a then f a else 0) = f x := by
  rcases x with ⟨⟨a,b⟩,⟨c,d⟩⟩
  cases a <;> cases b <;> cases c <;> cases d <;>
    simp [chainSum, pairSum, s.zeroAdd, s.addZero]

private theorem single (s : Ops K) (F : K) (x y : Chain) (U : Mat K) :
    chainSum (fun b => liftApp F x b * U b y) = F * U x y := by
  rw [← select s x (fun a => F * U a y)]
  apply congrArg chainSum
  funext b
  simp only [liftApp]
  split <;> simp [s.zeroMul]

theorem pullApp (s : Ops K) (U F : K) :
    pull s (liftApp U) (liftApp F) = liftApp (s.star U * (F * U)) := by
  funext x y
  unfold pull
  simp only [single s]
  have outer : (fun a => s.star (liftApp U a x) * (F * liftApp U a y)) =
      (fun a => if x = a then s.star U * (F * liftApp U a y) else 0) := by
    funext a
    by_cases e : x = a
    · subst a
      simp [liftApp]
    · simp [liftApp, e, Ne.symm e, s.starZero, s.zeroMul]
  rw [outer, select s]
  by_cases e : x = y <;> simp [liftApp, e, s.mulZero]

/-- Any common free source propagator is allowed. Its entries are
scalar multiples of the apparatus identity, and its columns orthonormal. -/
structure Free (s : Ops K) where
  U : Mat K
  central : ∀ a x F, s.star (U a x) * F = F * s.star (U a x)
  iso : ∀ x y, chainSum (fun a => s.star (U a x) * U a y) = liftApp 1 x y

theorem pullFree (s : Ops K) (u : Free s) (F : K) :
    pull s u.U (liftApp F) = liftApp F := by
  funext x y
  unfold pull
  simp only [single s]
  have comm (a : Chain) :
      s.star (u.U a x) * (F * u.U a y) = F * (s.star (u.U a x) * u.U a y) := by
    rw [← s.assoc, u.central, s.assoc]
  have fact (f : Chain → K) : chainSum (fun i => F * f i) = F * chainSum f := by
    simp only [chainSum, pairSum, s.distrib]
  simp only [comm]
  rw [fact (fun a => s.star (u.U a x) * u.U a y), u.iso]
  by_cases e : x = y <;> simp [liftApp, e, s.mulZero, s.mulOne]

inductive Step (s : Ops K) where
  | contactAt (left first : Bool) (U : Bool → Bool → K)
      (balance : Balanced s.toScale left first U)
  | free (u : Free s)
  | apparatus (U : K)

def matrix {s : Ops K} : Step s → Mat K
  | .contactAt l f U _ => expand l f U
  | .free u => u.U
  | .apparatus u => liftApp u

def effect (s : Ops K) (ops : List (Step s)) (F : K) :=
  ops.foldr (fun step => pull s (matrix step)) (liftApp F)

/-- Even granting all final apparatus effects, arbitrary numbers of
balanced contacts, arbitrary source evolutions independent of the
apparatus, and separate apparatus operations leave the source invisible. -/
theorem history (s : Ops K) (ops : List (Step s)) (F : K) :
    ∃ G, effect s ops F = liftApp G := by
  induction ops with
  | nil => exact ⟨F,rfl⟩
  | cons step steps ih =>
    obtain ⟨G,h⟩ := ih
    change ∃ R, pull s (matrix step) (effect s steps F) = liftApp R
    rw [h]
    cases step with
    | contactAt l f U balance =>
      simp only [matrix, expandContact balance, pullApp]
      exact ⟨_, rfl⟩
    | free u => exact ⟨G,pullFree s u G⟩
    | apparatus u => exact ⟨_,pullApp s u G⟩

/-- A concrete model of the apparatus algebra assumptions. -/
def intOps : Ops Int where
  act n x := n * x
  zeroAct := Int.zero_mul
  actZero := Int.mul_zero
  cancel := by intros; omega
  addZero := Int.add_zero
  zeroAdd := Int.zero_add
  actAdd := Int.add_mul
  star x := x
  starZero := rfl
  zeroMul := Int.zero_mul
  mulZero := Int.mul_zero
  mulOne := Int.mul_one
  assoc := Int.mul_assoc
  distrib := Int.mul_add

private theorem sumAdd (f g : Chain → Int) :
    chainSum (fun u => f u + g u) = chainSum f + chainSum g := by
  simp only [chainSum, pairSum]
  omega

private theorem interchange (f : Chain → Chain → Int) :
    chainSum (fun a => chainSum (fun b => f a b)) =
      chainSum (fun b => chainSum (fun a => f a b)) := by
  have move (g : Chain → Pair → Int) :
      chainSum (fun a => pairSum (g a)) = pairSum (fun b => chainSum (fun a => g a b)) := by
    unfold pairSum
    simp only [sumAdd]
  change chainSum (fun a => pairSum (fun b => pairSum (fun c => f a (b,c)))) = _
  rw [move (fun a b => pairSum (fun c => f a (b,c)))]
  exact congrArg pairSum (funext (fun b => move (fun a c => f a (b,c))))

/-- Full spectral identity, including every degeneracy. With orthogonal
and unchanged magnetization, this suffices also for a uniform field. -/
theorem eigenbasis (x y : Chain) :
    chainSum (fun i => H x i * W i y) = 625 * E y * W x y := by
  have post (f : Chain → Int) (a : Int) :
      chainSum f * a = chainSum (fun i => f i * a) := by
    simp only [chainSum, pairSum, Int.add_mul]
  have pre (f : Chain → Int) (a : Int) :
      chainSum (fun i => a * f i) = a * chainSum f := by
    simp only [chainSum, pairSum, Int.mul_add]
  have row (j : Chain) : chainSum (fun i => W x j * E j * W i j * W i y) =
      (if y = j then W x j * E j * 625 else 0) := by
    simp only [Int.mul_assoc]
    rw [pre (fun i => E j * (W i j * W i y)) (W x j)]
    rw [pre (fun i => W i j * W i y) (E j)]
    rw [(orthogonal j y).1]
    by_cases e : y = j
    · simp [e]
    · simp [e, Ne.symm e]
  unfold H
  simp only [post]
  rw [interchange]
  simp only [row]
  rw [select intOps y (fun j => W x j * E j * 625)]
  simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

def aligned : Chain := ((false,false),(false,false))
def alternating : Chain := ((false,true),(false,true))

theorem extremal (x : Chain) :
    (-3 ≤ E x ∧ E x ≤ 3) ∧ E aligned = -3 ∧ E alternating = 3 := by
  rcases x with ⟨⟨a,b⟩,⟨c,d⟩⟩
  cases a <;> cases b <;> cases c <;> cases d <;> decide

-- Positive control: a zero-energy pointer reads any one bare site.
def copyBit (left first : Bool) (x : Chain × Bool) : Chain × Bool :=
  (x.1, x.2 ^^ (pick left first x.1).1)

theorem bareReader (left first : Bool) (x : Chain) (b : Bool) :
    copyBit left first (copyBit left first (x,b)) = (x,b) ∧
    E (copyBit left first (x,b)).1 = E x ∧
    (copyBit left first (x,false)).2 = (pick left first x).1 := by
  unfold copyBit
  dsimp
  cases b <;> cases (pick left first x).1 <;> exact ⟨rfl,rfl,rfl⟩

/-- All final detector effects on the input column W·x. The common
normalizing denominator 625 is omitted. Retain the whole apparatus
matrix, stronger than evaluating in any fixed ready state. -/
def record (s : Ops K) (x : Chain) (ops : List (Step s)) (F : K) : K :=
  chainSum fun i => chainSum fun j =>
    s.act (W i x * W j x) (effect s ops F i j)

theorem blind (s : Ops K) (x y : Chain) : record s x = record s y := by
  funext ops F
  obtain ⟨G,h⟩ := history s ops F
  have same (z : Chain) : record s z ops F = s.act 625 G := by
    unfold record
    rw [h]
    have sumRow (i : Chain) :
        chainSum (fun j => s.act (W i z * W j z) (liftApp G i j)) =
          s.act (W i z * W i z) G := by
      rw [← select s i (fun j => s.act (W i z * W j z) G)]
      apply congrArg chainSum
      funext j
      simp only [liftApp]
      split <;> simp [s.actZero]
    simp only [sumRow]
    have fact (f : Chain → Int) :
        chainSum (fun i => s.act (f i) G) = s.act (chainSum f) G := by
      simp only [chainSum, pairSum, s.actAdd]
    rw [fact (fun i => W i z * W i z), (orthogonal z z).1, if_pos rfl]
  exact (same x).trans (same y).symm

theorem noDecoder (s : Ops K) :
    ¬ ∃ decode : (List (Step s) → K → K) → Int,
        ∀ x, decode (record s x) = E x := by
  rintro ⟨decode, h⟩
  have e := (h aligned).symm.trans ((congrArg decode (blind s aligned alternating)).trans
    (h alternating))
  exact (by decide : E aligned ≠ E alternating) e

#print axioms dimer
#print axioms orthogonal
#print axioms seam
#print axioms contact
#print axioms expandContact
#print axioms pullApp
#print axioms pullFree
#print axioms history
#print axioms eigenbasis
#print axioms extremal
#print axioms bareReader
#print axioms blind
#print axioms noDecoder

end ObserverGravity.Ising
