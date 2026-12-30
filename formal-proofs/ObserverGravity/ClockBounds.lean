import Std

/-!
O02. Three finite certificates used in the autonomous-clock analysis.
The Hilbert-space interpretation, exponentials and averaging are external.
-/
namespace ObserverGravity.ClockBounds

/-- A matched sign difference in a two-state clock requires an odd
phase index. The three exact revivals force it even. -/
private theorem squareParity (n : Int) : n*n % 2 = n % 2 := by
  rw [Int.mul_emod]
  rcases (show n % 2 = 0 ∨ n % 2 = 1 by omega) with h | h <;> simp [h]

theorem qubitParity (p m z k : Int)
    (revival : k*k = 2*(p*p + m*m - 2*(z*z))) :
    (p - m - k) % 2 = 0 := by
  have hp := squareParity p
  have hm := squareParity m
  have hk := squareParity k
  have he : k % 2 = 0 := by omega
  have h4 : k*k % 4 = 0 := by
    have a : k % 4 = 0 ∨ k % 4 = 2 := by omega
    rw [Int.mul_emod]
    rcases a with h | h <;> rw [h] <;> decide
  omega

/-- Pairs represent integer coefficients in the basis (1, √21). -/
structure Quad where
  a : Int
  b : Int
  deriving DecidableEq

instance : Sub Quad := ⟨fun x y => ⟨x.a-y.a, x.b-y.b⟩⟩
instance : Mul Quad := ⟨fun x y => ⟨x.a*y.a + 21*x.b*y.b, x.a*y.b + x.b*y.a⟩⟩
def scalar (x : Int) : Quad := ⟨x,0⟩
def a2 : Quad := ⟨-210,210⟩
def b2 : Quad := ⟨1810,-210⟩
def u : Quad := ⟨15,-15⟩
def v : Quad := ⟨15,15⟩

/-- Tridiagonal determinant at integer root r, for 40(C + sA).
a2 and b2 refer to squared off-diagonals after scaling. -/
def characteristic (s r : Int) : Quad :=
  let x := scalar r
  let t := scalar s
  x * ((x - t*u) * (x - t*v) - b2) - a2 * (x - t*v)

def three (s i j k : Int) : Prop :=
  characteristic s i = scalar 0 ∧ characteristic s j = scalar 0 ∧
  characteristic s k = scalar 0

theorem clockRoots :
    three 0 (-40) 0 40 ∧ three 1 (-70) 10 90 ∧ three (-1) (-90) (-10) 70 := by
  unfold three
  decide

/-- Input vectors split into the maximizing and opposite signs of
h₁X₁. D is the discharged output amplitude. The two nonnegative
deficits on a maximizing input are the spin and battery deficits.
The lower left block of f is onto because the leaf bond is invertible. -/
theorem noDischarge {S R L : Type} [Zero S] [Zero R] [Add R] [Zero L] [Add L]
    (D : S × S → R) (f : S × S → S × S) (g : R → R)
    (spin loss : S → L)
    (saturate : ∀ x, spin x + loss x = 0)
    (nonneg : ∀ x, spin x + loss x = 0 → loss x = 0)
    (faithful : ∀ x, loss x = 0 → D (x,0) = 0)
    (onto : ∀ y, ∃ x, (f (x,0)).2 = y)
    (intertwine : ∀ x, D (f x) = g (D x))
    (split : ∀ x y, D (x,y) = D (x,0) + D (0,y))
    (preserve : g 0 = 0) (left : ∀ v : R, 0 + v = v)
    (z : S × S) : D z = 0 := by
  have high (x : S) := faithful x (nonneg x (saturate x))
  have low (y : S) : D (0,y) = 0 := by
    obtain ⟨x,hx⟩ := onto y
    have h := intertwine (x,0)
    rw [high, preserve] at h
    have q := split (f (x,0)).1 (f (x,0)).2
    change D (f (x,0)) = _ at q
    rw [h, high, left, hx] at q
    exact q.symm
  rcases z with ⟨x,y⟩
  rw [split, high, low, left]

#print axioms qubitParity
#print axioms clockRoots
#print axioms noDischarge
end ObserverGravity.ClockBounds
