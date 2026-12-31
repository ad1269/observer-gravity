import Std

/-!
Multiplicative echo balances for observers labelled by ι. Integer
factors use a common rational grid. Potentials are pairs of integers.
There is no assumption here about which factors can be measured.
-/
namespace ObserverGravity.Cycle

section Echoes
variable {ι : Type} (m : ι → ι → Int)

def balanced (i j k : ι) : Prop :=
  m i j * m j k * m k i = m i k * m k j * m j i

/-- mᵢⱼ / mⱼᵢ = (nᵢ / dᵢ) / (nⱼ / dⱼ), in product form. -/
def potential (n d : ι → Int) : Prop :=
  ∀ i j, m i j * n j * d i = m j i * n i * d j

/-- Anchor o determines hᵢ = mᵢₒ / mₒᵢ. -/
theorem anchor (o : ι) :
    (∀ i j, balanced m o i j) ↔ potential m (fun i => m i o) (fun i => m o i) := by
  simp only [balanced, potential, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

/-- An arbitrary positive potential cancels around a triangle. -/
theorem cancel {n d : ι → Int} (hn : ∀ i, 0 < n i) (hd : ∀ i, 0 < d i)
    (h : potential m n d) (i j k : ι) : balanced m i j k := by
  have hprod :
      (m i j * n j * d i) * (m j k * n k * d j) * (m k i * n i * d k) =
      (m j i * n i * d j) * (m k j * n j * d k) * (m i k * n k * d i) := by
    rw [h i j, h j k, h k i]
  let f := (n i * d i) * (n j * d j) * (n k * d k)
  have hp (x : ι) : 0 < n x * d x := Int.mul_pos (hn x) (hd x)
  have hf : f ≠ 0 := Int.ne_of_gt (Int.mul_pos (Int.mul_pos (hp i) (hp j)) (hp k))
  unfold balanced
  apply Int.eq_of_mul_eq_mul_right hf
  simpa only [f, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] using hprod

/-- It suffices to test triangles containing one chosen observer. -/
theorem allTriangles (o : ι) (hm : ∀ i j, 0 < m i j) :
    (∀ i j, balanced m o i j) ↔ (∀ i j k, balanced m i j k) := by
  constructor
  · intro h
    exact cancel m (fun i => hm i o) (hm o) ((anchor m o).mp h)
  · exact fun h => h o

end Echoes

section Chord
def P (L R x : Int) := (L+x)*(R-x)

theorem midpoint (L R s : Int) :
    P L R s + P L R (-s) = 2*(P L R 0 - s*s) := by
  have twice (t : Int) : 2*t = t+t := by omega
  simp only [P, twice, Int.add_mul, Int.mul_sub, Int.mul_neg, Int.neg_mul,
    Int.zero_mul, Int.mul_zero]
  omega

theorem defect (L R s : Int) :
    P L R s ≤ P L R 0 - s*s ∨ P L R (-s) ≤ P L R 0 - s*s := by
  have := midpoint L R s
  omega

/-- A constant potential cannot give these three chord products.
The condition that ±s stay inside the chord is physical, not algebraic. -/
theorem nonconstant (L R s : Int) (hs : 0 < s) :
    P L R s ≠ P L R 0 ∨ P L R (-s) ≠ P L R 0 := by
  have hh := Int.mul_pos hs hs
  have := defect L R s
  omega

end Chord

#print axioms anchor
#print axioms cancel
#print axioms allTriangles
#print axioms midpoint
#print axioms defect
#print axioms nonconstant
end ObserverGravity.Cycle
