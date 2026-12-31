import Std

/-!
Balanced incidence band on a finite list of axes. Use integer coupling
amplitudes g and a common denominator D > 0 for cosines c/D and sines t/D.
The polynomial identities do not need D positive. The dispersion law,
differentiation, real momenta and limits are external.
-/
namespace ObserverGravity.Incidence

abbrev sq (x : Int) := x*x

private theorem nonneg (x : Int) : 0 ≤ sq x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

section Axes
variable {ι : Type} (xs : List ι)

def total (f : ι → Int) := (xs.map f).sum

private theorem sumNonneg (f : ι → Int) : 0 ≤ total xs (fun i => sq (f i)) := by
  induction xs with
  | nil => exact Int.le_refl _
  | cons i xs ih => exact Int.add_nonneg (nonneg (f i)) ih

private theorem sumZero (f : ι → Int) :
    total xs (fun i => sq (f i)) = 0 ↔ ∀ i ∈ xs, f i = 0 := by
  induction xs with
  | nil => simp [total]
  | cons i xs ih =>
    rw [List.forall_mem_cons, ← ih]
    change sq (f i) + total xs (fun j => sq (f j)) = 0 ↔ _
    have h := sumNonneg xs f
    have k := nonneg (f i)
    have hz : sq (f i) = 0 ↔ f i = 0 := by simp [sq, Int.mul_eq_zero]
    rw [← hz]
    constructor
    · intro z
      exact ⟨by omega, by omega⟩
    · rintro ⟨hx, hy⟩
      rw [hx, hy, Int.add_zero]

variable (g c : ι → Int) (D : Int)

/-- D² times the squared frequency. -/
def frequencySq := total xs fun i => 2 * sq (g i) * D * (D - c i)

/-- At positive frequency and nonzero couplings, dividing this by
`frequencySq` gives the sum of squared group velocities weighted by 1/gᵢ². -/
def weighted := total xs fun i => sq (g i) * (sq D - sq (c i))

theorem residual :
    frequencySq xs g c D - weighted xs g c D =
      total xs (fun i => sq (g i * (D - c i))) := by
  induction xs with
  | nil => rfl
  | cons i xs ih =>
    have twice (x : Int) : 2*x = x+x := by omega
    simp only [frequencySq, weighted, total, List.map_cons, List.sum_cons, sq, twice,
      Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_assoc,
      Int.mul_comm, Int.mul_left_comm] at ih ⊢
    omega

theorem bound : weighted xs g c D ≤ frequencySq xs g c D := by
  have := sumNonneg xs (fun i => g i * (D - c i))
  rw [← residual] at this
  omega

theorem saturation :
    weighted xs g c D = frequencySq xs g c D ↔ ∀ i ∈ xs, g i = 0 ∨ D = c i := by
  rw [eq_comm, ← Int.sub_eq_zero, residual, sumZero]
  simp only [Int.mul_eq_zero, Int.sub_eq_zero]

theorem strict (h : 0 < frequencySq xs g c D) :
    weighted xs g c D < frequencySq xs g c D := by
  have le := bound xs g c D
  suffices weighted xs g c D ≠ frequencySq xs g c D by omega
  intro eq
  have zero := (saturation xs g c D).mp eq
  have z : frequencySq xs g c D = 0 := by
    clear h le eq
    induction xs with
    | nil => rfl
    | cons i xs ih =>
      obtain ⟨head, tail⟩ := List.forall_mem_cons.mp zero
      change 2 * sq (g i) * D * (D - c i) + frequencySq xs g c D = 0
      rw [ih tail]
      rcases head with e | e <;> simp [e, sq]
  omega

theorem cauchy (x y : ι → Int) :
    sq (total xs (fun i => x i * y i)) ≤
      total xs (fun i => sq (x i)) * total xs (fun i => sq (y i)) := by
  have quad (u v : Int) :
      2 * (u * v * total xs (fun i => x i * y i)) ≤
        sq u * total xs (fun i => sq (y i)) + sq v * total xs (fun i => sq (x i)) := by
    induction xs with
    | nil => simp [total]
    | cons i xs ih =>
      have pos := nonneg (u * y i - v * x i)
      have twice (a : Int) : 2*a = a+a := by omega
      simp only [total, List.map_cons, List.sum_cons, sq, twice, Int.sub_mul, Int.mul_sub,
        Int.mul_add, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at pos ih ⊢
      omega
  have nn := sumNonneg xs x
  rcases (show 0 = total xs (fun i => sq (x i)) ∨
      0 < total xs (fun i => sq (x i)) by omega) with hz | hp
  · have zero := (sumZero xs x).mp hz.symm
    rw [← hz, Int.zero_mul]
    clear hz quad nn
    induction xs with
    | nil => exact Int.le_refl _
    | cons i xs ih =>
      obtain ⟨head, tail⟩ := List.forall_mem_cons.mp zero
      simpa [total, head] using ih tail
  · apply Int.le_of_mul_le_mul_left _ hp
    have h := quad (total xs (fun i => sq (x i))) (total xs (fun i => x i * y i))
    simp only [sq, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at h ⊢
    omega

/-- Cleared directional bound (p · ∇ω)² ≤ ∑ gᵢ² pᵢ². -/
theorem directional (t p : ι → Int)
    (circle : ∀ i ∈ xs, sq (c i) + sq (t i) = sq D) :
    sq (total xs (fun i => sq (g i) * p i * t i)) ≤
      total xs (fun i => sq (g i * p i)) * frequencySq xs g c D := by
  have sinSq : total xs (fun i => sq (g i * t i)) = weighted xs g c D := by
    induction xs with
    | nil => rfl
    | cons i xs ih =>
      obtain ⟨head, tail⟩ := List.forall_mem_cons.mp circle
      have h : sq D - sq (c i) = sq (t i) := by omega
      simp only [weighted, total, List.map_cons, List.sum_cons, h] at ih ⊢
      rw [ih tail]
      simp only [sq, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h := cauchy xs (fun i => g i * p i) (fun i => g i * t i)
  rw [sinSq] at h
  apply Int.le_trans _ (Int.mul_le_mul_of_nonneg_left (bound xs g c D)
    (sumNonneg xs (fun i => g i * p i)))
  simpa only [sq, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] using h

end Axes

/-- On the unit-coupling axis the squared speed is n²/(n²+1). -/
theorem nearSharp (n : Int) :
    let D := sq n + 1
    let c := sq n - 1
    let g := fun (_ : Int) => (1 : Int)
    sq c + sq (2*n) = sq D ∧ 0 < frequencySq [c] g id D ∧
      D * weighted [c] g id D = sq n * frequencySq [c] g id D := by
  have circle : sq (sq n - 1) + sq (2*n) = sq (sq n + 1) := by
    have twice (x : Int) : 2*x = x+x := by omega
    simp only [sq, twice, Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add,
      Int.one_mul, Int.mul_one]
    omega
  refine ⟨circle, ?_, ?_⟩
  · have pos : 0 < sq n + 1 := by have := nonneg n; omega
    simp only [frequencySq, total, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil,
      id, Int.add_zero, show sq 1 = 1 by decide, Int.mul_one]
    exact Int.mul_pos (Int.mul_pos (by decide) pos) (by omega)
  · have gap : sq (sq n + 1) - sq (sq n - 1) = 4 * sq n := by
      rw [show sq (2*n) = 4 * sq n by
        simp only [sq, show (4 : Int) = 2*2 by decide, Int.mul_assoc, Int.mul_comm,
          Int.mul_left_comm]] at circle
      omega
    simp only [weighted, frequencySq, total, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, id, Int.add_zero, show sq 1 = 1 by decide, Int.mul_one, Int.one_mul,
      gap, show sq n + 1 - (sq n - 1) = 2 by omega, show (4 : Int) = 2*2 by decide,
      Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

section SingleAxis
/-!
Here G is the stiffness (squared coupling), M is the squared mass,
and s is a candidate squared speed. These three use the same scale.
For G, M > 0 the physical root of s M = (G - s)² has 0 < s < G.
-/
variable (G M s : Int)

def energySq (D c : Int) := M * sq D + 2 * G * D * (D - c)

theorem axisResidual (root : s * M = sq (G - s)) (D c : Int) :
    s * energySq G M D c - sq G * (sq D - sq c) = sq (G * c - s * D) := by
  rw [energySq, Int.mul_add, ← Int.mul_assoc, root]
  have twice (x : Int) : 2*x = x+x := by omega
  simp only [sq, twice, Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
    Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  omega

theorem axisBound (root : s * M = sq (G - s)) (D c : Int) :
    sq G * (sq D - sq c) ≤ s * energySq G M D c ∧
    (sq G * (sq D - sq c) = s * energySq G M D c ↔ G * c = s * D) := by
  constructor
  · have := axisResidual G M s root D c
    have := nonneg (G * c - s * D)
    omega
  · rw [eq_comm, ← Int.sub_eq_zero, axisResidual G M s root]
    simp [sq, Int.mul_eq_zero, Int.sub_eq_zero]

/-- The grid point (D,c) = (G,s) gives admissible cosine and positive
denominator for the smaller root. The zero-mass cusp is excluded. -/
theorem axisSharp (root : s * M = sq (G - s)) (hm : 0 < M)
    (hs : 0 < s) (hg : s < G) :
    0 < energySq G M G s ∧ sq G * (sq G - sq s) = s * energySq G M G s := by
  have pos : 0 < G := by omega
  have gg := Int.mul_pos pos pos
  have gap := Int.sub_pos_of_lt hg
  constructor
  · unfold energySq
    exact Int.add_pos (Int.mul_pos hm gg)
      (Int.mul_pos (Int.mul_pos (Int.mul_pos (by decide) pos) pos) gap)
  · exact (axisBound G M s root G s).2.mpr (Int.mul_comm _ _)

end SingleAxis

#print axioms residual
#print axioms bound
#print axioms saturation
#print axioms strict
#print axioms cauchy
#print axioms directional
#print axioms nearSharp
#print axioms axisResidual
#print axioms axisBound
#print axioms axisSharp
end ObserverGravity.Incidence
