import Std

/-!
A conditional record is advanced by T, e.g. unitary conjugation.
Periodicity uses only invariance of its unnormalized sum and additive
cancellation. The spectral comparison below uses integer amplitudes
after clearing denominators. Phase gaps, positivity of density matrices,
and reduction to amplitude lists are separate analytic arguments.
-/
namespace ObserverGravity.ModularClock

section Orbit
variable {A : Type} [Zero A] [Add A] (T : A → A) (x : A)

def tick : Nat → A
  | 0 => x
  | n+1 => T (tick n)

def sweep : Nat → A
  | 0 => 0
  | n+1 => tick T x n + sweep n

theorem telescope (add : ∀ a b, T (a + b) = T a + T b) (zero : T 0 = 0)
    (swap : ∀ a b c : A, a + (b + c) = b + (a + c)) (n : Nat) :
    x + T (sweep T x n) = tick T x n + sweep T x n := by
  induction n with
  | zero => simp only [sweep, tick, zero]
  | succ n ih =>
    rw [sweep, add, swap, ih, tick]

/-- Invariance under one advance implies a full return after n ticks. -/
theorem periodic (add : ∀ a b, T (a + b) = T a + T b) (zero : T 0 = 0)
    (swap : ∀ a b c : A, a + (b + c) = b + (a + c))
    (cancel : ∀ a b c : A, a + c = b + c → a = b)
    {n : Nat} (fixed : T (sweep T x n) = sweep T x n) : tick T x n = x := by
  have h := telescope T x add zero swap n
  rw [fixed] at h
  exact cancel _ _ _ h.symm

end Orbit

section Amplitudes
variable {ι : Type} (xs : List ι) (x y r : ι → Int)

def total (f : ι → Int) := (xs.map f).sum

/-- Cleared inequality between r-averages with weights x and y.
The premise is automatic if r and x/y are ordered the same way,
with y positive. -/
theorem weighted
    (order : ∀ i ∈ xs, ∀ j ∈ xs, 0 ≤ (x i*y j - x j*y i)*(r i-r j)) :
    total xs x * total xs (fun i => y i*r i) ≤
    total xs y * total xs (fun i => x i*r i) := by
  have row (i : ι) (hi : i ∈ xs) :
      x i*r i * total xs y + y i * total xs (fun j => x j*r j) ≥
      y i*r i * total xs x + x i * total xs (fun j => y j*r j) := by
    have ord := order i hi
    clear hi order
    induction xs with
    | nil => simp [total]
    | cons j js ih =>
      obtain ⟨head, tail⟩ := List.forall_mem_cons.mp ord
      have h := ih tail
      simp only [total, List.map_cons, List.sum_cons, Int.mul_add, Int.mul_sub, Int.sub_mul,
        Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at head h ⊢
      omega
  have sumRows (ys : List ι) (sub : ∀ i ∈ ys, i ∈ xs) :
      total ys (fun i => x i*r i) * total xs y + total ys y * total xs (fun j => x j*r j) ≥
      total ys (fun i => y i*r i) * total xs x + total ys x * total xs (fun j => y j*r j) := by
    induction ys with
    | nil => simp [total]
    | cons j js ih =>
      obtain ⟨head, tail⟩ := List.forall_mem_cons.mp sub
      have h := ih tail
      have k := row j head
      simp only [total, List.map_cons, List.sum_cons, Int.add_mul] at k h ⊢
      omega
  have h := sumRows xs (fun _ hi => hi)
  simp only [Int.mul_comm] at h ⊢
  omega

/-- For nonnegative descending amplitudes x and y with decreasing x/y,
the squared coherent sum divided by the total squared weight is
smaller for x. Zeros padding x are allowed. -/
theorem spectral
    (sx : 0 ≤ total xs x) (sy : 0 ≤ total xs y)
    (ox : ∀ i ∈ xs, ∀ j ∈ xs, 0 ≤ (x i*y j - x j*y i)*(x i-x j))
    (oy : ∀ i ∈ xs, ∀ j ∈ xs, 0 ≤ (x i*y j - x j*y i)*(y i-y j)) :
    total xs x * total xs x * total xs (fun i => y i*y i) ≤
    total xs y * total xs y * total xs (fun i => x i*x i) := by
  have hy := Int.mul_le_mul_of_nonneg_left (weighted xs x y y oy) sx
  have hx := Int.mul_le_mul_of_nonneg_left (weighted xs x y x ox) sy
  have hcomm : (fun i => y i * x i) = (fun i => x i * y i) :=
    funext (fun _ => Int.mul_comm _ _)
  rw [hcomm] at hx
  simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at hx hy ⊢
  exact Int.le_trans hy hx

end Amplitudes

#print axioms telescope
#print axioms periodic
#print axioms weighted
#print axioms spectral
end ObserverGravity.ModularClock
