import ObserverGravity.LocalDiscovery

/-! T113, A116. Testing whether a fixed binary response law has *any*
finite width. Unlike learning under a locality promise, even eventual
yes/no classification on every input law is impossible here. -/
namespace ObserverGravity.LocalityTest

open DiscoveryLimit (Law Policy Log history beyond)
open LocalDiscovery (Width model observed finiteModel sharedHistory gate gateRead)

abbrev Judge := Log → Bool

/-- The four entries used by the observer's own gate stay fixed. -/
def SameHardware (base f : Law) := ∀ i, i < 4 → f i = base i

def AcceptsLocal (ask : Policy) (judge : Judge) (base : Law) :=
  ∀ f, SameHardware base f → (∃ r, Width f r) →
    ∃ N, ∀ n, N ≤ n → judge (history ask f n) = true

structure Stage where
  bound : Nat
  law : Law

/-- Force a violation at 2^b and then repeat the block of length 2^(b+1). -/
def patch (f : Law) (b : Nat) : Law :=
  model (fun i => if i = 2^b then !(f 0) else f i) (b+1)

private theorem patchRead (f : Law) (b i : Nat) (h : i ≤ 2^b) :
    patch f b i = if i = 2^b then !(f 0) else f i := by
  apply observed
  rw [Nat.pow_succ]
  have : 0 < 2^b := Nat.pow_pos (by decide)
  omega

variable (ask : Policy) (judge : Judge) (base : Law)

def cover (s : Stage) (n : Nat) := max s.bound (beyond (history ask s.law n))

def exponent (s : Stage) (n : Nat) := max n ((cover ask s n).log2 + 1)

private theorem space (s : Stage) (n : Nat) :
    cover ask s n < 2^(exponent ask s n) :=
  Nat.lt_of_lt_of_le Nat.lt_log2_self
    (Nat.pow_le_pow_right (by decide) (Nat.le_max_right _ _))

/-- The stage-n experiment uses n queries on the current finite-width
law. On yes, contradict all widths up to n outside the queried region.
On no, leave the provisional law unchanged. -/
def step (s : Stage) (n : Nat) : Stage :=
  let b := exponent ask s n
  ⟨2^b + 1, if judge (history ask s.law n) then patch s.law b else s.law⟩

def build : Nat → Stage
  | 0 => ⟨4, model base 2⟩
  | n+1 => step ask judge (build n) n

local notation "S" => build ask judge base

private theorem stageSize (n : Nat) : n+4 ≤ (S n).bound := by
  induction n with
  | zero => exact Nat.le_refl _
  | succ n ih =>
    have h := space ask (S n) n
    unfold cover at h
    change n+1+4 ≤ 2^(exponent ask (S n) n) + 1
    omega

private theorem stepRead (s : Stage) (n i : Nat) (hi : i < cover ask s n) :
    (step ask judge s n).law i = s.law i := by
  have small := Nat.lt_trans hi (space ask s n)
  unfold step
  dsimp only
  split
  · rw [patchRead _ _ _ (Nat.le_of_lt small), if_neg (Nat.ne_of_lt small)]
  · rfl

private theorem frozen (n i : Nat) (hi : i < (S n).bound) (m : Nat) (le : n ≤ m) :
    i < (S m).bound ∧ (S m).law i = (S n).law i := by
  induction le with
  | refl => exact ⟨hi, rfl⟩
  | @step m _ ih =>
    have small : i < cover ask (S m) m := Nat.lt_of_lt_of_le ih.1 (Nat.le_max_left _ _)
    refine ⟨?_, (stepRead ask judge (S m) m i small).trans ih.2⟩
    exact Nat.lt_succ_of_lt (Nat.lt_trans small (space ask (S m) m))

/-- A single static law. Computing entry i requires i+1 stages,
each with finitely many calls to the supplied policy and classifier. -/
def target : Law := fun i => (S (i+1)).law i

private theorem agrees (n i : Nat) (hi : i < (S n).bound) :
    target ask judge base i = (S n).law i := by
  have bound := stageSize ask judge base (i+1)
  have l := frozen ask judge base (i+1) i (by omega) (max (i+1) n) (Nat.le_max_left _ _)
  have r := frozen ask judge base n i hi (max (i+1) n) (Nat.le_max_right _ _)
  exact l.2.symm.trans r.2

private theorem stageHardware (n : Nat) : SameHardware base (S n).law := by
  intro i hi
  exact (frozen ask judge base 0 i hi n (Nat.zero_le n)).2.trans (observed base 2 i hi)

theorem sameBase : SameHardware base (target ask judge base) := by
  intro i hi
  exact stageHardware ask judge base (i+1) i hi

theorem sameGate : gate (target ask judge base) = gate base :=
  gateRead (sameBase ask judge base)

private theorem stageLocal (n : Nat) : ∃ r, Width (S n).law r := by
  induction n with
  | zero => exact ⟨2, finiteModel base 2⟩
  | succ n ih =>
    rw [build]
    unfold step
    dsimp only
    split
    · exact ⟨_, finiteModel _ _⟩
    · exact ih

theorem sameExperiment (n : Nat) :
    history ask (target ask judge base) n = history ask (S n).law n := by
  refine sharedHistory _ _ _ _ (cover ask (S n) n) (Nat.le_max_right _ _) ?_
  intro i hi
  have small := Nat.lt_trans hi (space ask (S n) n)
  exact (agrees ask judge base (n+1) i (Nat.lt_succ_of_lt small)).trans
    (stepRead ask judge (S n) n i hi)

private theorem stays (N : Nat)
    (reject : ∀ n, N ≤ n → judge (history ask (S n).law n) ≠ true)
    (n : Nat) (ge : N ≤ n) : (S n).law = (S N).law := by
  induction ge with
  | refl => rfl
  | @step m le ih =>
    rw [build]
    simp only [step, if_neg (reject m le)]
    exact ih

/-- If yes never recurred, the candidate would remain a single
finite-width law forever, contrary to acceptance on that law. -/
theorem cofinalYes (ok : AcceptsLocal ask judge base) (N : Nat) :
    ∃ n, N ≤ n ∧ judge (history ask (target ask judge base) n) = true := by
  apply Classical.byContradiction
  intro no
  have reject : ∀ n, N ≤ n → judge (history ask (S n).law n) ≠ true := by
    intro n h eq
    exact no ⟨n, h, by rw [sameExperiment, eq]⟩
  obtain ⟨M, yes⟩ := ok _ (stageHardware ask judge base N) (stageLocal ask judge base N)
  apply reject (max M N) (Nat.le_max_right _ _)
  rw [stays ask judge base N reject _ (Nat.le_max_right _ _)]
  exact yes _ (Nat.le_max_left _ _)

theorem notLocal (ok : AcceptsLocal ask judge base) :
    ¬ ∃ r, Width (target ask judge base) r := by
  rintro ⟨r, hr⟩
  obtain ⟨n, large, yes⟩ := cofinalYes ask judge base ok r
  rw [sameExperiment] at yes
  let b := exponent ask (S n) n
  have rb : r ≤ b := Nat.le_trans large (Nat.le_max_left _ _)
  have bad := hr (2^b)
  rw [Nat.mod_eq_zero_of_dvd (Nat.pow_dvd_pow 2 rb)] at bad
  have far := agrees ask judge base (n+1) (2^b) (Nat.lt_succ_self _)
  rw [build, step] at far
  dsimp only at far
  rw [if_pos yes, patchRead _ _ _ (Nat.le_refl _), if_pos rfl] at far
  have near : target ask judge base 0 = (S n).law 0 :=
    agrees ask judge base n 0 (by have := stageSize ask judge base n; omega)
  rw [far, near] at bad
  simp at bad

theorem noClassifier :
    ¬ (∀ f, SameHardware base f → ∃ N, ∀ n, N ≤ n →
        (judge (history ask f n) = true ↔ ∃ r, Width f r)) := by
  intro all
  have ok : AcceptsLocal ask judge base := by
    intro f hw localLaw
    obtain ⟨N, stable⟩ := all f hw
    exact ⟨N, fun n hn => (stable n hn).mpr localLaw⟩
  obtain ⟨N, stable⟩ := all _ (sameBase ask judge base)
  obtain ⟨n, hn, yes⟩ := cofinalYes ask judge base ok N
  exact notLocal ask judge base ok ((stable n hn).mp yes)

#print axioms sameBase
#print axioms sameGate
#print axioms sameExperiment
#print axioms cofinalYes
#print axioms notLocal
#print axioms noClassifier

end ObserverGravity.LocalityTest
