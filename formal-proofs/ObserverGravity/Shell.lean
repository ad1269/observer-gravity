import Std

/-!
Shell extraction in the commutant of a contact U.

At each stage a polynomial in ad_D², evaluated on the unpeeled
part of H + K, must isolate the next shell. Proving this polynomial
identity for the chosen Hamiltonian is a separate spectral argument.
Here we prove the implication, with an explicit noncommutative example.
-/
namespace ObserverGravity.Shell

variable {A : Type} [Zero A] [Mul A] [Add A] [Sub A]

structure Laws (A : Type) [Zero A] [Mul A] [Add A] [Sub A] : Prop where
  assoc : ∀ x y z : A, (x * y) * z = x * (y * z)
  madd : ∀ x y z : A, x * (y + z) = x * y + x * z
  addm : ∀ x y z : A, (x + y) * z = x * z + y * z
  msub : ∀ x y z : A, x * (y - z) = x * y - x * z
  subm : ∀ x y z : A, (x - y) * z = x * z - y * z
  cancel : ∀ {x y z : A}, x + y = x + z → y = z
  mzero : ∀ x : A, x * 0 = 0
  zerom : ∀ x : A, 0 * x = 0

def Comm (u x : A) := u * x = x * u
def ad (d x : A) := d * x - x * d

theorem times (r : Laws A) {u x y : A} (hx : Comm u x) (hy : Comm u y) :
    Comm u (x * y) := by
  unfold Comm at *
  rw [← r.assoc, hx, r.assoc, hy, r.assoc]

theorem plus (r : Laws A) {u x y : A} (hx : Comm u x) (hy : Comm u y) :
    Comm u (x + y) := by
  unfold Comm at *
  rw [r.madd, r.addm, hx, hy]

theorem bracket (r : Laws A) {u x y : A} (hx : Comm u x) (hy : Comm u y) :
    Comm u (ad x y) := by
  have h := times r hx hy
  have k := times r hy hx
  unfold ad Comm at *
  rw [r.msub, r.subm, h, k]

theorem peel (r : Laws A) {u x y : A} (ht : Comm u (x + y)) (hx : Comm u x) :
    Comm u y := by
  unfold Comm at *
  rw [r.madd, r.addm, hx] at ht
  exact r.cancel ht

/-- Coefficients in increasing degree. Scalar multiples of the identity are
central. Horner evaluation only uses addition, multiplication and subtraction. -/
def polynomial (d x : A) : List A → A
  | [] => 0
  | c :: tail => c * x + ad d (ad d (polynomial d x tail))

def Central (cs : List A) := ∀ c ∈ cs, ∀ u : A, Comm u c

theorem polynomialComm (r : Laws A) {u d x : A} (hd : Comm u d)
    (hx : Comm u x) {cs : List A} (hc : Central cs) :
    Comm u (polynomial d x cs) := by
  induction cs with
  | nil => exact (r.mzero u).trans (r.zerom u).symm
  | cons c cs ih =>
    have hc' : Central cs := fun a ha v => hc a (List.mem_cons_of_mem c ha) v
    exact plus r (times r (hc c (by simp) u) hx)
      (bracket r hd (bracket r hd (ih hc')))

def total (battery : A) : List A → A
  | [] => battery
  | x :: tail => x + total battery tail

/-- The certificates are independent of the contact. In particular the
initial support condition does not presume any commutation with K. -/
inductive Certificates (battery : A) : A → List A → Prop
  | done (d : A) : Certificates battery d []
  | next {d x : A} {xs cs : List A} (central : Central cs)
      (isolate : polynomial d (total battery (x :: xs)) cs = x)
      (rest : Certificates battery x xs) : Certificates battery d (x :: xs)

theorem batteryComm (r : Laws A) {u d battery : A} {xs : List A}
    (cert : Certificates battery d xs) (hd : Comm u d)
    (ht : Comm u (d + total battery xs)) : Comm u battery := by
  induction cert with
  | done => exact peel r ht hd
  | next hc isolate _ ih =>
    have hr := peel r ht hd
    have h := polynomialComm r hd hr hc
    rw [isolate] at h
    exact ih h hr


/- A two-dimensional check that extraction need not assume the shell
it extracts commutes with D. The identity remainder models one fixed
battery eigenspace. -/
structure Mat where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq

instance : Zero Mat := ⟨⟨0,0,0,0⟩⟩
instance : Add Mat := ⟨fun x y =>
  ⟨x.a+y.a, x.b+y.b, x.c+y.c, x.d+y.d⟩⟩
instance : Sub Mat := ⟨fun x y =>
  ⟨x.a-y.a, x.b-y.b, x.c-y.c, x.d-y.d⟩⟩
instance : Mul Mat := ⟨fun x y =>
  ⟨x.a*y.a+x.b*y.c, x.a*y.b+x.b*y.d, x.c*y.a+x.d*y.c, x.c*y.b+x.d*y.d⟩⟩

private theorem matZero : (0 : Mat) = ⟨0,0,0,0⟩ := rfl
private theorem matAdd (x y : Mat) :
    x+y = ⟨x.a+y.a, x.b+y.b, x.c+y.c, x.d+y.d⟩ := rfl
private theorem matSub (x y : Mat) :
    x-y = ⟨x.a-y.a, x.b-y.b, x.c-y.c, x.d-y.d⟩ := rfl
private theorem matMul (x y : Mat) :
    x*y = ⟨x.a*y.a+x.b*y.c, x.a*y.b+x.b*y.d, x.c*y.a+x.d*y.c, x.c*y.b+x.d*y.d⟩ := rfl

theorem matrixLaws : Laws Mat where
  assoc := by
    rintro ⟨a,b,c,d⟩ ⟨e,f,g,h⟩ ⟨i,j,k,l⟩
    simp [matMul, Int.add_mul, Int.mul_add, Int.mul_assoc]
    omega
  madd := by
    rintro ⟨a,b,c,d⟩ ⟨e,f,g,h⟩ ⟨i,j,k,l⟩
    simp [matMul, matAdd, Int.mul_add]
    omega
  addm := by
    rintro ⟨a,b,c,d⟩ ⟨e,f,g,h⟩ ⟨i,j,k,l⟩
    simp [matMul, matAdd, Int.add_mul]
    omega
  msub := by
    rintro ⟨a,b,c,d⟩ ⟨e,f,g,h⟩ ⟨i,j,k,l⟩
    simp [matMul, matSub, Int.mul_sub]
    omega
  subm := by
    rintro ⟨a,b,c,d⟩ ⟨e,f,g,h⟩ ⟨i,j,k,l⟩
    simp [matMul, matSub, Int.sub_mul]
    omega
  cancel := by
    rintro ⟨a,b,c,d⟩ ⟨e,f,g,h⟩ ⟨i,j,k,l⟩
    simp [matAdd]
  mzero := by
    rintro ⟨a,b,c,d⟩
    simp [matMul, matZero]
  zerom := by
    rintro ⟨a,b,c,d⟩
    simp [matMul, matZero]

def P : Mat := ⟨1,0,0,0⟩
def X : Mat := ⟨0,1,1,0⟩
def I : Mat := ⟨1,0,0,1⟩

theorem exampleCertificate : Certificates I P [X] ∧ ¬ Comm P X := by
  constructor
  · refine .next (cs := [0,I]) ?_ (by decide) (.done X)
    intro c hc v
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hc
    rcases hc with rfl | rfl
    · exact (matrixLaws.mzero v).trans (matrixLaws.zerom v).symm
    · rcases v with ⟨a,b,c,d⟩
      simp [Comm, I, matMul]
  · unfold Comm
    decide

#print axioms polynomialComm
#print axioms batteryComm
#print axioms matrixLaws
#print axioms exampleCertificate
end ObserverGravity.Shell
