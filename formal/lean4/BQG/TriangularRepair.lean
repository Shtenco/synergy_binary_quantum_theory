import Mathlib

/-! OMEGA V. Finite block-triangular repair algebra.
The original amplitude, support, and norm certificates are external premises.
This does not assert the existence of the full regular kernel. -/
namespace BQG.TriangularRepair
set_option maxHeartbeats 0

theorem repair_preserves_prior {R : Type*} [Ring R]
    (a b x y c d : R)
    (hax : a*x=c) (hay : a*y=0)
    (hby : b*y=d-b*x) :
    a*(x+y)=c ∧ b*(x+y)=d := by
  constructor
  · rw [mul_add,hax,hay,add_zero]
  · rw [mul_add,hby]
    noncomm_ring

theorem two_stage_right_inverse {R : Type*} [Ring R]
    (a b t u r s : R)
    (hat : a*t=1) (hbu : b*u=1) (hau : a*u=0) :
    a*(t*r+u*(s-b*t*r))=r ∧
      b*(t*r+u*(s-b*t*r))=s := by
  apply repair_preserves_prior a b (t*r) (u*(s-b*t*r)) r s
  · calc
      a*(t*r) = (a*t)*r := by noncomm_ring
      _ = r := by rw [hat,one_mul]
  · calc
      a*(u*(s-b*t*r))=(a*u)*(s-b*t*r) := by noncomm_ring
      _ = 0 := by rw [hau,zero_mul]
  · calc
      b*(u*(s-b*t*r))=(b*u)*(s-b*t*r) := by noncomm_ring
      _ = s-b*(t*r) := by rw [hbu,one_mul]; noncomm_ring

def finiteSeries {R : Type*} [Ring R] (z : R) : ℕ → R
  | 0 => 0
  | k+1 => 1+z*finiteSeries z k

theorem finiteSeries_left {R : Type*} [Ring R] (z : R) (k : ℕ) :
    (1-z)*finiteSeries z k=1-z^k := by
  induction k with
  | zero => simp [finiteSeries]
  | succ k ih =>
    rw [finiteSeries, pow_succ']
    calc
      (1-z)*(1+z*finiteSeries z k) =
        (1-z)+z*((1-z)*finiteSeries z k) := by noncomm_ring
      _ = _ := by rw [ih]; noncomm_ring

theorem nilpotent_repair_inverse {R : Type*} [Ring R]
    (b t z : R) (n : ℕ) (hbt : b*t=1-z) (hz : z^n=0) :
    b*(t*finiteSeries z n)=1 := by
  calc
    _ = (b*t)*finiteSeries z n := by noncomm_ring
    _ = 1-z^n := by rw [hbt]; exact finiteSeries_left z n
    _ = 1 := by rw [hz,sub_zero]

theorem pow_lower_band {R : Type*} [Ring R] {n : ℕ}
    (m : Matrix (Fin n) (Fin n) R)
    (h : ∀ i j : Fin n, i.val ≤ j.val → m i j=0)
    (k : ℕ) (i j : Fin n) (hij : i.val < j.val+k) :
    (m^k) i j=0 := by
  induction k generalizing i j with
  | zero =>
    have hn : i ≠ j := by
      intro he
      subst j
      omega
    simp [pow_zero, Matrix.one_apply, hn]
  | succ k ih =>
    rw [pow_succ, Matrix.mul_apply]
    apply Finset.sum_eq_zero
    intro l _
    by_cases hl : i.val < l.val+k
    · rw [ih i l hl,zero_mul]
    · have hlj : l.val ≤ j.val := by omega
      rw [h l j hlj,mul_zero]

theorem strictly_lower_nilpotent {R : Type*} [Ring R] {n : ℕ}
    (m : Matrix (Fin n) (Fin n) R)
    (h : ∀ i j : Fin n, i.val ≤ j.val → m i j=0) :
    m^n=0 := by
  ext i j
  change (m^n) i j=0
  apply pow_lower_band m h n i j
  have hi := i.isLt
  omega

theorem orthogonal_gram_increment {R : Type*} [Ring R] [StarRing R]
    (x d : R) (h : star x*d=0) :
    star (x+d)*(x+d)=star x*x+star d*d := by
  have hs : star d*x=0 := by
    simpa only [star_mul,star_star,star_zero] using congrArg star h
  simp only [star_add, add_mul, mul_add, h, hs, add_zero, zero_add]

end BQG.TriangularRepair
