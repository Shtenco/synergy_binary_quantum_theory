import BQG.Core
import BQG.V4Data

/-! V4 exact finite Euclidean K5 spectral gaps. The data file contains a
rational normal form for the archived active block and annihilators for all
25 nonzero small blocks. The 38 remaining one-dimensional blocks are zero.
All eigenvalues here refer to the original finite master normalization. -/
namespace BQG.V4
open scoped Matrix
set_option maxHeartbeats 0
set_option maxRecDepth 20000

noncomputable section
abbrev RMat (n : Nat) := Matrix (Fin n) (Fin n) ℝ

def realMat {n : Nat} (M : QMat n) : RMat n := fun i j => (M i j : ℝ)

theorem realMat_mul {n : Nat} (M N : QMat n) :
    realMat (M*N) = realMat M * realMat N := by
  ext i j
  simp [realMat, Matrix.mul_apply]

theorem realMat_one (n : Nat) : realMat (1 : QMat n) = 1 := by
  ext i j
  by_cases h : i = j <;> simp [realMat, Matrix.one_apply, h]

theorem realMat_zero (n : Nat) : realMat (0 : QMat n) = 0 := by
  ext i j
  simp [realMat]

theorem realMat_sub {n : Nat} (M N : QMat n) :
    realMat (M-N) = realMat M - realMat N := by
  ext i j
  simp [realMat]

theorem realMat_smul {n : Nat} (a : ℚ) (M : QMat n) :
    realMat (a • M) = (a : ℝ) • realMat M := by
  ext i j
  simp [realMat, Matrix.smul_apply, smul_eq_mul]

def Eigen {n : Nat} (M : RMat n) (l : ℝ) : Prop :=
  ∃ x : Fin n → ℝ, x ≠ 0 ∧ M.mulVec x = l • x

theorem nonzero_coordinate {n : Nat} {x : Fin n → ℝ} (hx : x ≠ 0) :
    ∃ i, x i ≠ 0 := by
  classical
  by_contra h
  apply hx
  funext i
  by_contra hi
  exact h ⟨i, hi⟩

/-- Explicit inverse and intertwiner: equality of the real eigenvalue sets. -/
theorem eigen_transport {n : Nat} (A B C U : RMat n) (l : ℝ)
    (hAB : A*B=B*C) (hBU : B*U=1) (hUB : U*B=1) :
    Eigen A l ↔ Eigen C l := by
  have hUA : U*A=C*U := by
    calc
      U*A = (U*A)*(B*U) := by rw [hBU, mul_one]
      _ = U*(A*B)*U := by noncomm_ring
      _ = U*(B*C)*U := by rw [hAB]
      _ = (U*B)*C*U := by noncomm_ring
      _ = _ := by rw [hUB, one_mul]
  constructor
  · rintro ⟨x,hx,he⟩
    refine ⟨U.mulVec x, ?_, ?_⟩
    · intro hzero
      apply hx
      calc
        x = (B*U).mulVec x := by rw [hBU, Matrix.one_mulVec]
        _ = B.mulVec (U.mulVec x) := (Matrix.mulVec_mulVec x B U).symm
        _ = 0 := by rw [hzero, Matrix.mulVec_zero]
    · calc
        C.mulVec (U.mulVec x) = (C*U).mulVec x := Matrix.mulVec_mulVec x C U
        _ = (U*A).mulVec x := by rw [hUA]
        _ = U.mulVec (A.mulVec x) := (Matrix.mulVec_mulVec x U A).symm
        _ = l • U.mulVec x := by rw [he, Matrix.mulVec_smul]
  · rintro ⟨x,hx,he⟩
    refine ⟨B.mulVec x, ?_, ?_⟩
    · intro hzero
      apply hx
      calc
        x = (U*B).mulVec x := by rw [hUB, Matrix.one_mulVec]
        _ = U.mulVec (B.mulVec x) := (Matrix.mulVec_mulVec x U B).symm
        _ = 0 := by rw [hzero, Matrix.mulVec_zero]
    · calc
        A.mulVec (B.mulVec x) = (A*B).mulVec x := Matrix.mulVec_mulVec x A B
        _ = (B*C).mulVec x := by rw [hAB]
        _ = B.mulVec (C.mulVec x) := (Matrix.mulVec_mulVec x B C).symm
        _ = l • B.mulVec x := by rw [he, Matrix.mulVec_smul]

theorem active_eigen_normal (l : ℝ) :
    Eigen (realMat active) l ↔ Eigen (realMat normalForm) l := by
  apply eigen_transport (realMat active) (realMat basis) (realMat normalForm)
    (realMat basisInv) l
  · simpa only [realMat_mul] using congrArg (realMat (n:=32)) active_intertwines
  · simpa only [realMat_mul, realMat_one] using congrArg (realMat (n:=32)) basis_right_inverse
  · simpa only [realMat_mul, realMat_one] using congrArg (realMat (n:=32)) basis_left_inverse

theorem normal_action (x : Fin 32 → ℝ) (i : Fin 32) :
    (realMat normalForm).mulVec x i =
      (diagonal i : ℝ) * x i + (coupling i : ℝ) * x (partner i) := by
  classical
  have hentry (j : Fin 32) : realMat normalForm i j =
      (if j=i then (diagonal i : ℝ) else 0) +
      (if j=partner i then (coupling i : ℝ) else 0) := by
    have castConditional (p : Prop) [Decidable p] (z : ℤ) :
        ((if p then (z : ℚ) else 0 : ℚ) : ℝ) =
          (if p then (z : ℝ) else 0) := by
      by_cases h : p <;> simp [h]
    unfold realMat normalForm
    rw [Rat.cast_add, castConditional, castConditional]
  simp [Matrix.mulVec, dotProduct, hentry, add_mul, ite_mul, Finset.sum_add_distrib]

end

/-- Discrete structure of the exact rational normal form. -/
theorem diagonal_lower : ∀ i : Fin 32, coupling i = 0 →
    diagonal i = 0 ∨ 192 ≤ diagonal i := by decide

theorem partner_facts : ∀ i : Fin 32, coupling i ≠ 0 →
    diagonal i = 240 ∧ diagonal (partner i) = 240 ∧
    partner (partner i) = i ∧ coupling i * coupling (partner i) = 16128 := by decide

noncomputable section

def activeGapScaled : ℝ := 240 - 48 * Real.sqrt 7

theorem sqrt7_bounds : 1 ≤ Real.sqrt 7 ∧ Real.sqrt 7 < 3 := by
  have hs := Real.sq_sqrt (show (0:ℝ) ≤ 7 by norm_num)
  have hn := Real.sqrt_nonneg (7:ℝ)
  constructor
  · by_contra! h
    have hprod : 0 ≤ (1-Real.sqrt 7)*(1+Real.sqrt 7) :=
      mul_nonneg (by linarith) (by linarith)
    nlinarith [hs,hprod]
  · nlinarith [hs, sq_nonneg (Real.sqrt 7 - 3)]

theorem activeGapScaled_bounds : 48 < activeGapScaled ∧ activeGapScaled ≤ 192 := by
  have hs := sqrt7_bounds
  unfold activeGapScaled
  exact ⟨by linarith [hs.2], by linarith [hs.1]⟩

/-- The exact lower nonzero root of the archived active normal form. -/
theorem normal_positive_gap (l : ℝ) (hl : 0 < l)
    (h : Eigen (realMat normalForm) l) : activeGapScaled ≤ l := by
  obtain ⟨x,hx,he⟩ := h
  obtain ⟨i,hi⟩ := nonzero_coordinate hx
  have row (j : Fin 32) : (diagonal j : ℝ)*x j +
      (coupling j : ℝ)*x (partner j) = l*x j := by
    have hh := congrFun he j
    rw [normal_action] at hh
    simpa only [Pi.smul_apply, smul_eq_mul] using hh
  by_cases hz : coupling i = 0
  · have r := row i
    rw [hz] at r
    norm_num only [Int.cast_zero, zero_mul, add_zero] at r
    have hp : ((diagonal i : ℝ)-l)*x i = 0 := by linear_combination r
    have hd := (mul_eq_zero.mp hp).resolve_right hi
    rcases diagonal_lower i hz with h0 | h192
    · norm_num [h0] at hd
      linarith
    · have h192r : (192:ℝ) ≤ (diagonal i:ℝ) := by exact_mod_cast h192
      linarith [activeGapScaled_bounds.2]
  · obtain ⟨hd,hdp,hpp,hc⟩ := partner_facts i hz
    have r1 : 240*x i + (coupling i:ℝ)*x (partner i) = l*x i := by
      simpa [hd] using row i
    have r2 : 240*x (partner i) + (coupling (partner i):ℝ)*x i = l*x (partner i) := by
      simpa [hdp,hpp] using row (partner i)
    have hcR : (coupling i:ℝ)*(coupling (partner i):ℝ) = 16128 := by exact_mod_cast hc
    have hpoly : ((l-240)^2-16128)*x i = 0 := by
      calc
        _ = ((l-240)^2-(coupling i:ℝ)*(coupling (partner i):ℝ))*x i := by rw [hcR]
        _ = 0 := by linear_combination (240-l)*r1 - (coupling i:ℝ)*r2
    have hroot := (mul_eq_zero.mp hpoly).resolve_right hi
    have hs := Real.sq_sqrt (show (0:ℝ) ≤ 7 by norm_num)
    have hf : (l-(240-48*Real.sqrt 7))*(l-(240+48*Real.sqrt 7)) = 0 := by
      linear_combination hroot - 2304*hs
    rcases mul_eq_zero.mp hf with ha | hb <;>
      unfold activeGapScaled <;> linarith [Real.sqrt_nonneg (7:ℝ)]

/-- A nonzero eigenvector in the first quadratic pair attains the lower root. -/
def activeMinVec : Fin 32 → ℝ := fun i =>
  match i.val with
  | 22 => -Real.sqrt 7
  | 23 => 1
  | _ => 0

theorem normal_gap_attained : Eigen (realMat normalForm) activeGapScaled := by
  refine ⟨activeMinVec, ?_, ?_⟩
  · intro h
    have hh := congrFun h (23:Fin 32)
    change (1 : ℝ) = 0 at hh
    norm_num at hh
  · funext i
    rw [normal_action]
    change (diagonal i:ℝ)*activeMinVec i + (coupling i:ℝ)*activeMinVec (partner i) =
      activeGapScaled*activeMinVec i
    have hs := Real.sq_sqrt (show (0:ℝ) ≤ 7 by norm_num)
    fin_cases i <;> norm_num [diagonal,coupling,partner,activeMinVec,activeGapScaled] <;>
      nlinarith [hs]

theorem active_positive_gap (l : ℝ) (hl : 0 < l)
    (h : Eigen (realMat active) l) : activeGapScaled ≤ l :=
  normal_positive_gap l hl ((active_eigen_normal l).1 h)

theorem active_gap_attained : Eigen (realMat active) activeGapScaled :=
  (active_eigen_normal activeGapScaled).2 normal_gap_attained

theorem original_active_gap (l : ℝ) (hl : 0 < l)
    (h : Eigen (realMat active) (l/24)) : 5760-1152*Real.sqrt 7 ≤ l := by
  have hh := active_positive_gap (l/24) (by positivity) h
  unfold activeGapScaled at hh
  linarith

/-- Transfer the small-block annihilator from rational arithmetic to reals. -/
theorem real_small_annihilator (k : Fin 25) :
    let M := realMat (smallBlocks k)
    M*(M-(48:ℝ)•(1:RMat 4))*(M-(144:ℝ)•(1:RMat 4))*
      (M-(240:ℝ)•(1:RMat 4)) = 0 := by
  have h := congrArg (realMat (n:=4)) (small_blocks_annihilator k)
  simpa [smallAnnihilator, realMat_mul, realMat_sub, realMat_smul,
    realMat_one, realMat_zero] using h

theorem factor_action {n : Nat} (M : RMat n) (l a : ℝ) (x : Fin n → ℝ)
    (h : M.mulVec x = l • x) :
    (M-a•(1:RMat n)).mulVec x = (l-a) • x := by
  rw [Matrix.sub_mulVec, Matrix.smul_mulVec_assoc, Matrix.one_mulVec, h, sub_smul]

/-- All real positive roots of the 25 certified small-block annihilators
are at least 48 in the scaled convention. -/
theorem small_positive_gap (k : Fin 25) (l : ℝ) (hl : 0 < l)
    (h : Eigen (realMat (smallBlocks k)) l) : 48 ≤ l := by
  let M := realMat (smallBlocks k)
  obtain ⟨x,hx,he⟩ := h
  change M.mulVec x = l • x at he
  let F (a : ℝ) := M-a•(1:RMat 4)
  have hF (a : ℝ) : (F a).mulVec x = (l-a) • x := factor_action M l a x he
  have hz : M*F 48*F 144*F 240=0 := real_small_annihilator k
  have hval : (M*F 48*F 144*F 240).mulVec x = (l*(l-48)*(l-144)*(l-240)) • x := by
    simp only [← Matrix.mulVec_mulVec]
    simp only [hF, Matrix.mulVec_smul, he, smul_smul] <;> congr 1 <;> ring
  rw [hz, Matrix.zero_mulVec] at hval
  obtain ⟨i,hi⟩ := nonzero_coordinate hx
  have hh := congrFun hval i
  have hp : (l*(l-48)*(l-144)*(l-240))*x i=0 := by
    simpa only [Pi.zero_apply, Pi.smul_apply, smul_eq_mul] using hh.symm
  have hp0 := (mul_eq_zero.mp hp).resolve_right hi
  rcases mul_eq_zero.mp hp0 with hp1|hp1
  · rcases mul_eq_zero.mp hp1 with hp2|hp2
    · rcases mul_eq_zero.mp hp2 with hp3|hp3 <;> linarith
    · linarith
  · linarith

/-- Spectrum of the direct sum of the archived blocks, with the original
normalization restored. Zero padding of the small blocks adds only zero. -/
def OriginalSpectrum (l : ℝ) : Prop := l=0 ∨
  Eigen (realMat active) (l/24) ∨ ∃ k : Fin 25, Eigen (realMat (smallBlocks k)) (l/24)

theorem global_positive_gap (l : ℝ) (hl : 0 < l) (h : OriginalSpectrum l) :
    1152 ≤ l := by
  rcases h with h0 | ha | ⟨k,hk⟩
  · linarith
  · have hgap := active_positive_gap (l/24) (by positivity) ha
    linarith [activeGapScaled_bounds.1]
  · have hgap := small_positive_gap k (l/24) (by positivity) hk
    linarith

theorem global_gap_attained : OriginalSpectrum 1152 := by
  right; right
  refine ⟨0, ?_⟩
  let x : Fin 4 → ℝ := fun i => (gapWitness i:ℝ)
  refine ⟨x, ?_, ?_⟩
  · intro h
    obtain ⟨i,hi⟩ := gap_witness_nonzero
    have hh := congrFun h i
    change (gapWitness i:ℝ) = 0 at hh
    exact hi (by exact_mod_cast hh)
  · funext i
    have hh := congrArg (fun z : ℚ => (z:ℝ)) (gap_witness_equation i)
    simp only [Matrix.mulVec, dotProduct] at hh ⊢
    push_cast at hh
    norm_num [realMat, x, Pi.smul_apply, smul_eq_mul] at hh ⊢
    exact hh

/-- The original V4 gaps, with exact attainment. -/
theorem V4_exact_gaps :
    (∀ l : ℝ, 0 < l → OriginalSpectrum l → 1152 ≤ l) ∧
    OriginalSpectrum 1152 ∧
    (∀ l : ℝ, 0 < l → Eigen (realMat active) (l/24) →
      5760-1152*Real.sqrt 7 ≤ l) ∧
    Eigen (realMat active) ((5760-1152*Real.sqrt 7)/24) := by
  refine ⟨global_positive_gap, global_gap_attained, original_active_gap, ?_⟩
  have heq : (5760-1152*Real.sqrt 7)/24 = activeGapScaled := by
    unfold activeGapScaled
    ring
  rw [heq]
  exact active_gap_attained

end
end BQG.V4
