import Mathlib

/-! Algebraic gates for OMEGA II. Padded block identities apply in a ring
of operators. The 140D matrix arithmetic, Q4 locality/covariance and the
compact spectral theorem are separate analytic/computational evidence. -/
namespace BQG.CommonMaster
set_option maxHeartbeats 0

/-- A positive finite sum vanishes only termwise. -/
theorem master_zero_terms {ι : Type*} [Fintype ι]
    (r : ι → ℝ) (hn : ∀ i, 0 ≤ r i)
    (h : (∑ i, r i) = 0) (i : ι) : r i = 0 := by
  classical
  have hi : r i ≤ ∑ j, r j :=
    Finset.single_le_sum (fun j _ => hn j) (Finset.mem_univ i)
  linarith [hn i]

/-- Singular Schur elimination, retaining the complementary zero modes. -/
theorem schur_zero_forward {R : Type*} [Ring R]
    (a b c d s k x y : R)
    (hsd : s*d = 1-k) (hbk : b*k=0)
    (h1 : a*x+b*y=0) (h2 : c*x+d*y=0) :
    (a-b*s*c)*x=0 ∧ y=k*y-s*c*x := by
  have h0 : s*c*x+(1-k)*y=0 := by
    calc
      _ = s*(c*x+d*y) := by rw [← hsd]; noncomm_ring
      _ = 0 := by rw [h2, mul_zero]
  have hy : y=k*y-s*c*x := by
    calc
      _ = k*y-s*c*x+(s*c*x+(1-k)*y) := by noncomm_ring
      _ = _ := by rw [h0, add_zero]
  refine ⟨?_, hy⟩
  calc
    (a-b*s*c)*x = a*x+b*(k*y-s*c*x)-(b*k)*y := by noncomm_ring
    _ = a*x+b*y := by rw [hbk, zero_mul, sub_zero, ← hy]
    _ = 0 := h1

theorem schur_zero_backward {R : Type*} [Ring R]
    (a b c d s k x y : R)
    (hds : d*s=1-k) (hdk : d*k=0) (hkc : k*c=0)
    (hbk : b*k=0) (hx : (a-b*s*c)*x=0)
    (hy : y=k*y-s*c*x) : a*x+b*y=0 ∧ c*x+d*y=0 := by
  constructor
  · calc
      a*x+b*y = a*x+b*(k*y-s*c*x) := by rw [← hy]
      _ = (a-b*s*c)*x+(b*k)*y := by noncomm_ring
      _ = 0 := by rw [hx, hbk, zero_mul, add_zero]
  · calc
      c*x+d*y = c*x+d*(k*y-s*c*x) := by rw [← hy]
      _ = c*x+(d*k)*y-(d*s)*c*x := by noncomm_ring
      _ = c*x-(1-k)*c*x := by rw [hdk, hds, zero_mul, add_zero]
      _ = (k*c)*x := by noncomm_ring
      _ = 0 := by rw [hkc, zero_mul]

/-- The inherited dyadic-radius budget is below the conservative margin. -/
theorem spectator_radius_bound :
    (11676179 : ℚ)/(2^40)^2 < (4/(10^9 : ℚ))^2 ∧
    (2099/100000 : ℚ)+4/(10^9 : ℚ) < 21/1000 := by norm_num

theorem spectator_trace_bound :
    (3*2^12+2*2^10+6*2^8+4*2^4 : ℕ) = 15936 ∧
    (2^16-15936 : ℕ) = 16*3100 := by decide

/-- Rational lower bound transfers to the repeated weighted blocks. -/
theorem weighted_spectator_bound_positive (n : ℚ) (hn : 0<n) :
    0 < (2099/100000 : ℚ)^2/(24*n^17) := by positivity

end BQG.CommonMaster
