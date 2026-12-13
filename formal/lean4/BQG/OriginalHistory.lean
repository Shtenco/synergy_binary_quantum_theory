import BQG.OrderedHistory

/-! Original Reverse V19/V21: exact current reconstruction and the local
reference-chart limit. The operators are not modified. The finite sum
lemmas are used with the actual V19 edge-current coefficient map.
The Fourier selection rule distinguishes vertical clock histories from
a genuine mixed metric/history action on the V18 reference route.
This does not identify the K5 and Q4 physical carriers. -/
namespace BQG.OriginalHistory
open Filter Topology

def wedge (n m n' m' : ℝ) : ℝ := n*m'-m*n'

theorem face_wedge_identity (nv nw nu nz mv mw mu mz : ℝ) :
    2*wedge nv mv nw mw =
      wedge nv mv nu mu + wedge nu mu nw mw +
      wedge nv mv nz mz + wedge nz mz nw mw +
      ((nv-nw)*(mv+mw-mu-mz)-(mv-mw)*(nv+nw-nu-nz)) := by
  unfold wedge
  ring

/-- The diagonal-current remainder is third order, not second order,
when the lapse differences are first order and mixed differences second. -/
theorem face_remainder_cubic_bound (a LN LM KN KM dn dm rn rm : ℝ)
    (ha : 0 ≤ a) (hLN : 0 ≤ LN) (hLM : 0 ≤ LM)
    (hKN : 0 ≤ KN) (hKM : 0 ≤ KM)
    (hdn : |dn| ≤ 2*a*LN) (hdm : |dm| ≤ 2*a*LM)
    (hrn : |rn| ≤ a^2*KN) (hrm : |rm| ≤ a^2*KM) :
    |dn*rm-dm*rn| ≤ 2*a^3*(LN*KM+LM*KN) := by
  calc
    _ ≤ |dn*rm|+|dm*rn| := by
      simpa only [sub_eq_add_neg, abs_neg] using abs_add_le (dn*rm) (-(dm*rn))
    _ = |dn| * |rm|+|dm| * |rn| := by rw [abs_mul, abs_mul]
    _ ≤ (2*a*LN)*(a^2*KM)+(2*a*LM)*(a^2*KN) :=
      add_le_add
        (mul_le_mul hdn hrm (abs_nonneg _) (by positivity))
        (mul_le_mul hdm hrn (abs_nonneg _) (by positivity))
    _ = _ := by ring

/-- Strong finite-current limit on a fixed vector in the original
common algebraic domain. The actual shell estimates justify its use
on the original V19 words; no new continuum operator is postulated. -/
theorem finite_current_limit {ι E : Type*}
    [NormedAddCommGroup E] [NormedSpace ℝ E]
    (s : Finset ι) (c : ℕ → ι → ℝ) (b : ι → ℝ) (J : ι → E)
    (hc : ∀ i ∈ s, Tendsto (fun n => c n i) atTop (𝓝 (b i))) :
    Tendsto (fun n => ∑ i ∈ s, c n i • J i) atTop
      (𝓝 (∑ i ∈ s, b i • J i)) := by
  exact tendsto_finset_sum s (fun i hi => (hc i hi).smul
    (tendsto_const_nhds : Tendsto (fun _ : ℕ => J i) atTop (𝓝 (J i))))

theorem bounded_current_remainder {ι E : Type*}
    [NormedAddCommGroup E] [NormedSpace ℝ E]
    (s : Finset ι) (c : ι → ℝ) (J : ι → E) (δ K : ℝ)
    (hδ : 0 ≤ δ) (hK : 0 ≤ K)
    (hc : ∀ i ∈ s, |c i| ≤ δ) (hJ : ∀ i ∈ s, ‖J i‖ ≤ K) :
    ‖∑ i ∈ s, c i • J i‖ ≤ (s.card : ℝ)*δ*K := by
  calc
    _ ≤ ∑ i ∈ s, ‖c i • J i‖ := norm_sum_le _ _
    _ ≤ ∑ i ∈ s, δ*K := Finset.sum_le_sum (fun i hi => by
      rw [norm_smul, Real.norm_eq_abs]
      exact mul_le_mul (hc i hi) (hJ i hi) (norm_nonneg _) hδ)
    _ = _ := by simp [mul_assoc]

section Fourier
variable {ι R : Type*} [Fintype ι] [DecidableEq ι] [Ring R]

/-- A mode-diagonal vertical history cannot create a transfer absent in
the one-route block. This applies equally to internal matrix entries. -/
theorem vertical_product_zero (D A : Matrix ι ι R) (i j : ι)
    (hD : ∀ k l, k ≠ l → D k l = 0) (hA : A i j = 0) :
    (D*A) i j = 0 ∧ (A*D) i j = 0 := by
  constructor
  · rw [Matrix.mul_apply]
    apply Finset.sum_eq_zero
    intro k hk
    by_cases h : i=k
    · subst k
      rw [hA, mul_zero]
    · rw [hD i k h, zero_mul]
  · rw [Matrix.mul_apply]
    apply Finset.sum_eq_zero
    intro k hk
    by_cases h : k=j
    · subst k
      rw [hA, zero_mul]
    · rw [hD k j h, mul_zero]

/-- Exact selection rule for the V18 k -> k+s+r coefficient.
No vertical clock-history correction, even with regulator-dependent
coefficients of arbitrary size, changes this double-route commutator
when both single routes lack that transfer. -/
theorem vertical_history_double_transfer (A C D E : Matrix ι ι R) (i j : ι)
    (hij : i ≠ j) (hA : A i j=0) (hC : C i j=0)
    (hD : ∀ k l, k ≠ l → D k l=0)
    (hE : ∀ k l, k ≠ l → E k l=0) :
    comm (A+D) (C+E) i j = comm A C i j := by
  have hEA := vertical_product_zero E A i j hE hA
  have hDC := vertical_product_zero D C i j hD hC
  have hDE := vertical_product_zero D E i j hD (hE i j hij)
  simp only [comm, add_mul, mul_add, Matrix.add_apply, Matrix.sub_apply,
    hEA.1, hEA.2, hDC.1, hDC.2, hDE.1, hDE.2, add_zero, zero_add]

end Fourier
end BQG.OriginalHistory
