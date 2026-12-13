import BQG.Continuation

/-! Exact microscopic refinement identities and sufficient conditions.
The actual original all-spin residual is not postulated to vanish. -/
namespace BQG.Micro
open Filter Topology
noncomputable section

theorem two_sided_master_residual {R : Type*} [Ring R] [StarRing R]
    {ι : Type*} (s : Finset ι) (Cf Cc : ι → R) (I0 I1 : R) :
    (∑ a ∈ s, star (Cc a)*Cc a)*I0 - I0*(∑ a ∈ s, star (Cf a)*Cf a) =
      ∑ a ∈ s, (star (Cc a)*(Cc a*I0-I1*Cf a) +
        (star (Cc a)*I1-I0*star (Cf a))*Cf a) := by
  rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro a ha
  noncomm_ring

theorem exact_master_from_two_sided {R : Type*} [Ring R] [StarRing R]
    {ι : Type*} (s : Finset ι) (Cf Cc : ι → R) (I0 I1 : R)
    (hE : ∀ a ∈ s, Cc a*I0 = I1*Cf a)
    (hF : ∀ a ∈ s, star (Cc a)*I1 = I0*star (Cf a)) :
    (∑ a ∈ s, star (Cc a)*Cc a)*I0 = I0*(∑ a ∈ s, star (Cf a)*Cf a) := by
  apply sub_eq_zero.mp
  rw [two_sided_master_residual s Cf Cc I0 I1]
  apply Finset.sum_eq_zero
  intro a ha
  rw [hE a ha, hF a ha, sub_self, sub_self, mul_zero, zero_mul, add_zero]

theorem two_sided_master_norm_bound {R : Type*} [NormedRing R] [StarRing R]
    {ι : Type*} (s : Finset ι) (Cf Cc : ι → R) (I0 I1 : R) :
    ‖(∑ a ∈ s, star (Cc a)*Cc a)*I0 - I0*(∑ a ∈ s, star (Cf a)*Cf a)‖ ≤
      ∑ a ∈ s, (‖star (Cc a)‖*‖Cc a*I0-I1*Cf a‖ +
        ‖star (Cc a)*I1-I0*star (Cf a)‖*‖Cf a‖) := by
  rw [two_sided_master_residual s Cf Cc I0 I1]
  calc
    _ ≤ ∑ a ∈ s, ‖star (Cc a)*(Cc a*I0-I1*Cf a) +
          (star (Cc a)*I1-I0*star (Cf a))*Cf a‖ := norm_sum_le _ _
    _ ≤ _ := Finset.sum_le_sum (fun a _ =>
      (norm_add_le _ _).trans (add_le_add (norm_mul_le _ _) (norm_mul_le _ _)))

theorem scale_free_leakage_limit (leak ratio : ℕ → ℝ)
    (hn : ∀ n, 0 ≤ leak n) (hb : ∀ n, leak n ≤ ratio n)
    (h : Tendsto ratio atTop (𝓝 0)) :
    Tendsto leak atTop (𝓝 0) :=
  squeeze_zero hn hb h

theorem anchor_positive_from_budget (energy : ℕ → ℝ)
    (limit g b : ℝ) (hlim : Tendsto energy atTop (𝓝 limit))
    (hbudget : ∀ n, g-b ≤ energy n) (hg : b < g) :
    0 < limit := by
  have hEv : ∀ᶠ n in (atTop : Filter ℕ), g-b ≤ energy n := Filter.Eventually.of_forall hbudget
  have hh : g-b ≤ limit := le_of_tendsto hlim hEv
  linarith

/-- A countermodel to inference of a uniform gap from a finite prefix,
not a counterexample to the actual BQG dynamics. -/
theorem finite_prefix_not_uniform_gap (N : ℕ) :
    ∃ gap : ℕ → ℝ, (∀ n ≤ N, gap n = 1) ∧ (∀ n, 0 < gap n) ∧
      ¬ (∃ g : ℝ, 0 < g ∧ ∀ n, g ≤ gap n) := by
  refine ⟨fun n => if n ≤ N then 1 else 1/((n : ℝ)+1), ?_, ?_, ?_⟩
  · intro n hn
    simp [hn]
  · intro n
    change 0 < (if n ≤ N then (1 : ℝ) else 1 / ((n : ℝ)+1))
    split <;> positivity
  · rintro ⟨g,hg,hall⟩
    obtain ⟨m,hm⟩ := exists_nat_gt (1/g)
    let n := N+m+1
    have hn : ¬ n ≤ N := by dsimp [n]; omega
    have hmn : m ≤ n := by dsimp [n]; omega
    have hnm : (m : ℝ) ≤ (n : ℝ) := by exact_mod_cast hmn
    have hd : 0 < (n : ℝ)+1 := by positivity
    have hlarge : 1 < (m : ℝ)*g := (div_lt_iff₀ hg).mp hm
    have hprod := mul_le_mul_of_nonneg_right hnm hg.le
    have hsmall := hall n
    simp only [if_neg hn] at hsmall
    have hle := (le_div_iff₀ hd).mp hsmall
    nlinarith

theorem zero_energy_clock_obstruction (δ trJ : ℝ)
    (hδ : δ < 1) (ht : 16*(1-δ) ≤ trJ)
    (hCS : trJ^2 ≤ (4800000000/32041)*(0 : ℝ)) : False := by
  have hb := BQG.clock_calibration_bound δ 0 trJ (by linarith) ht hCS
  have hp : 0 < 1-δ := by linarith
  have hpos : 0 < (32041/18750000 : ℝ)*(1-δ)^2 :=
    mul_pos (by norm_num) (pow_pos hp 2)
  linarith

end
end BQG.Micro
