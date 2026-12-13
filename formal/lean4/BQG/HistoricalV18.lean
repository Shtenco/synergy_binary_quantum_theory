import BQG.Continuation

/-! Exact V18 finite microscopic certificate, regenerated from original
V18/bqg_reverse_v18/micro_inverse.py. No later version is used.
The restricted rows record every nonzero entry of R+R^T in the support
of the intermediate physical vector n1; other rows are identically zero
on this support, independently checked by verify_v18.py.
The route completion is not the complete physical Lorentzian HDA. -/
namespace BQG.ReverseV18
open Filter Topology
set_option maxRecDepth 10000
set_option maxHeartbeats 4000000

def support : List (ℕ × ℤ × ℤ) :=
[
  (1,1,8),
  (2,1,8),
  (4,1,8),
  (11,1,8),
  (14,1,8),
  (17,1,32),
  (18,-1,32),
  (21,1,8),
  (25,-1,32),
  (27,1,8),
  (28,1,32),
  (36,1,32),
  (39,-1,32),
  (47,1,8),
  (51,1,32),
  (53,-1,32),
  (54,1,8),
  (58,-1,32),
  (65,1,32),
  (74,1,32),
  (75,-1,32),
  (89,1,8)
]

def restrictedRows : List (ℕ × List (ℕ × ℤ)) :=
[
  (15, [(4,192), (11,192), (18,192), (39,192)]),
  (16, [(4,192), (11,192), (17,-384), (18,-192), (39,-192), (65,-384)]),
  (23, [(2,192), (21,192), (28,-192), (36,-192)]),
  (24, [(2,-192), (21,-192), (25,-384), (28,-192), (36,-192), (75,-384)]),
  (48, [(51,-192), (53,-192), (58,-192), (74,-192)]),
  (49, [(1,-384), (47,-384), (51,192), (53,-192), (58,-192), (74,192)]),
  (159, [(4,192), (14,192), (17,-192), (36,-192)]),
  (160, [(4,192), (14,192), (17,192), (18,384), (36,192), (58,384)]),
  (169, [(2,192), (25,192), (27,192), (39,192)]),
  (170, [(2,-192), (25,192), (27,-192), (28,384), (39,192), (74,384)]),
  (195, [(51,192), (53,192), (65,192), (75,192)]),
  (196, [(1,-384), (51,192), (53,-192), (54,-384), (65,192), (75,-192)]),
  (317, [(14,192), (18,192), (21,192), (25,192)]),
  (318, [(14,192), (18,-192), (21,192), (25,-192), (36,-384), (51,-384)]),
  (320, [(11,192), (17,-192), (27,192), (28,-192)]),
  (321, [(11,-192), (17,-192), (27,-192), (28,-192), (39,-384), (53,-384)]),
  (370, [(58,-192), (65,-192), (74,-192), (75,-192)]),
  (371, [(1,-384), (58,-192), (65,192), (74,192), (75,-192), (89,-384)]),
  (483, [(14,192), (17,-192), (47,192), (51,-192)]),
  (484, [(14,192), (17,192), (25,384), (47,192), (51,192), (58,384)]),
  (487, [(11,192), (18,192), (53,192), (54,192)]),
  (488, [(11,-192), (18,192), (28,384), (53,192), (54,-192), (65,384)]),
  (512, [(36,192), (39,192), (74,192), (75,192)]),
  (513, [(2,-384), (36,192), (39,-192), (74,192), (75,-192), (89,-384)]),
  (641, [(25,192), (27,192), (47,192), (53,192)]),
  (642, [(17,-384), (25,-192), (27,192), (47,192), (53,-192), (74,-384)]),
  (643, [(21,192), (28,-192), (51,-192), (54,192)]),
  (644, [(18,-384), (21,-192), (28,-192), (51,-192), (54,-192), (75,-384)]),
  (658, [(36,-192), (39,-192), (58,-192), (65,-192)]),
  (659, [(4,-384), (36,192), (39,-192), (58,-192), (65,192), (89,-384)])
]

def coefficient (j : ℕ) : ℤ :=
  (support.filter (fun p => p.1 == j)).foldl (fun a p => a + p.2.1) 0

theorem exact_n1_row_certificate :
    restrictedRows.map (fun r => (r.2.map (fun p => p.2 * coefficient p.1)).sum) =
      List.replicate 30 (0 : ℤ) := by decide

theorem exact_n1_gram :
    (support.map (fun p => p.2.1^2 * p.2.2)).sum = 464 := by decide

theorem exact_mask73_component :
    coefficient 4 = 1 ∧ (4, (1 : ℤ), (8 : ℤ)) ∈ support := by decide

noncomputable section

/-- k=0, s=e1, r=e2, cosine profiles in the archived scalar mask 73.
The three squared frequencies are 9/20, 3/20, 6/20, from its flux Gram. -/
def mask73Residual : ℝ :=
  ((Real.sqrt (9/20))^2 - (Real.sqrt (3/20))^2 -
    Real.sqrt (6/20) * (Real.sqrt (9/20) - Real.sqrt (3/20))) / 16

theorem mask73_residual_exact :
    mask73Residual = (6+3*Real.sqrt 2-3*Real.sqrt 6)/320 := by
  have h1 : Real.sqrt (6/20) * Real.sqrt (3/20) =
      (3/20 : ℝ) * Real.sqrt 2 := by
    rw [← Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 6/20),
      show (6/20:ℝ)*(3/20) = (3/20)^2*2 by norm_num,
      Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 3/20)]
  have h2 : Real.sqrt (6/20) * Real.sqrt (9/20) =
      (3/20 : ℝ) * Real.sqrt 6 := by
    rw [← Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 6/20),
      show (6/20:ℝ)*(9/20) = (3/20)^2*6 by norm_num,
      Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 3/20)]
  unfold mask73Residual
  rw [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 9/20),
    Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3/20), mul_sub, h2, h1]
  ring

theorem mask73_residual_positive : 0 < mask73Residual := by
  rw [mask73_residual_exact]
  have h2 : 1 < Real.sqrt 2 := by
    simpa using Real.sqrt_lt_sqrt (by norm_num : (0:ℝ) ≤ 1) (by norm_num : (1:ℝ) < 2)
  have h6 : Real.sqrt 6 < 3 := by
    have h := Real.sqrt_lt_sqrt (by norm_num : (0:ℝ) ≤ 6) (by norm_num : (6:ℝ) < 9)
    rw [show (9 : ℝ) = 3^2 by norm_num, Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 3)] at h
    exact h
  linarith

/-- Exact positive size of the mask73 component on the normalized n1.
The squared weight is 8/464 = 1/58. This is a component, not a full
operator-norm estimate on the unknown original Lorentzian continuum. -/
theorem normalized_mask73_component_positive :
    0 < mask73Residual / Real.sqrt 58 := by
  exact div_pos mask73_residual_positive (Real.sqrt_pos.2 (by norm_num))

/-- Lower-order geometric terms cannot cancel the nonzero leading
e^(-2) coefficient of the original fixed-profile route extension. -/
theorem fixed_profile_residual_not_zero_limit
    (e defect : ℕ → ℝ) (b c : ℝ)
    (he : Tendsto e atTop (𝓝 0))
    (hscale : ∀ n, e n ^ 2 * defect n =
      mask73Residual + e n*b + e n^2*c) :
    ¬ Tendsto defect atTop (𝓝 0) := by
  intro hd
  have hleft : Tendsto (fun n => e n ^ 2 * defect n) atTop (𝓝 (0 : ℝ)) := by
    simpa using (he.pow 2).mul hd
  have hb := he.mul (tendsto_const_nhds : Tendsto (fun _ : ℕ => b) atTop (𝓝 b))
  have hc := (he.pow 2).mul (tendsto_const_nhds : Tendsto (fun _ : ℕ => c) atTop (𝓝 c))
  have hright : Tendsto (fun n => mask73Residual + e n*b + e n^2*c)
      atTop (𝓝 mask73Residual) := by
    simpa using ((tendsto_const_nhds : Tendsto (fun _ : ℕ => mask73Residual)
      atTop (𝓝 mask73Residual)).add hb).add hc
  rw [show (fun n => e n ^ 2 * defect n) =
      (fun n => mask73Residual + e n*b + e n^2*c) from funext hscale] at hleft
  have hz : (0 : ℝ) = mask73Residual := tendsto_nhds_unique hleft hright
  linarith [mask73_residual_positive]

/-- Necessary value of a missing leading correction, if the corrected
scaled residual vanishes. Does not insert that correction into H. -/
theorem leading_correction_required (correction : ℝ)
    (h : mask73Residual + correction = 0) :
    correction = -mask73Residual := by linarith

/-- On the intermediate physical ray n1, the original scalar-mask weights
are grouped by the three squared frequencies in units of 3/20.
The original integer reconstruction checks every weight independently. -/
def groupedRouteResidual (a b c : ℝ) : ℝ :=
  (3/320)*(a-b-Real.sqrt c*(Real.sqrt a-Real.sqrt b))

def projectedRouteResidual : ℝ :=
  (8*groupedRouteResidual 0 0 0 + 8*groupedRouteResidual 0 2 2 +
   16*groupedRouteResidual 0 3 3 + 8*groupedRouteResidual 2 0 2 +
   16*groupedRouteResidual 2 1 3 + 128*groupedRouteResidual 2 3 3 +
   64*groupedRouteResidual 2 4 4 + 16*groupedRouteResidual 3 1 2 +
   64*groupedRouteResidual 3 1 4 + 128*groupedRouteResidual 3 2 3 +
   8*groupedRouteResidual 3 3 0) / 464

theorem projected_route_residual_exact :
    projectedRouteResidual = (81-21*Real.sqrt 2-21*Real.sqrt 3-6*Real.sqrt 6)/9280 := by
  have h22 := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have h33 := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have h23 : Real.sqrt 2 * Real.sqrt 3 = Real.sqrt 6 := by
    rw [← Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 2)]
    norm_num
  have h4 : Real.sqrt (4:ℝ) = 2 := by norm_num
  norm_num [projectedRouteResidual, groupedRouteResidual, h4, Real.sqrt_zero, Real.sqrt_one] <;>
    nlinarith [h22,h33,h23]

/-- Certified nonzero physical-corner coefficient, not just leakage. -/
theorem projected_route_residual_lower :
    (24 / 1000000 : ℝ) < projectedRouteResidual := by
  rw [projected_route_residual_exact]
  have h2 := Real.sqrt_lt_sqrt (by norm_num : (0:ℝ) ≤ 2)
    (show (2:ℝ) < (1414214/1000000)^2 by norm_num)
  have h3 := Real.sqrt_lt_sqrt (by norm_num : (0:ℝ) ≤ 3)
    (show (3:ℝ) < (1732051/1000000)^2 by norm_num)
  have h6 := Real.sqrt_lt_sqrt (by norm_num : (0:ℝ) ≤ 6)
    (show (6:ℝ) < (2449490/1000000)^2 by norm_num)
  rw [Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 1414214/1000000)] at h2
  rw [Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 1732051/1000000)] at h3
  rw [Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 2449490/1000000)] at h6
  linarith

/-- Every nonempty word of the original annihilating constraints vanishes
on both sides of the common-kernel projection. -/
theorem nonempty_history_on_kernel {R : Type*} [Ring R] {ι : Type*}
    (A : ι → R) (P : R) (hL : ∀ i, P*A i = 0) (hR : ∀ i, A i*P = 0) :
    ∀ w : List ι, w ≠ [] →
      P*historyWord A w = 0 ∧ historyWord A w*P = 0 := by
  intro w
  induction w with
  | nil => simp
  | cons i w ih =>
    intro _
    constructor
    · change P*(A i*historyWord A w) = 0
      rw [← mul_assoc, hL i, zero_mul]
    · by_cases hw : w = []
      · subst w
        simp [historyWord, hR i]
      · change (A i*historyWord A w)*P = 0
        rw [mul_assoc, (ih hw).2, mul_zero]

/-- A stronger obstruction than a boundedness estimate: any additive
history terms annihilating the kernel on both sides cannot change its
compressed HH, at any regulator, regardless of coefficient growth. -/
theorem compressed_HH_history_invariant {R : Type*} [Ring R]
    (P A C B D : R) (hBL : P*B=0) (hBR : B*P=0)
    (hDL : P*D=0) (hDR : D*P=0) :
    P*comm (A+B) (C+D)*P = P*comm A C*P := by
  calc
    _ = P*comm A C*P + P*A*(D*P) + (P*B)*C*P + (P*B)*(D*P) -
        P*C*(B*P) - (P*D)*A*P - (P*D)*(B*P) := by
          unfold comm
          noncomm_ring
    _ = _ := by rw [hBL,hBR,hDL,hDR]; simp

/-- A faithful conjugation of the entire old route algebra transports
rather than cancels its defect. This does not exclude new geometric
derivations, changed carriers or mixed metric/history operators. -/
theorem transported_defect_nonzero {R : Type*} [Ring R]
    (W V A C T : R) (hVW : V*W=1) (hWV : W*V=1)
    (h : comm A C ≠ T) :
    comm (transport W V A) (transport W V C) ≠ transport W V T := by
  intro hh
  rw [transport_comm W V A C hVW] at hh
  apply h
  have h' := congrArg (transport V W) hh
  have hcancel (X : R) : transport V W (transport W V X) = X := by
    unfold transport
    calc
      V*(W*X*V)*W = (V*W)*X*(V*W) := by noncomm_ring
      _ = X := by simp [hVW]
  simpa only [hcancel] using h'

end
end BQG.ReverseV18
