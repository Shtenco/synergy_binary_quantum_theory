import BQG.HistoricalChain

/-! Continuum extension of the verified BQG corpus.
The analytic limit mechanism uses continuous maps between Sobolev levels.
The differential Einstein implication uses the covariant divergence
identities (including contracted Bianchi) as explicit hypotheses. -/
namespace BQG.Continuum
open Filter Topology
noncomputable section

theorem contractive_moving_limit {E : Type*} [MetricSpace E]
    (P : ℕ → E → E) (a : ℕ → E) (x : E)
    (hP : ∀ n u v, dist (P n u) (P n v) ≤ dist u v)
    (hx : Tendsto a atTop (𝓝 x))
    (hPx : Tendsto (fun n => P n x) atTop (𝓝 x)) :
    Tendsto (fun n => P n (a n)) atTop (𝓝 x) := by
  apply Metric.tendsto_atTop.2
  intro ε hε
  obtain ⟨N, hN⟩ := Metric.tendsto_atTop.1 hx (ε / 2) (by positivity)
  obtain ⟨M, hM⟩ := Metric.tendsto_atTop.1 hPx (ε / 2) (by positivity)
  refine ⟨max N M, fun n hn => ?_⟩
  have hna := hN n (le_trans (le_max_left N M) hn)
  have hnb := hM n (le_trans (le_max_right N M) hn)
  calc
    dist (P n (a n)) x ≤ dist (P n (a n)) (P n x) + dist (P n x) x :=
      dist_triangle _ _ _
    _ ≤ dist (a n) x + dist (P n x) x := add_le_add_right (hP n (a n) x) _
    _ < ε := by linarith

section SobolevChain
variable {E F G : Type*}
  [NormedAddCommGroup E] [NormedSpace ℝ E]
  [NormedAddCommGroup F] [NormedSpace ℝ F]
  [NormedAddCommGroup G] [NormedSpace ℝ G]

/-- Positive-order differential operators can act between different
Sobolev levels. No convergence of quantum vacuum actions is required. -/
theorem projected_two_action_limit (A : E →L[ℝ] F) (B : F →L[ℝ] G)
    (P : ℕ → E → E) (Q : ℕ → F → F) (S : ℕ → G → G)
    (hQ : ∀ n u v, dist (Q n u) (Q n v) ≤ dist u v)
    (hS : ∀ n u v, dist (S n u) (S n v) ≤ dist u v)
    (x : E) (hp : Tendsto (fun n => P n x) atTop (𝓝 x))
    (hq : Tendsto (fun n => Q n (A x)) atTop (𝓝 (A x)))
    (hs : Tendsto (fun n => S n (B (A x))) atTop (𝓝 (B (A x)))) :
    Tendsto (fun n => S n (B (Q n (A (P n x))))) atTop (𝓝 (B (A x))) := by
  have ha : Tendsto (fun n => A (P n x)) atTop (𝓝 (A x)) :=
    (A.continuous.tendsto x).comp hp
  have hqa := contractive_moving_limit Q (fun n => A (P n x)) (A x) hQ ha hq
  have hb : Tendsto (fun n => B (Q n (A (P n x)))) atTop (𝓝 (B (A x))) :=
    (B.continuous.tendsto (A x)).comp hqa
  exact contractive_moving_limit S _ _ hS hb hs

end SobolevChain

theorem finite_external_matrix_element_limit {ι : Type*} (s : Finset ι)
    (c : ℕ → ι → ℂ) (cLimit weight : ι → ℂ)
    (hc : ∀ i ∈ s, Tendsto (fun n => c n i) atTop (𝓝 (cLimit i))) :
    Tendsto (fun n => ∑ i ∈ s, weight i * c n i) atTop
      (𝓝 (∑ i ∈ s, weight i * cLimit i)) := by
  exact tendsto_finset_sum s (fun i hi =>
    (tendsto_const_nhds : Tendsto (fun _ : ℕ => weight i) atTop (𝓝 (weight i))).mul (hc i hi))

/-- Exact finite Weyl bracket, followed by external coefficient convergence. -/
theorem weak_HH_external_limit {ι : Type*} (s : Finset ι)
    (c : ℕ → ι → ℂ) (cLimit weight : ι → ℂ) (HH : ℕ → ℂ) (z : ℂ)
    (hc : ∀ i ∈ s, Tendsto (fun n => c n i) atTop (𝓝 (cLimit i)))
    (hWeyl : ∀ n, HH n = z * ∑ i ∈ s, weight i * c n i) :
    Tendsto HH atTop (𝓝 (z * ∑ i ∈ s, weight i * cLimit i)) := by
  have h := (tendsto_const_nhds : Tendsto (fun _ : ℕ => z) atTop (𝓝 z)).mul
    (finite_external_matrix_element_limit s c cLimit weight hc)
  rw [show HH = (fun n => z * ∑ i ∈ s, weight i * c n i) from funext hWeyl]
  exact h

theorem V21_geometric_HDA_all (e xi eta dn dN dM : Vec3)
    (qi dxi deta hess : Mat3) (N M n : ℝ)
    (hsym : ∀ i j, hess i j = hess j i) :
    (M * normalVariation e qi dN - N * normalVariation e qi dM =
      -dot3 e (beta qi N M dN dM)) ∧
    (N * dot3 xi dn - (dot3 xi dN * n + N * dot3 xi dn) = -(dot3 xi dN * n)) ∧
    (ddTerm xi eta e dxi hess - ddTerm eta xi e deta hess =
      -dot3 (vectorBracket xi eta dxi deta) e) :=
  ⟨geometric_HH e qi N M dN dM, geometric_DH xi dn dN N n,
    geometric_DD xi eta e dxi deta hess hsym⟩

/-- Zero Frechet derivative gives one constant on a connected open domain. -/
theorem lambda_constant_connected {E : Type*}
    [NormedAddCommGroup E] [NormedSpace ℝ E]
    (s : Set E) (hs : IsOpen s) (hc : IsPreconnected s)
    (r f : E → ℝ) (hr : DifferentiableOn ℝ r s)
    (hf : DifferentiableOn ℝ f s)
    (hB : ∀ x ∈ s, fderiv ℝ f x = (1/2 : ℝ) • fderiv ℝ r x) :
    ∃ Λ : ℝ, ∀ x ∈ s, (1/2 : ℝ) * r x - f x = Λ := by
  have hh := hr.const_smul (1/2 : ℝ)
  have hd := hh.sub hf
  obtain ⟨Λ, hΛ⟩ := hs.exists_is_const_of_fderiv_eq_zero hc hd (by
    intro x hx
    change fderiv ℝ (fun y => (1/2 : ℝ) • r y - f y) x = 0
    have hrr := hr.differentiableAt (hs.mem_nhds hx)
    have hff := hf.differentiableAt (hs.mem_nhds hx)
    rw [fderiv_sub (hrr.const_smul (1/2 : ℝ)) hff,
      fderiv_const_smul hrr, hB x hx, sub_self])
  exact ⟨Λ, fun x hx => by simpa only [smul_eq_mul] using hΛ x hx⟩

abbrev TensorField (E : Type*) := E → Fin 4 → Fin 4 → ℝ

def frameMetric (i j : Fin 4) : ℝ :=
  match i.val, j.val with
  | 0, 0 => -1
  | 1, 1 => 1
  | 2, 2 => 1
  | 3, 3 => 1
  | _, _ => 0

def metricMultiple {E : Type*} (f : E → ℝ) : TensorField E :=
  fun x i j => f x * frameMetric i j

def lorentzTrace {E : Type*} (R : TensorField E) : E → ℝ :=
  fun x => -R x 0 0 + R x 1 1 + R x 2 2 + R x 3 3

def NullNine (S : Fin 4 → Fin 4 → ℝ) : Prop :=
  S 0 0 + 2*S 0 1 + S 1 1 = 0 ∧ S 0 0 - 2*S 0 1 + S 1 1 = 0 ∧
  S 0 0 + 2*S 0 2 + S 2 2 = 0 ∧ S 0 0 - 2*S 0 2 + S 2 2 = 0 ∧
  S 0 0 + 2*S 0 3 + S 3 3 = 0 ∧ S 0 0 - 2*S 0 3 + S 3 3 = 0 ∧
  S 0 0 + (6/5)*S 0 1 + (8/5)*S 0 2 + (9/25)*S 1 1 +
    (24/25)*S 1 2 + (16/25)*S 2 2 = 0 ∧
  S 0 0 + (6/5)*S 0 1 + (8/5)*S 0 3 + (9/25)*S 1 1 +
    (24/25)*S 1 3 + (16/25)*S 3 3 = 0 ∧
  S 0 0 + (6/5)*S 0 2 + (8/5)*S 0 3 + (9/25)*S 2 2 +
    (24/25)*S 2 3 + (16/25)*S 3 3 = 0

theorem optical_field_metric {E : Type*} (S : TensorField E)
    (hsym : ∀ x i j, S x i j = S x j i)
    (hnull : ∀ x, NullNine (S x)) :
    S = metricMultiple (fun x => -S x 0 0) := by
  funext x i j
  obtain ⟨h1p,h1m,h2p,h2m,h3p,h3m,h12,h13,h23⟩ := hnull x
  obtain ⟨a,b,c,d,e,f,g,h,k⟩ :=
    nine_null_directions (S x 0 0) (S x 0 1) (S x 0 2) (S x 0 3)
      (S x 1 1) (S x 1 2) (S x 1 3) (S x 2 2) (S x 2 3) (S x 3 3)
      h1p h1m h2p h2m h3p h3m h12 h13 h23
  have hf : ∀ z : Fin 4, z = 0 ∨ z = 1 ∨ z = 2 ∨ z = 3 := by decide
  rcases hf i with rfl|rfl|rfl|rfl <;> rcases hf j with rfl|rfl|rfl|rfl <;>
    norm_num [metricMultiple, frameMetric, hsym x 1 0, hsym x 2 0, hsym x 3 0,
      hsym x 2 1, hsym x 3 1, hsym x 3 2, a,b,c,d,e,f,g,h,k]

theorem metric_multiple_trace {E : Type*} (f : E → ℝ) (x : E) :
    lorentzTrace (metricMultiple f) x = 4 * f x := by
  norm_num [lorentzTrace, metricMultiple, frameMetric] <;> ring

/-- Optical differential implication in a common orthonormal tetrad.
Contracted Bianchi, conservation and the metric-compatible divergence
rule are hypotheses on the geometric divergence, not Einstein premises. -/
theorem optical_einstein_connected {E : Type*}
    [NormedAddCommGroup E] [NormedSpace ℝ E]
    (s : Set E) (hs : IsOpen s) (hc : IsPreconnected s)
    (Ric T : TensorField E) (κ : ℝ)
    (divg : TensorField E →ₗ[ℝ] (E → (E →L[ℝ] ℝ)))
    (hSym : ∀ x i j, (Ric - κ • T) x i j = (Ric - κ • T) x j i)
    (hNull : ∀ x, NullNine ((Ric - κ • T) x))
    (hR : DifferentiableOn ℝ (lorentzTrace Ric) s)
    (hf : DifferentiableOn ℝ (fun x => -(Ric - κ • T) x 0 0) s)
    (hBianchi : ∀ x ∈ s, divg Ric x = (1/2 : ℝ) • fderiv ℝ (lorentzTrace Ric) x)
    (hConservation : ∀ x ∈ s, divg T x = 0)
    (hMetric : ∀ (a : E → ℝ), DifferentiableOn ℝ a s → ∀ x ∈ s,
      divg (metricMultiple a) x = fderiv ℝ a x) :
    ∃ Λ : ℝ, (∀ x ∈ s, (1/2 : ℝ)*lorentzTrace Ric x +
      (Ric - κ • T) x 0 0 = Λ) ∧
      ∀ x ∈ s, ∀ i j, Ric x i j - (1/2 : ℝ)*lorentzTrace Ric x*frameMetric i j +
        Λ*frameMetric i j = κ*T x i j := by
  let f : E → ℝ := fun x => -(Ric - κ • T) x 0 0
  have hfield : Ric - κ • T = metricMultiple f :=
    optical_field_metric _ hSym hNull
  have hder : ∀ x ∈ s, fderiv ℝ f x = (1/2 : ℝ) • fderiv ℝ (lorentzTrace Ric) x := by
    intro x hx
    calc
      _ = divg (metricMultiple f) x := (hMetric f hf x hx).symm
      _ = divg (Ric - κ • T) x := by rw [← hfield]
      _ = divg Ric x - κ • divg T x := by rw [map_sub, map_smul]; rfl
      _ = _ := by rw [hBianchi x hx, hConservation x hx, smul_zero, sub_zero]
  obtain ⟨Λ,hΛ⟩ := lambda_constant_connected s hs hc (lorentzTrace Ric) f hR hf hder
  refine ⟨Λ, ?_, ?_⟩
  · intro x hx
    simpa only [f, sub_neg_eq_add] using hΛ x hx
  · intro x hx i j
    have hij := congrFun (congrFun (congrFun hfield x) i) j
    change Ric x i j - κ*T x i j = f x * frameMetric i j at hij
    have hl := hΛ x hx
    linear_combination hij - frameMetric i j * hl

end
end BQG.Continuum
