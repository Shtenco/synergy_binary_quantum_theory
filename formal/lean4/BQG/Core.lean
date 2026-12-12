import Mathlib

/-! # BQG: exact algebraic core
Theorems from the archived V1--V29 reverse program.
The geometric identities are pointwise first/second jet identities. Analytic
common-domain and microscopic-to-continuum identifications are not axiomatized.
-/
namespace BQG

noncomputable section

abbrev Vec3 := Fin 3 → ℝ
abbrev Mat3 := Fin 3 → Fin 3 → ℝ

def dot3 (x y : Vec3) : ℝ := x 0 * y 0 + x 1 * y 1 + x 2 * y 2

def beta (qi : Mat3) (N M : ℝ) (dN dM : Vec3) : Vec3 :=
  fun i => dot3 (qi i) (fun j => N * dM j - M * dN j)

def normalVariation (e : Vec3) (qi : Mat3) (dN : Vec3) : ℝ :=
  dot3 e (fun i => dot3 (qi i) dN)

/-- V21: solve q u = dN using the full inverse metric, without linearization. -/
theorem normal_coefficients (q qi : Mat3) (u dN : Vec3)
    (hinv : ∀ i j, dot3 (qi i) (fun k => q k j) = if i = j then 1 else 0)
    (h : ∀ i, dot3 (q i) u = dN i) :
    ∀ i, u i = dot3 (qi i) dN := by
  intro i
  calc
    u i = (if i = 0 then 1 else 0) * u 0 +
        (if i = 1 then 1 else 0) * u 1 + (if i = 2 then 1 else 0) * u 2 := by
          have hc : ∀ k : Fin 3, k = 0 ∨ k = 1 ∨ k = 2 := by decide
          have h01 : (0 : Fin 3) ≠ 1 := by decide
          have h02 : (0 : Fin 3) ≠ 2 := by decide
          have h10 : (1 : Fin 3) ≠ 0 := by decide
          have h12 : (1 : Fin 3) ≠ 2 := by decide
          have h20 : (2 : Fin 3) ≠ 0 := by decide
          have h21 : (2 : Fin 3) ≠ 1 := by decide
          rcases hc i with rfl | rfl | rfl <;>
            simp [h01, h02, h10, h12, h20, h21]
    _ = dot3 (qi i) (fun k => q k 0) * u 0 +
        dot3 (qi i) (fun k => q k 1) * u 1 +
        dot3 (qi i) (fun k => q k 2) * u 2 := by
          rw [hinv i 0, hinv i 1, hinv i 2]
    _ = dot3 (qi i) (fun k => dot3 (q k) u) := by
          simp only [dot3]
          ring
    _ = dot3 (qi i) dN := by simp only [h]

/-- V21 HH: the full metric-dependent shift, in the geometric sign convention. -/
theorem geometric_HH (e : Vec3) (qi : Mat3) (N M : ℝ) (dN dM : Vec3) :
    M * normalVariation e qi dN - N * normalVariation e qi dM =
      -dot3 e (beta qi N M dN dM) := by
  simp only [normalVariation, beta, dot3]
  ring

/-- V21 DH: product rule for the normal and tangential deformation. -/
theorem geometric_DH (xi dn dN : Vec3) (N n : ℝ) :
    N * dot3 xi dn - (dot3 xi dN * n + N * dot3 xi dn) =
      -(dot3 xi dN * n) := by ring

def vectorBracket (xi eta : Vec3) (dxi deta : Mat3) : Vec3 :=
  fun j => dot3 xi (fun i => deta i j) - dot3 eta (fun i => dxi i j)

def ddTerm (xi eta e : Vec3) (dxi hess : Mat3) : ℝ :=
  dot3 eta (fun i => dot3 (dxi i) e + dot3 xi (hess i))

/-- V21 DD: second derivatives cancel because the embedding Hessian is symmetric. -/
theorem geometric_DD (xi eta e : Vec3) (dxi deta hess : Mat3)
    (hsym : ∀ i j, hess i j = hess j i) :
    ddTerm xi eta e dxi hess - ddTerm eta xi e deta hess =
      -dot3 (vectorBracket xi eta dxi deta) e := by
  simp only [ddTerm, vectorBracket, dot3, hsym 1 0, hsym 2 0, hsym 2 1]
  ring

/-- The local scalar HH calculation from algebraic_limit/PROOF.md.
The common term `rest` includes all undifferentiated lapse terms, including
mass and divergence-of-metric terms. `v` is sqrt(det q). -/
def scalarL (qi : Mat3) (v N : ℝ) (dN gradPhi : Vec3) (rest : ℝ) : ℝ :=
  v * dot3 gradPhi (fun i => dot3 (qi i) dN) + N * rest

theorem scalar_HH_scaled (qi : Mat3) (v N M : ℝ) (dN dM gradPhi : Vec3)
    (rest : ℝ) :
    N * scalarL qi v M dM gradPhi rest - M * scalarL qi v N dN gradPhi rest =
      v * dot3 gradPhi (beta qi N M dN dM) := by
  simp only [scalarL, beta, dot3]
  ring

theorem scalar_HH (qi : Mat3) (v N M : ℝ) (dN dM gradPhi : Vec3)
    (rest : ℝ) (hv : v ≠ 0) :
    (N / v) * scalarL qi v M dM gradPhi rest -
      (M / v) * scalarL qi v N dN gradPhi rest =
      dot3 gradPhi (beta qi N M dN dM) := by
  calc
    _ = (N * scalarL qi v M dM gradPhi rest -
          M * scalarL qi v N dN gradPhi rest) / v := by ring
    _ = _ := by rw [scalar_HH_scaled]; field_simp [hv] <;> ring

/-- The local mass/potential term is invisible to this antisymmetrized HH. -/
theorem scalar_HH_potential_independent (qi : Mat3) (v N M : ℝ)
    (dN dM gradPhi : Vec3) (r1 r2 : ℝ) :
    N * scalarL qi v M dM gradPhi r1 - M * scalarL qi v N dN gradPhi r1 =
      N * scalarL qi v M dM gradPhi r2 - M * scalarL qi v N dN gradPhi r2 := by
  rw [scalar_HH_scaled, scalar_HH_scaled]

section Operators
variable {R : Type*} [Ring R]

def comm (A B : R) : R := A * B - B * A

def transport (W V A : R) : R := W * A * V

theorem transport_mul (W V A B : R) (h : V * W = 1) :
    transport W V A * transport W V B = transport W V (A * B) := by
  unfold transport
  calc
    (W * A * V) * (W * B * V) = (W * A) * (V * W) * B * V := by noncomm_ring
    _ = W * (A * B) * V := by simp [h, mul_assoc]

theorem transport_comm (W V A B : R) (h : V * W = 1) :
    comm (transport W V A) (transport W V B) = transport W V (comm A B) := by
  unfold comm
  rw [transport_mul W V A B h, transport_mul W V B A h]
  unfold transport
  noncomm_ring

theorem transport_relation (W V A B C z : R) (hinv : V * W = 1)
    (hz : W * z = z * W) (h : comm A B = z * C) :
    comm (transport W V A) (transport W V B) = z * transport W V C := by
  rw [transport_comm W V A B hinv, h]
  unfold transport
  calc
    W * (z * C) * V = (W * z) * C * V := by noncomm_ring
    _ = z * (W * C * V) := by rw [hz]; noncomm_ring

/-- V21/V27: simultaneous exact transfer of HH, DH and DD.
The metric-dependent shift is part of `hh`; its ordering is kept in D(hh N M).
This is an algebraic theorem on a common invariant operator domain. -/
theorem transport_HDA {L S : Type*} (H : L → R) (D : S → R)
    (hh : L → L → S) (dh : S → L → L) (dd : S → S → S)
    (W V z : R) (hinv : V * W = 1) (hz : W * z = z * W)
    (hHH : ∀ N M, comm (H N) (H M) = z * D (hh N M))
    (hDH : ∀ xi N, comm (D xi) (H N) = z * H (dh xi N))
    (hDD : ∀ xi eta, comm (D xi) (D eta) = z * D (dd xi eta)) :
    (∀ N M, comm (transport W V (H N)) (transport W V (H M)) =
      z * transport W V (D (hh N M))) ∧
    (∀ xi N, comm (transport W V (D xi)) (transport W V (H N)) =
      z * transport W V (H (dh xi N))) ∧
    (∀ xi eta, comm (transport W V (D xi)) (transport W V (D eta)) =
      z * transport W V (D (dd xi eta))) := by
  exact ⟨fun N M => transport_relation W V _ _ _ z hinv hz (hHH N M),
    fun xi N => transport_relation W V _ _ _ z hinv hz (hDH xi N),
    fun xi eta => transport_relation W V _ _ _ z hinv hz (hDD xi eta)⟩

/-- Exact mixed-history anomaly, reverse_hda/PROOF.md section 3. -/
theorem reverse_HDA_defect (QA QB QC BA BB BC dAB dBA z : R)
    (hQ : comm QA QB = z * QC)
    (hAB : comm QA BB = -(z * dAB)) (hBA : comm QB BA = -(z * dBA)) :
    comm (QA + BA) (QB + BB) - z * (QC + BC) =
      comm BA BB - z * (dAB - dBA + BC) := by
  calc
    _ = comm QA QB + comm QA BB - comm QB BA + comm BA BB - z * QC - z * BC := by
      unfold comm
      noncomm_ring
    _ = _ := by rw [hQ, hAB, hBA]; noncomm_ring

/-- A quadratic Weyl/CCR identity, exact for a central CCR coefficient. -/
theorem weyl_quadratic (q p z : R) (h : comm q p = z)
    (hq : q * z = z * q) (hp : p * z = z * p) :
    comm (q * q) (p * p) = (2 : R) * z * (q * p + p * q) := by
  calc
    _ = q * (comm q p * p + p * comm q p) +
          (comm q p * p + p * comm q p) * q := by unfold comm; noncomm_ring
    _ = q * (z * p + z * p) + (z * p + z * p) * q := by rw [h, hp]
    _ = (q * z) * p + (q * z) * p + z * p * q + z * p * q := by noncomm_ring
    _ = _ := by rw [hq]; noncomm_ring

/-- V18: Gram/insertion reconstruction S^-1 K_A in a total history basis. -/
theorem reconstruct_history (B Bi Bt G Si A : R)
    (hB : B * Bi = 1) (hS : Si * (Bt * G * B) = 1) :
    B * (Si * (Bt * G * A * B)) = A * B := by
  have h : Si * (Bt * G) = Bi := by
    calc
      Si * (Bt * G) = Si * (Bt * G) * 1 := by simp
      _ = Si * (Bt * G) * (B * Bi) := by rw [hB]
      _ = (Si * (Bt * G * B)) * Bi := by noncomm_ring
      _ = Bi := by rw [hS, one_mul]
  calc
    _ = B * (Si * (Bt * G)) * A * B := by noncomm_ring
    _ = _ := by rw [h, hB, one_mul]

def historyWord {ι : Type*} (A : ι → R) : List ι → R
  | [] => 1
  | i :: w => A i * historyWord A w

/-- The V18 certificate is sufficient for words of every finite length. -/
theorem all_words_intertwine {ι : Type*} (A A' : ι → R) (B : R)
    (h : ∀ i, B * A' i = A i * B) :
    ∀ w, B * historyWord A' w = historyWord A w * B := by
  intro w
  induction w with
  | nil => simp [historyWord]
  | cons i w ih =>
    calc
      B * historyWord A' (i :: w) = (B * A' i) * historyWord A' w := by
        simp [historyWord, mul_assoc]
      _ = (A i * B) * historyWord A' w := by rw [h i]
      _ = A i * (B * historyWord A' w) := by rw [mul_assoc]
      _ = _ := by rw [ih]; simp [historyWord, mul_assoc]

/-- Projected expectation-clock response vanishes on a common kernel. -/
theorem projected_clock_zero (P H T : R) (hL : P * H = 0) (hR : H * P = 0) :
    P * comm T H * P = 0 := by
  unfold comm
  calc
    _ = P * T * (H * P) - (P * H) * T * P := by noncomm_ring
    _ = 0 := by rw [hL, hR]; simp

/-- V18: the squared refinement defect equals the difference of second moments. -/
theorem refinement_defect [StarRing R] (I A Ap : R)
    (hA : star A = A) (hAp : star Ap = Ap) (hI : star I * I = 1)
    (hcomp : star I * Ap * I = A) :
    star (Ap * I - I * A) * (Ap * I - I * A) =
      star I * Ap * Ap * I - A * A := by
  calc
    _ = star I * Ap * Ap * I - (star I * Ap * I) * A -
        A * (star I * Ap * I) + A * (star I * I) * A := by
          simp only [star_sub, star_mul, hA, hAp]
          noncomm_ring
    _ = _ := by rw [hcomp, hI]; noncomm_ring

end Operators

section SpectralBounds

/-- Finite positive master energy has exactly the common zero set. -/
theorem master_zero_iff {ι : Type*} [Fintype ι] (x : ι → ℝ) :
    (∑ i, (x i)^2) = 0 ↔ ∀ i, x i = 0 := by
  classical
  constructor
  · intro h i
    have hle : (x i)^2 ≤ ∑ j, (x j)^2 :=
      Finset.single_le_sum (fun j _ => sq_nonneg (x j)) (Finset.mem_univ i)
    rw [h] at hle
    have hz : (x i)^2 = 0 := le_antisymm hle (sq_nonneg _)
    have hmul : x i * x i = 0 := by simpa only [pow_two] using hz
    exact (mul_eq_zero.mp hmul).elim id id
  · intro h
    simp [h]

/-- V4: the positive master gap controls the norm outside the kernel. -/
theorem spectral_gap_distance (gap energy dist2 : ℝ) (hg : 0 < gap)
    (h : gap * dist2 ≤ energy) : dist2 ≤ energy / gap := by
  apply (le_div_iff₀ hg).2
  nlinarith [h]

/-- The exact top-selector gap from the V18 physical corner. -/
theorem physical_selector_gap : (9 / 4 : ℚ) - 243 / 232 = 279 / 232 := by norm_num

/-- V29: the exact quantitative lower bound after the trace/CS estimates. -/
theorem clock_calibration_bound (delta energy trJ : ℝ)
    (hd : 0 ≤ 1 - delta) (ht : 16 * (1 - delta) ≤ trJ)
    (hCS : trJ^2 ≤ (4800000000 / 32041) * energy) :
    (32041 / 18750000) * (1 - delta)^2 ≤ energy := by
  have h1 : 0 ≤ trJ - 16 * (1 - delta) := sub_nonneg.mpr ht
  have h2 : 0 ≤ trJ + 16 * (1 - delta) := by linarith
  have hsq : (16 * (1 - delta))^2 ≤ trJ^2 := by
    nlinarith [mul_nonneg h1 h2]
  nlinarith [hsq, hCS]

/-- V16: two-projector spectral estimate (algebraic root inequality). -/
theorem two_projector_gap (g w p r : ℝ) (hg : 0 < g) (hw : 0 < w)
    (hp : 0 < p) (hr : 0 ≤ r) (heq : r * (g + w - r) = g * w * p) :
    0 < g * w * p / (g + w) ∧ g * w * p / (g + w) ≤ r := by
  have hsum : 0 < g + w := add_pos hg hw
  constructor
  · exact div_pos (mul_pos (mul_pos hg hw) hp) hsum
  · apply (div_le_iff₀ hsum).2
    nlinarith [sq_nonneg r]

end SpectralBounds

/-- V17: the nine actual rational null directions determine the trace-free
part of a symmetric tensor. Six axis and three 3-4-5 contractions are used. -/
theorem nine_null_directions
    (s00 s01 s02 s03 s11 s12 s13 s22 s23 s33 : ℝ)
    (h1p : s00 + 2*s01 + s11 = 0) (h1m : s00 - 2*s01 + s11 = 0)
    (h2p : s00 + 2*s02 + s22 = 0) (h2m : s00 - 2*s02 + s22 = 0)
    (h3p : s00 + 2*s03 + s33 = 0) (h3m : s00 - 2*s03 + s33 = 0)
    (h12 : s00 + (6/5)*s01 + (8/5)*s02 + (9/25)*s11 +
      (24/25)*s12 + (16/25)*s22 = 0)
    (h13 : s00 + (6/5)*s01 + (8/5)*s03 + (9/25)*s11 +
      (24/25)*s13 + (16/25)*s33 = 0)
    (h23 : s00 + (6/5)*s02 + (8/5)*s03 + (9/25)*s22 +
      (24/25)*s23 + (16/25)*s33 = 0) :
    s01 = 0 ∧ s02 = 0 ∧ s03 = 0 ∧ s12 = 0 ∧ s13 = 0 ∧ s23 = 0 ∧
    s11 = -s00 ∧ s22 = -s00 ∧ s33 = -s00 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- Algebraic final step of the optical Einstein implication in four dimensions. -/
theorem einstein_from_trace (Rij Tij gij f k trR trT Lambda : ℝ)
    (hR : Rij = k*Tij + f*gij) (htrace : trR = k*trT + 4*f)
    (hL : Lambda = k*trT/2 + f) :
    Rij - trR/2*gij + Lambda*gij = k*Tij := by rw [hR, htrace, hL]; ring

/-- The encoded neutral electroweak mass matrix's exact characteristic factor. -/
theorem higgs_neutral_mass_factor (v g gp x : ℝ) :
    (v^2*g^2/4 - x) * (v^2*gp^2/4 - x) - (-v^2*g*gp/4)^2 =
      x * (x - v^2*(g^2+gp^2)/4) := by ring

/-- V15: exact invariant mass of the scalar and TT free poles. -/
theorem massless_pole (p : ℝ) : p^2 - p^2 = 0 := sub_self _

theorem spectator_offset (p gap : ℝ) :
    (p + gap)^2 - p^2 = gap^2 + 2*gap*p := by ring

/-- The diagonal Yukawa freedom in the encoded SM, with a nonzero VEV. -/
theorem yukawa_realizes_any (v s m : ℝ) (hv : v ≠ 0) (hs : s ≠ 0) :
    (v/s)*(s/v*m) = m := by field_simp [hv, hs] <;> ring

/-- The six-times-hypercharge spectrum of the 16 internal states. -/
def sixY : Fin 16 → ℤ := ![1,1,1,1,1,1,-4,-4,-4,2,2,2,-3,-3,6,0]

theorem hypercharge_trace_zero : (∑ i : Fin 16, sixY i) = 0 := by decide

theorem hypercharge_cubic_zero : (∑ i : Fin 16, (sixY i)^3) = 0 := by decide

/-- The exact algebraic/trigonometric part of the GW170817 V15 bound.
The observed speed bound is an input, not a theorem of Lean. -/
theorem gw170817_sine_bound (x : ℝ)
    (h : 1 - Real.cos (2*x) ≤ 3 / (10^15 : ℝ)) :
    (Real.sin x)^2 ≤ 3 / (2 * (10^15 : ℝ)) := by
  rw [Real.cos_two_mul] at h
  nlinarith [Real.sin_sq_add_cos_sq x]

/-- Walsh tetrahedron: exact squared unnormalized norms and inner products. -/
def walsh : Fin 4 → Fin 3 → ℤ := ![![1,1,1], ![1,-1,-1], ![-1,1,-1], ![-1,-1,1]]

theorem walsh_inner : ∀ i j : Fin 4,
    (∑ k : Fin 3, walsh i k * walsh j k) = if i = j then 3 else -1 := by decide

end
end BQG
