import Mathlib

/-! Exact algebraic lemmas for the V6/V15 encoded Spin(10) gauge audit.
The CAR/Clifford relations and projected support are explicit premises.
The original V6 matrix checks are separate rational computations. -/
namespace BQG.GaugeDynamics
set_option maxRecDepth 4096
set_option maxHeartbeats 0

theorem car_bilinear_commutator {R : Type*} [Ring R]
    (a b c d r s : R)
    (hbc : b*c = r-c*b) (hda : d*a = s-a*d)
    (hac : a*c = -(c*a)) (hbd : b*d = -(d*b)) :
    (a*b)*(c*d)-(c*d)*(a*b) = a*r*d-c*s*b := by
  calc
    _ = a*(b*c)*d-c*(d*a)*b := by noncomm_ring
    _ = a*(r-c*b)*d-c*(s-a*d)*b := by rw [hbc,hda]
    _ = a*r*d-c*s*b-(a*c)*(b*d)+(c*a)*(d*b) := by noncomm_ring
    _ = a*r*d-c*s*b := by rw [hac,hbd]; noncomm_ring

theorem clifford_bivector_commutator {R : Type*} [Ring R]
    (a b c d p q r s : R)
    (hbc : b*c = p-c*b) (hac : a*c = q-c*a)
    (hbd : b*d = r-d*b) (had : a*d = s-d*a) :
    (a*b)*(c*d)-(c*d)*(a*b) =
      a*p*d-q*b*d+c*a*r-c*s*b := by
  calc
    _ = a*(b*c)*d-c*d*a*b := by noncomm_ring
    _ = a*(p-c*b)*d-c*d*a*b := by rw [hbc]
    _ = a*p*d-(a*c)*(b*d)-c*d*a*b := by noncomm_ring
    _ = a*p*d-(q-c*a)*(b*d)-c*d*a*b := by rw [hac]
    _ = a*p*d-q*b*d+c*a*(b*d)-c*d*a*b := by noncomm_ring
    _ = a*p*d-q*b*d+c*a*(r-d*b)-c*d*a*b := by rw [hbd]
    _ = a*p*d-q*b*d+c*a*r-c*(a*d)*b-c*d*a*b := by noncomm_ring
    _ = a*p*d-q*b*d+c*a*r-c*(s-d*a)*b-c*d*a*b := by rw [had]
    _ = _ := by noncomm_ring

/-- The original V6 projected words have two-sided one-dimensional
support; the identity below is the abstract support reduction. -/
theorem word_sandwich_support {R : Type*} [Ring R]
    (e x w y : R) (hx : e*x=x) (hy : y*e=y) :
    e*(x*w*y)*e = x*w*y := by
  calc
    _ = (e*x)*w*(y*e) := by noncomm_ring
    _ = _ := by rw [hx,hy]

theorem common_projector_commutes {R : Type*} [Ring R]
    (e a b : R) (he : e*e=e)
    (ha : e*a=a*e) (hb : e*b=b*e) (hab : a*b=b*a) :
    (a*e)*(b*e) = (b*e)*(a*e) := by
  calc
    _ = a*(e*b)*e := by noncomm_ring
    _ = a*b*(e*e) := by rw [hb]; noncomm_ring
    _ = b*a*e := by rw [he,hab]
    _ = b*a*(e*e) := by rw [he]
    _ = b*(a*e)*e := by noncomm_ring
    _ = b*(e*a)*e := by rw [ha]
    _ = _ := by noncomm_ring

/-- Matrix coefficients of the rank-one node leakage Gram. -/
theorem node_gram_bounds :
    (4294967296/7 : ℚ)-134217728 = 3355443200/7 ∧
    (4294967296/7 : ℚ)+4*134217728 = 8053063680/7 ∧
    (0 : ℚ) < 3355443200/7 := by norm_num

theorem node_gram_transverse {ι : Type*} [Fintype ι]
    (a b : ℝ) (s x : ι → ℝ)
    (h : (∑ i, s i * x i) = 0) (j : ι) :
    (a-b)*x j+b*s j*(∑ i, s i*x i) = (a-b)*x j := by
  rw [h]; ring

theorem node_gram_parallel (a b u : ℝ) :
    (a-b)*u+b*u*5 = (a+4*b)*u := by ring

def weight : Fin 5 → ℤ := ![-2,-2,-2,3,3]

/-- No pair-creation root of D5 is neutral under the chosen Y. -/
theorem pair_charge_nonzero :
    ∀ i j : Fin 5, weight i + weight j ≠ 0 := by decide

/-- Eight ordered off-diagonal number-preserving roots are neutral. -/
theorem neutral_difference_roots :
    ((Finset.univ : Finset (Fin 5 × Fin 5)).filter
      (fun p => p.1 ≠ p.2 ∧ weight p.1 = weight p.2)).card = 8 := by decide

theorem centralizer_root_counts :
    (5+8 : ℕ) = 13 ∧ (4+8 : ℕ) = 12 ∧
    (45-13 : ℕ) = 32 := by decide

/-- Internal chirality: charges in occupation-mask order. -/
def hypercharge6 : Fin 16 → ℤ := ![0,-4,-4,-4,1,1,1,-3,1,1,1,-3,6,2,2,2]
def extraX : Fin 16 → ℤ := ![5,1,1,1,1,1,1,-3,1,1,1,-3,1,-3,-3,-3]

theorem sterile_only_bilinear :
    ∀ i j : Fin 16, hypercharge6 i+hypercharge6 j=0 ↔ i=0 ∧ j=0 := by decide

theorem extra_charge_trace :
    (∑ i : Fin 16, extraX i) = 0 := by decide

theorem extra_charge_cubic :
    (∑ i : Fin 16, (extraX i)^3) = 0 := by decide

theorem sterile_extra_charge : extraX 0 = 5 := by decide

/-- A nonzero charged amplitude is not invariant under a nontrivial
infinitesimal phase rotation. A ray/projector has no such condition. -/
theorem charged_amplitude_selects_zero (q t v : ℝ)
    (hq : q ≠ 0) (hv : v ≠ 0) (h : q*t*v=0) : t=0 := by
  have h1 : q*t=0 := (mul_eq_zero.mp h).resolve_right hv
  exact (mul_eq_zero.mp h1).resolve_left hq

theorem wilson_triangle_covariance {G : Type*} [Group G]
    (g0 g1 g2 u v w : G) :
    (g0*u*g1⁻¹)*(g1*v*g2⁻¹)*(g2*w*g0⁻¹) = g0*(u*v*w)*g0⁻¹ := by
  simp [mul_assoc]

theorem pure_gauge_triangle {G : Type*} [Group G] (g0 g1 g2 : G) :
    (g0*g1⁻¹)*(g1*g2⁻¹)*(g2*g0⁻¹) = 1 := by
  simp [mul_assoc]

theorem invariant_projector_mass_commutes {R : Type*} [Ring R]
    (p q t : R) (hp : p*t=t*p) (hq : q*t=t*q) :
    (p+q)*t=t*(p+q) := by rw [add_mul,mul_add,hp,hq]

end BQG.GaugeDynamics
