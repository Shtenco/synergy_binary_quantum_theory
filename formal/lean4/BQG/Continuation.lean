import BQG.Core

/-! # BQG continuation: ordered operator transport and weak limits
Exact algebraic consequences of the archived reverse_hda, mass_hda, and
algebraic_limit reports. No assumption of the original microscopic HDA is
introduced as a global declaration. The radial theorem concerns formal
coefficients; it does not assert analytic convergence of an operator series.
The weak limit theorem requires convergence of the first actions and target
matrix elements. These hypotheses must be checked on the original physical
family separately.
-/
namespace BQG

section OrderedOperators
variable {R : Type*} [Ring R]

/-- Unlike a central coefficient transport, this preserves the ordered product
of a potentially noncommuting metric coefficient and a spatial generator. -/
theorem ordered_structure_transport (W V A B z q D : R)
    (hinv : V * W = 1) (h : comm A B = z * (q * D)) :
    comm (transport W V A) (transport W V B) =
      transport W V z * (transport W V q * transport W V D) := by
  calc
    _ = transport W V (comm A B) := transport_comm W V A B hinv
    _ = transport W V (z * (q * D)) := by rw [h]
    _ = _ := by
      rw [transport_mul W V q D hinv, transport_mul W V z (q * D) hinv]

/-- An intertwiner for two first actions intertwines their commutator without
requiring an inverse or commuting structure operators. -/
theorem commutator_intertwines (I A B Ap Bp : R)
    (hA : I * A = Ap * I) (hB : I * B = Bp * I) :
    I * comm A B = comm Ap Bp * I := by
  calc
    _ = (I * A) * B - (I * B) * A := by unfold comm; noncomm_ring
    _ = (Ap * I) * B - (Bp * I) * A := by rw [hA, hB]
    _ = Ap * (I * B) - Bp * (I * A) := by noncomm_ring
    _ = Ap * (Bp * I) - Bp * (Ap * I) := by rw [hA, hB]
    _ = _ := by unfold comm; noncomm_ring

/-- Exact closure is equivalent to cancellation of the vertical curvature
defect under the stated common-algebra geometric/product-rule identities. -/
theorem reverse_HDA_closed_iff (QA QB QC BA BB BC dAB dBA z : R)
    (hQ : comm QA QB = z * QC)
    (hAB : comm QA BB = -(z * dAB))
    (hBA : comm QB BA = -(z * dBA)) :
    comm (QA + BA) (QB + BB) = z * (QC + BC) ↔
      comm BA BB = z * (dAB - dBA + BC) := by
  have hdef := reverse_HDA_defect QA QB QC BA BB BC dAB dBA z hQ hAB hBA
  constructor
  · intro h
    have hz : comm (QA + BA) (QB + BB) - z * (QC + BC) = 0 :=
      sub_eq_zero.mpr h
    rw [hz] at hdef
    exact sub_eq_zero.mp hdef.symm
  · intro h
    have hz : comm BA BB - z * (dAB - dBA + BC) = 0 :=
      sub_eq_zero.mpr h
    rw [hz] at hdef
    exact sub_eq_zero.mp hdef

/-- The exact cross-commutator cancellation behind the ultralocal
potential-freedom result. It does not fix the physical Yukawa couplings. -/
theorem potential_HH_invariant (Hn Hm Un Um : R)
    (hcross : comm Hn Um = comm Hm Un)
    (hu : comm Un Um = 0) :
    comm (Hn + Un) (Hm + Um) = comm Hn Hm := by
  calc
    _ = comm Hn Hm + comm Hn Um - comm Hm Un + comm Un Um := by
      unfold comm
      noncomm_ring
    _ = _ := by rw [hcross, hu]; abel

end OrderedOperators

section Radial
variable {R : Type*} [Ring R] [Module ℝ R]

/-- Homogeneous coefficient recursion from the flat radial equation.
This is a formal all-order construction, not a convergence assertion. -/
noncomputable def radialCoefficients (X Xj : R) : ℕ → R
  | 0 => Xj
  | n + 1 => (((n + 2 : ℕ) : ℝ)⁻¹) • comm X (radialCoefficients X Xj n)

theorem radial_coefficients_zero (X Xj : R) :
    radialCoefficients X Xj 0 = Xj := rfl

theorem radial_coefficients_step (X Xj : R) (n : ℕ) :
    ((n + 2 : ℕ) : ℝ) • radialCoefficients X Xj (n + 1) =
      comm X (radialCoefficients X Xj n) := by
  have hn : ((n + 2 : ℕ) : ℝ) ≠ 0 := by positivity
  change ((n + 2 : ℕ) : ℝ) •
    ((((n + 2 : ℕ) : ℝ)⁻¹) • comm X (radialCoefficients X Xj n)) = _
  rw [smul_smul, mul_inv_cancel₀ hn, one_smul]

/-- Every formal solution of the radial recurrence has exactly the
canonical coefficient at every natural degree. -/
theorem radial_coefficients_unique (X Xj : R) (C : ℕ → R)
    (h0 : C 0 = Xj)
    (hstep : ∀ n : ℕ, ((n + 2 : ℕ) : ℝ) • C (n + 1) = comm X (C n)) :
    ∀ n, C n = radialCoefficients X Xj n := by
  intro n
  induction n with
  | zero => exact h0
  | succ n ih =>
    have hn : ((n + 2 : ℕ) : ℝ) ≠ 0 := by positivity
    calc
      C (n + 1) = (((n + 2 : ℕ) : ℝ)⁻¹) •
          (((n + 2 : ℕ) : ℝ) • C (n + 1)) := by
            rw [smul_smul, inv_mul_cancel₀ hn, one_smul]
      _ = (((n + 2 : ℕ) : ℝ)⁻¹) • comm X (radialCoefficients X Xj n) := by
        rw [hstep n, ih]
      _ = radialCoefficients X Xj (n + 1) := rfl

end Radial

section WeakLimits
open Filter Topology

/-- Passing to limits of regulated matrix elements and a vanishing anomaly. -/
theorem weak_scalar_commutator_limit
    {a b d e : ℕ → ℂ} {A B D z : ℂ}
    (ha : Tendsto a atTop (𝓝 A)) (hb : Tendsto b atTop (𝓝 B))
    (hd : Tendsto d atTop (𝓝 D)) (he : Tendsto e atTop (𝓝 0))
    (hreg : ∀ n, a n - b n = z * d n + e n) :
    A - B = z * D := by
  have hz : Tendsto (fun _ : ℕ => z) atTop (𝓝 z) := tendsto_const_nhds
  have hleft : Tendsto (fun n => a n - b n) atTop (𝓝 (A - B)) := ha.sub hb
  have hright : Tendsto (fun n => z * d n + e n) atTop (𝓝 (z * D + 0)) :=
    (hz.mul hd).add he
  have hfun : (fun n => a n - b n) = (fun n => z * d n + e n) := funext hreg
  rw [hfun] at hleft
  simpa only [add_zero] using (tendsto_nhds_unique hleft hright)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
local notation "⟪" x ", " y "⟫" => @inner ℂ E _ x y

/-- Moving the left action to the bra requires only the two indicated
symmetry equalities on the chosen vectors. -/
theorem weak_commutator_form (A B : E → E) (φ ψ : E)
    (hA : ⟪φ, A (B ψ)⟫ = ⟪A φ, B ψ⟫)
    (hB : ⟪φ, B (A ψ)⟫ = ⟪B φ, A ψ⟫) :
    ⟪φ, A (B ψ) - B (A ψ)⟫ =
      ⟪A φ, B ψ⟫ - ⟪B φ, A ψ⟫ := by
  rw [inner_sub_right, hA, hB]

/-- Strong convergence of each first action suffices for convergence of the
weak commutator form, with convergent target matrix elements and vanishing
anomaly. No convergence of the ordered second actions is needed.
The same theorem applies separately to HH, DH and DD on a common carrier. -/
theorem weak_commutator_limit
    {a b c d : ℕ → E} {A B C D : E}
    {target defect : ℕ → ℂ} {t z : ℂ}
    (ha : Tendsto a atTop (𝓝 A)) (hb : Tendsto b atTop (𝓝 B))
    (hc : Tendsto c atTop (𝓝 C)) (hd : Tendsto d atTop (𝓝 D))
    (ht : Tendsto target atTop (𝓝 t)) (he : Tendsto defect atTop (𝓝 0))
    (hreg : ∀ n, ⟪a n, b n⟫ - ⟪c n, d n⟫ = z * target n + defect n) :
    ⟪A, B⟫ - ⟪C, D⟫ = z * t := by
  exact weak_scalar_commutator_limit
    (ha.inner (𝕜 := ℂ) hb) (hc.inner (𝕜 := ℂ) hd) ht he hreg

end WeakLimits
end BQG

#print axioms BQG.ordered_structure_transport
#print axioms BQG.commutator_intertwines
#print axioms BQG.reverse_HDA_closed_iff
#print axioms BQG.potential_HH_invariant
#print axioms BQG.radial_coefficients_zero
#print axioms BQG.radial_coefficients_step
#print axioms BQG.radial_coefficients_unique
#print axioms BQG.weak_scalar_commutator_limit
#print axioms BQG.weak_commutator_form
#print axioms BQG.weak_commutator_limit
