import BQG.Continuation
import BQG.OpticalV17

/-! Historical dependency composition. All carrier identifications and
physical focusing assumptions are explicit theorem premises, not axioms.
The tensor result uses the original nine rational null contractions.
-/
namespace BQG
noncomputable section

/-- V17 optical implication for all ten independent symmetric components,
including the trace step and the matter source. The common Lorentz frame
and null-focusing condition are explicit inputs. -/
theorem optical_einstein_components
    (s00 s01 s02 s03 s11 s12 s13 s22 s23 s33 : ℝ)
    (h1p : s00 + 2*s01 + s11 = 0) (h1m : s00 - 2*s01 + s11 = 0)
    (h2p : s00 + 2*s02 + s22 = 0) (h2m : s00 - 2*s02 + s22 = 0)
    (h3p : s00 + 2*s03 + s33 = 0) (h3m : s00 - 2*s03 + s33 = 0)
    (h12 : s00 + (6/5)*s01 + (8/5)*s02 + (9/25)*s11 +
      (24/25)*s12 + (16/25)*s22 = 0)
    (h13 : s00 + (6/5)*s01 + (8/5)*s03 + (9/25)*s11 +
      (24/25)*s13 + (16/25)*s33 = 0)
    (h23 : s00 + (6/5)*s02 + (8/5)*s03 + (9/25)*s22 +
      (24/25)*s23 + (16/25)*s33 = 0)
    (trR trT k Λ : ℝ)
    (htrace : trR - k*trT = -s00+s11+s22+s33)
    (hΛ : Λ = k*trT/2 - s00) :
    (s00 + trR/2 - Λ = 0) ∧
    (s11 - trR/2 + Λ = 0) ∧
    (s22 - trR/2 + Λ = 0) ∧
    (s33 - trR/2 + Λ = 0) ∧
    s01 = 0 ∧ s02 = 0 ∧ s03 = 0 ∧ s12 = 0 ∧ s13 = 0 ∧ s23 = 0 := by
  obtain ⟨a,b,c,d,e,f,g,h,j⟩ :=
    nine_null_directions s00 s01 s02 s03 s11 s12 s13 s22 s23 s33
      h1p h1m h2p h2m h3p h3m h12 h13 h23
  exact ⟨by linarith [g,h,j], by linarith [g,h,j],
    by linarith [g,h,j], by linarith [g,h,j], a,b,c,d,e,f⟩

/-- V17 radial clock concatenation, without assuming transverse refoliation. -/
def clockJoin (a b : ℝ × ℝ) : ℝ × ℝ :=
  (a.1+b.1, a.2 + Real.exp a.1*b.2)

theorem clock_join_assoc (a b c : ℝ × ℝ) :
    clockJoin (clockJoin a b) c = clockJoin a (clockJoin b c) := by
  apply Prod.ext
  · simp [clockJoin, add_assoc]
  · simp [clockJoin, Real.exp_add]
    ring

/-- V21/V27: transport is faithful when the two-sided inverse exists. -/
theorem transport_reflects_equality {R : Type*} [Ring R]
    (W V A B : R) (hVW : V*W=1) (hWV : W*V=1) :
    transport W V A = transport W V B ↔ A=B := by
  constructor
  · intro h
    have h' : V * (W*A*V) * W = V * (W*B*V) * W :=
      congrArg (transport V W) h
    calc
      A = (V*W)*A*(V*W) := by rw [hVW, one_mul, mul_one]
      _ = V*(W*A*V)*W := by noncomm_ring
      _ = V*(W*B*V)*W := h'
      _ = (V*W)*B*(V*W) := by noncomm_ring
      _ = B := by rw [hVW, one_mul, mul_one]
  · intro h
    rw [h]

/-- V18 and V21 composition: actual generator intertwining transfers a
commutator relation to the image of the history map. -/
theorem history_transfers_bracket {R : Type*} [Ring R]
    (I A B Ap Bp T Tp : R)
    (hA : I*A=Ap*I) (hB : I*B=Bp*I) (hT : I*T=Tp*I)
    (h : comm A B=T) :
    comm Ap Bp * I = Tp*I := by
  rw [← commutator_intertwines I A B Ap Bp hA hB, h, hT]

end
end BQG
