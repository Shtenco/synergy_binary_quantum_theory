import BQG.ContinuumGR

/-! The exact ordered-route decomposition of Reverse V18.
No modification of the historical Hamiltonian is assumed. The ordered
pair bracket cancels the route defect; its independent realization by
original graph histories is a separate physical identification.
All definitions below use doubled (unscaled) coefficients to avoid
introducing scalar-division hypotheses in noncommutative rings. -/
namespace BQG.OrderedHistory
open Filter Topology

section Ring
variable {R : Type*} [Ring R]

def evenRoute (Ω N : R) : R := N*Ω+Ω*N
def oddRoute (Ω N : R) : R := Ω*N-N*Ω
def routeShift (Ω N M : R) : R := N*Ω*Ω*M-M*Ω*Ω*N

/-- Exact decomposition, including the correction for noncommuting lapses. -/
theorem ordered_split_general (Ω N M : R) :
    comm (evenRoute Ω N) (evenRoute Ω M) -
      comm (oddRoute Ω N) (oddRoute Ω M) =
    2*(routeShift Ω N M + Ω*comm N M*Ω) := by
  unfold evenRoute oddRoute routeShift comm
  noncomm_ring

/-- For scalar lapses the odd ordering cancels the entire route anomaly,
even when the components of the original metric do not commute. -/
theorem ordered_split_compensation (Ω N M : R) (h : N*M=M*N) :
    comm (evenRoute Ω N) (evenRoute Ω M) -
      comm (oddRoute Ω N) (oddRoute Ω M) = 2*routeShift Ω N M := by
  rw [ordered_split_general]
  simp [comm, h]

/-- The identity survives any physical projection or weighted sandwich.
No invariance of the kernel under individual route actions is assumed. -/
theorem ordered_projected_compensation (P Ω N M : R) (h : N*M=M*N) :
    P*(comm (evenRoute Ω N) (evenRoute Ω M) -
      comm (oddRoute Ω N) (oddRoute Ω M))*P =
    P*(2*routeShift Ω N M)*P := by
  rw [ordered_split_compensation Ω N M h]

/-- An explicit two-ordering block realization. This is an algebraic
candidate, not a derivation of an additional physical carrier. -/
def orderBlock (Ω N : R) : Matrix (Fin 2) (Fin 2) R :=
  !![evenRoute Ω N, oddRoute Ω N; -oddRoute Ω N, -evenRoute Ω N]

theorem ordered_block_upper (Ω N M : R) (h : N*M=M*N) :
    comm (orderBlock Ω N) (orderBlock Ω M) 0 0 = 2*routeShift Ω N M := by
  calc
    _ = comm (evenRoute Ω N) (evenRoute Ω M) -
          comm (oddRoute Ω N) (oddRoute Ω M) := by
      simp [comm, orderBlock, Matrix.mul_apply, Fin.sum_univ_two] <;> noncomm_ring
    _ = _ := ordered_split_compensation Ω N M h

/-- The same simple block realization has an off-diagonal bracket.
Consequently upper-corner closure does not establish full physical HDA. -/
theorem ordered_block_leakage (Ω N M : R) (h : N*M=M*N) :
    comm (orderBlock Ω N) (orderBlock Ω M) 0 1 = 2*routeShift Ω N M := by
  have he : comm (orderBlock Ω N) (orderBlock Ω M) 0 1 =
      2*(routeShift Ω N M - Ω*comm N M*Ω) := by
    simp [comm, orderBlock, Matrix.mul_apply, Fin.sum_univ_two,
      evenRoute, oddRoute, routeShift] <;> noncomm_ring
  rw [he]
  simp [comm, h]

end Ring

/-- The compensated bracket has the same weak matrix-element limit as
the independent shift at every regulator. Individual residual terms
need not converge. This theorem does not assume or prove that the
actual microscopic histories supply the odd-ordering contribution. -/
theorem compensated_matrix_element_limit {R : Type*} [Ring R]
    (Ω N M : ℕ → R) (element : ℕ → R → ℂ) (z : ℂ)
    (hl : ∀ n, N n*M n=M n*N n)
    (hs : Tendsto (fun n => element n (2*routeShift (Ω n) (N n) (M n)))
      atTop (𝓝 z)) :
    Tendsto (fun n => element n
      (comm (evenRoute (Ω n) (N n)) (evenRoute (Ω n) (M n)) -
       comm (oddRoute (Ω n) (N n)) (oddRoute (Ω n) (M n)))) atTop (𝓝 z) := by
  have he : (fun n => element n
      (comm (evenRoute (Ω n) (N n)) (evenRoute (Ω n) (M n)) -
       comm (oddRoute (Ω n) (N n)) (oddRoute (Ω n) (M n)))) =
      (fun n => element n (2*routeShift (Ω n) (N n) (M n))) := by
    funext n
    rw [ordered_split_compensation _ _ _ (hl n)]
  rw [he]
  exact hs

end BQG.OrderedHistory
