import BQG.Continuation

/-! Reverse V26/V29: norm-controlled elimination of normal directions.
The finite edge witness is certified separately by exact-input interval
arithmetic. These theorems do not assert that the directional lower
bound has been established on the entire original carrier. -/
namespace BQG.EdgeElimination

/-- A bounded analysis map may have a small, rigorously bounded
normal leakage. A positive lower bound of its spatial action can
nevertheless imply a lower bound on every joint residual. -/
theorem edge_elimination_scalar
    (r n y ell q a K : ℝ)
    (hr : 0 ≤ r) (hn : 0 ≤ n) (hy : 0 ≤ y)
    (ha : 0 ≤ a) (hq : 0 ≤ q)
    (hB : n ≤ r + K*y)
    (hC : ell*y ≤ q*r+a*n) :
    (ell-a*K)*y ≤ (q+a)*r := by
  have h := mul_le_mul_of_nonneg_left hB ha
  nlinarith

/-- Coercivity for every normal choice, hence also for the minimized
Schur complement. Here s bounds the true B from below; e bounds F B;
q bounds F, K bounds C, and ell bounds F C from below. -/
theorem projected_residual_lower
    {E F H G : Type*}
    [NormedAddCommGroup E] [NormedAddCommGroup F]
    [NormedAddCommGroup H] [NormedAddCommGroup G]
    (B : E → H) (C : F → H) (L : H →+ G)
    (s e q K ell : ℝ) (hs : 0 < s) (he : 0 ≤ e)
    (hq : 0 ≤ q) (hK : 0 ≤ K)
    (hB : ∀ x, s*‖x‖ ≤ ‖B x‖)
    (hC : ∀ y, ‖C y‖ ≤ K*‖y‖)
    (hL : ∀ z, ‖L z‖ ≤ q*‖z‖)
    (hLB : ∀ x, ‖L (B x)‖ ≤ e*‖x‖)
    (hLC : ∀ y, ell*‖y‖ ≤ ‖L (C y)‖)
    (x : E) (y : F) :
    (ell-(e/s)*K)*‖y‖ ≤ (q+e/s)*‖B x+C y‖ := by
  have hb : ‖B x‖ ≤ ‖B x+C y‖+‖C y‖ := by
    calc
      ‖B x‖ = ‖(B x+C y)-C y‖ := by rw [add_sub_cancel_right]
      _ ≤ _ := norm_sub_le _ _
  have h1 : s*‖x‖ ≤ ‖B x+C y‖+K*‖y‖ :=
    (hB x).trans (hb.trans (add_le_add_left (hC y) _))
  have h2 : ‖L (C y)‖ ≤ ‖L (B x+C y)‖+‖L (B x)‖ := by
    calc
      ‖L (C y)‖ = ‖L (B x+C y)-L (B x)‖ := by
        rw [map_add, add_sub_cancel_left]
      _ ≤ _ := norm_sub_le _ _
  have h3 : ell*‖y‖ ≤ q*‖B x+C y‖+e*‖x‖ :=
    (hLC y).trans (h2.trans (add_le_add (hL _) (hLB _)))
  have ha : 0 ≤ e/s := div_nonneg he hs.le
  have hm : (e/s)*(s*‖x‖) ≤ (e/s)*(‖B x+C y‖+K*‖y‖) :=
    mul_le_mul_of_nonneg_left h1 ha
  have hcancel : (e/s)*s=e := div_mul_cancel₀ e hs.ne'
  calc
    (ell-(e/s)*K)*‖y‖ = ell*‖y‖-(e/s)*K*‖y‖ := by ring
    _ ≤ q*‖B x+C y‖+e*‖x‖-(e/s)*K*‖y‖ := sub_le_sub_right h3 _
    _ ≤ (q+e/s)*‖B x+C y‖ := by
      calc
        _ = q*‖B x+C y‖+(e/s)*(s*‖x‖)-(e/s)*K*‖y‖ := by rw [← mul_assoc, hcancel]
        _ ≤ q*‖B x+C y‖+(e/s)*(‖B x+C y‖+K*‖y‖)-(e/s)*K*‖y‖ := by
          exact sub_le_sub_right (add_le_add_left hm _) _
        _ = _ := by ring

/-- Squared lower bound transferred after the positive margin is verified.
No numerical eigenvalue or original amplitude positivity is assumed
by this module. -/
theorem squared_residual_lower
    (r y a b : ℝ) (hr : 0 ≤ r) (hy : 0 ≤ y)
    (ha : 0 ≤ a) (hb : 0 < b)
    (h : a*y ≤ b*r) :
    (a/b)^2*y^2 ≤ r^2 := by
  have h1 : a/b*y ≤ r := by
    rw [div_mul_eq_mul_div]
    exact (div_le_iff₀ hb).2 (by simpa [mul_comm r b] using h)
  have h2 : 0 ≤ a/b*y := mul_nonneg (div_nonneg ha hb.le) hy
  calc
    _ = (a/b*y)^2 := by ring
    _ ≤ r^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr h1) (add_nonneg h2 hr)]

end BQG.EdgeElimination
