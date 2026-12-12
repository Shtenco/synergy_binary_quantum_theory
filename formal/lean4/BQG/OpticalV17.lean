import BQG.Core

/-! # V17: exact nine-ray optical reconstruction

The 27 screen measurements below are reconstructed from the original V17
ray convention and the archived monolith optical_matter() routine. The 20
coordinates are the upper triangle of the symmetric bivector matrix in
order 01,02,03,12,13,23, omitting entry (2,3); the omitted entry is
R[1,4]-R[0,5] by algebraic Bianchi. Every screen row is multiplied by
625, uniformly, since all ray and screen vectors were multiplied by 5.
This is pointwise algebraic curvature reconstruction in an already
specified common Lorentz frame, not microscopic metric existence.
-/
namespace BQG.V17
set_option maxHeartbeats 4000000
noncomputable section

def opticalMap (x : Fin 20 → ℝ) : Fin 27 → ℝ := fun i =>
  match i.val with
  | 0 => (625 : ℝ) * x 6 + (-1250 : ℝ) * x 8 + (625 : ℝ) * x 14
  | 1 => (625 : ℝ) * x 5 + (625 : ℝ) * x 7 + (-1250 : ℝ) * x 9 + (625 : ℝ) * x 15
  | 2 => (625 : ℝ) * x 11 + (-1250 : ℝ) * x 12 + (625 : ℝ) * x 17
  | 3 => (625 : ℝ) * x 6 + (1250 : ℝ) * x 8 + (625 : ℝ) * x 14
  | 4 => (-625 : ℝ) * x 5 + (625 : ℝ) * x 7 + (1250 : ℝ) * x 9 + (625 : ℝ) * x 15
  | 5 => (625 : ℝ) * x 11 + (1250 : ℝ) * x 12 + (625 : ℝ) * x 17
  | 6 => (625 : ℝ) * x 0 + (1250 : ℝ) * x 3 + (625 : ℝ) * x 14
  | 7 => (625 : ℝ) * x 2 + (-1250 : ℝ) * x 5 + (625 : ℝ) * x 9 + (-625 : ℝ) * x 16
  | 8 => (625 : ℝ) * x 11 + (-1250 : ℝ) * x 13 + (625 : ℝ) * x 19
  | 9 => (625 : ℝ) * x 0 + (-1250 : ℝ) * x 3 + (625 : ℝ) * x 14
  | 10 => (625 : ℝ) * x 2 + (1250 : ℝ) * x 5 + (-625 : ℝ) * x 9 + (-625 : ℝ) * x 16
  | 11 => (625 : ℝ) * x 11 + (1250 : ℝ) * x 13 + (625 : ℝ) * x 19
  | 12 => (625 : ℝ) * x 0 + (1250 : ℝ) * x 4 + (625 : ℝ) * x 17
  | 13 => (625 : ℝ) * x 1 + (625 : ℝ) * x 5 + (625 : ℝ) * x 9 + (625 : ℝ) * x 18
  | 14 => (625 : ℝ) * x 6 + (1250 : ℝ) * x 10 + (625 : ℝ) * x 19
  | 15 => (625 : ℝ) * x 0 + (-1250 : ℝ) * x 4 + (625 : ℝ) * x 17
  | 16 => (625 : ℝ) * x 1 + (-625 : ℝ) * x 5 + (-625 : ℝ) * x 9 + (625 : ℝ) * x 18
  | 17 => (625 : ℝ) * x 6 + (-1250 : ℝ) * x 10 + (625 : ℝ) * x 19
  | 18 => (400 : ℝ) * x 0 + (-600 : ℝ) * x 1 + (-1000 : ℝ) * x 3 + (225 : ℝ) * x 6 + (750 : ℝ) * x 8 + (625 : ℝ) * x 14
  | 19 => (-500 : ℝ) * x 2 + (-300 : ℝ) * x 4 + (-1025 : ℝ) * x 5 + (375 : ℝ) * x 7 + (850 : ℝ) * x 9 + (300 : ℝ) * x 10 + (375 : ℝ) * x 15 + (500 : ℝ) * x 16
  | 20 => (625 : ℝ) * x 11 + (750 : ℝ) * x 12 + (1000 : ℝ) * x 13 + (225 : ℝ) * x 17 + (600 : ℝ) * x 18 + (400 : ℝ) * x 19
  | 21 => (400 : ℝ) * x 0 + (-600 : ℝ) * x 2 + (-1000 : ℝ) * x 4 + (225 : ℝ) * x 11 + (750 : ℝ) * x 12 + (625 : ℝ) * x 17
  | 22 => (-500 : ℝ) * x 1 + (-300 : ℝ) * x 3 + (175 : ℝ) * x 5 + (375 : ℝ) * x 7 + (850 : ℝ) * x 9 + (-300 : ℝ) * x 13 + (375 : ℝ) * x 15 + (-500 : ℝ) * x 18
  | 23 => (625 : ℝ) * x 6 + (750 : ℝ) * x 8 + (-1000 : ℝ) * x 10 + (225 : ℝ) * x 14 + (-600 : ℝ) * x 16 + (400 : ℝ) * x 19
  | 24 => (400 : ℝ) * x 6 + (-600 : ℝ) * x 7 + (-1000 : ℝ) * x 10 + (225 : ℝ) * x 11 + (750 : ℝ) * x 13 + (625 : ℝ) * x 19
  | 25 => (-500 : ℝ) * x 1 + (375 : ℝ) * x 2 + (850 : ℝ) * x 5 + (300 : ℝ) * x 8 + (175 : ℝ) * x 9 + (-300 : ℝ) * x 12 + (-375 : ℝ) * x 16 + (-500 : ℝ) * x 18
  | 26 => (625 : ℝ) * x 0 + (-750 : ℝ) * x 3 + (-1000 : ℝ) * x 4 + (225 : ℝ) * x 14 + (600 : ℝ) * x 15 + (400 : ℝ) * x 17
  | _ => 0

/-- Constant sectional curvature direction, with first coordinate c. -/
def curvatureRay (c : ℝ) : Fin 20 → ℝ := fun i =>
  match i.val with
  | 0 => c
  | 1 => 0
  | 2 => 0
  | 3 => 0
  | 4 => 0
  | 5 => 0
  | 6 => c
  | 7 => 0
  | 8 => 0
  | 9 => 0
  | 10 => 0
  | 11 => c
  | 12 => 0
  | 13 => 0
  | 14 => -c
  | 15 => 0
  | 16 => 0
  | 17 => -c
  | 18 => 0
  | 19 => -c
  | _ => 0

/-- Each of the 27 original screen contractions kills this direction. -/
theorem optical_constant_curvature_invisible (c : ℝ) :
    ∀ i : Fin 27, opticalMap (curvatureRay c) i = 0 := by
  intro i
  have hc : ∀ i : Fin 27, i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 ∨ i = 5 ∨ i = 6 ∨ i = 7 ∨ i = 8 ∨ i = 9 ∨ i = 10 ∨ i = 11 ∨ i = 12 ∨ i = 13 ∨ i = 14 ∨ i = 15 ∨ i = 16 ∨ i = 17 ∨ i = 18 ∨ i = 19 ∨ i = 20 ∨ i = 21 ∨ i = 22 ∨ i = 23 ∨ i = 24 ∨ i = 25 ∨ i = 26 := by decide
  rcases hc i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> norm_num [opticalMap, curvatureRay] <;> ring

/-- Exact kernel reconstruction using an invertible 19-row minor with
the first curvature coordinate appended. Coefficients are the checked
rational inverse of that square system. No native_decide is used. -/
theorem optical_kernel_reconstruct (x : Fin 20 → ℝ)
    (h : ∀ i : Fin 27, opticalMap x i = 0) :
    ∀ i : Fin 20, x i = curvatureRay (x 0) i := by
  have h6 : (625 : ℝ) * x 0 + (1250 : ℝ) * x 3 + (625 : ℝ) * x 14 = 0 := h 6
  have h13 : (625 : ℝ) * x 1 + (625 : ℝ) * x 5 + (625 : ℝ) * x 9 + (625 : ℝ) * x 18 = 0 := h 13
  have h7 : (625 : ℝ) * x 2 + (-1250 : ℝ) * x 5 + (625 : ℝ) * x 9 + (-625 : ℝ) * x 16 = 0 := h 7
  have h9 : (625 : ℝ) * x 0 + (-1250 : ℝ) * x 3 + (625 : ℝ) * x 14 = 0 := h 9
  have h12 : (625 : ℝ) * x 0 + (1250 : ℝ) * x 4 + (625 : ℝ) * x 17 = 0 := h 12
  have h10 : (625 : ℝ) * x 2 + (1250 : ℝ) * x 5 + (-625 : ℝ) * x 9 + (-625 : ℝ) * x 16 = 0 := h 10
  have h0 : (625 : ℝ) * x 6 + (-1250 : ℝ) * x 8 + (625 : ℝ) * x 14 = 0 := h 0
  have h4 : (-625 : ℝ) * x 5 + (625 : ℝ) * x 7 + (1250 : ℝ) * x 9 + (625 : ℝ) * x 15 = 0 := h 4
  have h3 : (625 : ℝ) * x 6 + (1250 : ℝ) * x 8 + (625 : ℝ) * x 14 = 0 := h 3
  have h1 : (625 : ℝ) * x 5 + (625 : ℝ) * x 7 + (-1250 : ℝ) * x 9 + (625 : ℝ) * x 15 = 0 := h 1
  have h14 : (625 : ℝ) * x 6 + (1250 : ℝ) * x 10 + (625 : ℝ) * x 19 = 0 := h 14
  have h11 : (625 : ℝ) * x 11 + (1250 : ℝ) * x 13 + (625 : ℝ) * x 19 = 0 := h 11
  have h2 : (625 : ℝ) * x 11 + (-1250 : ℝ) * x 12 + (625 : ℝ) * x 17 = 0 := h 2
  have h8 : (625 : ℝ) * x 11 + (-1250 : ℝ) * x 13 + (625 : ℝ) * x 19 = 0 := h 8
  have h15 : (625 : ℝ) * x 0 + (-1250 : ℝ) * x 4 + (625 : ℝ) * x 17 = 0 := h 15
  have h24 : (400 : ℝ) * x 6 + (-600 : ℝ) * x 7 + (-1000 : ℝ) * x 10 + (225 : ℝ) * x 11 + (750 : ℝ) * x 13 + (625 : ℝ) * x 19 = 0 := h 24
  have h21 : (400 : ℝ) * x 0 + (-600 : ℝ) * x 2 + (-1000 : ℝ) * x 4 + (225 : ℝ) * x 11 + (750 : ℝ) * x 12 + (625 : ℝ) * x 17 = 0 := h 21
  have h17 : (625 : ℝ) * x 6 + (-1250 : ℝ) * x 10 + (625 : ℝ) * x 19 = 0 := h 17
  have h18 : (400 : ℝ) * x 0 + (-600 : ℝ) * x 1 + (-1000 : ℝ) * x 3 + (225 : ℝ) * x 6 + (750 : ℝ) * x 8 + (625 : ℝ) * x 14 = 0 := h 18
  intro i
  have hc : ∀ i : Fin 20, i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 ∨ i = 5 ∨ i = 6 ∨ i = 7 ∨ i = 8 ∨ i = 9 ∨ i = 10 ∨ i = 11 ∨ i = 12 ∨ i = 13 ∨ i = 14 ∨ i = 15 ∨ i = 16 ∨ i = 17 ∨ i = 18 ∨ i = 19 := by decide
  rcases hc i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · rfl
  · change x 1 = 0
    linear_combination (-1 / 7500 : ℝ) * h6 + (3 / 2500 : ℝ) * h9 + (-1 / 5000 : ℝ) * h0 + (1 / 1250 : ℝ) * h3 + (-1 / 600 : ℝ) * h18
  · change x 2 = 0
    linear_combination (-1 / 1250 : ℝ) * h6 + (-1 / 1250 : ℝ) * h9 + (1 / 1500 : ℝ) * h12 + (1 / 1250 : ℝ) * h0 + (1 / 1250 : ℝ) * h3 + (-1 / 1250 : ℝ) * h14 + (1 / 1250 : ℝ) * h11 + (-1 / 1000 : ℝ) * h2 + (1 / 1250 : ℝ) * h8 + (1 / 500 : ℝ) * h15 + (-1 / 600 : ℝ) * h21 + (-1 / 1250 : ℝ) * h17
  · change x 3 = 0
    linear_combination (1 / 2500 : ℝ) * h6 + (-1 / 2500 : ℝ) * h9
  · change x 4 = 0
    linear_combination (1 / 2500 : ℝ) * h12 + (-1 / 2500 : ℝ) * h15
  · change x 5 = 0
    linear_combination (-1 / 1875 : ℝ) * h7 + (1 / 1875 : ℝ) * h10 + (1 / 3750 : ℝ) * h4 + (-1 / 3750 : ℝ) * h1
  · change x 6 = x 0
    linear_combination (-1 / 1250 : ℝ) * h6 + (-1 / 1250 : ℝ) * h9 + (1 / 1250 : ℝ) * h0 + (1 / 1250 : ℝ) * h3
  · change x 7 = 0
    linear_combination (-1 / 7500 : ℝ) * h14 + (1 / 1250 : ℝ) * h11 + (-1 / 5000 : ℝ) * h8 + (-1 / 600 : ℝ) * h24 + (3 / 2500 : ℝ) * h17
  · change x 8 = 0
    linear_combination (-1 / 2500 : ℝ) * h0 + (1 / 2500 : ℝ) * h3
  · change x 9 = 0
    linear_combination (-1 / 3750 : ℝ) * h7 + (1 / 3750 : ℝ) * h10 + (1 / 1875 : ℝ) * h4 + (-1 / 1875 : ℝ) * h1
  · change x 10 = 0
    linear_combination (1 / 2500 : ℝ) * h14 + (-1 / 2500 : ℝ) * h17
  · change x 11 = x 0
    linear_combination (-1 / 1250 : ℝ) * h6 + (-1 / 1250 : ℝ) * h9 + (1 / 1250 : ℝ) * h0 + (1 / 1250 : ℝ) * h3 + (-1 / 1250 : ℝ) * h14 + (1 / 1250 : ℝ) * h11 + (1 / 1250 : ℝ) * h8 + (-1 / 1250 : ℝ) * h17
  · change x 12 = 0
    linear_combination (-1 / 2500 : ℝ) * h6 + (-1 / 2500 : ℝ) * h9 + (1 / 2500 : ℝ) * h12 + (1 / 2500 : ℝ) * h0 + (1 / 2500 : ℝ) * h3 + (-1 / 2500 : ℝ) * h14 + (1 / 2500 : ℝ) * h11 + (-1 / 1250 : ℝ) * h2 + (1 / 2500 : ℝ) * h8 + (1 / 2500 : ℝ) * h15 + (-1 / 2500 : ℝ) * h17
  · change x 13 = 0
    linear_combination (1 / 2500 : ℝ) * h11 + (-1 / 2500 : ℝ) * h8
  · change x 14 = -(x 0)
    linear_combination (1 / 1250 : ℝ) * h6 + (1 / 1250 : ℝ) * h9
  · change x 15 = 0
    linear_combination (1 / 1250 : ℝ) * h4 + (1 / 1250 : ℝ) * h1 + (1 / 7500 : ℝ) * h14 + (-1 / 1250 : ℝ) * h11 + (1 / 5000 : ℝ) * h8 + (1 / 600 : ℝ) * h24 + (-3 / 2500 : ℝ) * h17
  · change x 16 = 0
    linear_combination (-1 / 1250 : ℝ) * h6 + (-1 / 1250 : ℝ) * h7 + (-1 / 1250 : ℝ) * h9 + (1 / 1500 : ℝ) * h12 + (-1 / 1250 : ℝ) * h10 + (1 / 1250 : ℝ) * h0 + (1 / 1250 : ℝ) * h3 + (-1 / 1250 : ℝ) * h14 + (1 / 1250 : ℝ) * h11 + (-1 / 1000 : ℝ) * h2 + (1 / 1250 : ℝ) * h8 + (1 / 500 : ℝ) * h15 + (-1 / 600 : ℝ) * h21 + (-1 / 1250 : ℝ) * h17
  · change x 17 = -(x 0)
    linear_combination (1 / 1250 : ℝ) * h12 + (1 / 1250 : ℝ) * h15
  · change x 18 = 0
    linear_combination (1 / 7500 : ℝ) * h6 + (1 / 625 : ℝ) * h13 + (1 / 1250 : ℝ) * h7 + (-3 / 2500 : ℝ) * h9 + (-1 / 1250 : ℝ) * h10 + (1 / 5000 : ℝ) * h0 + (-1 / 1250 : ℝ) * h4 + (-1 / 1250 : ℝ) * h3 + (1 / 1250 : ℝ) * h1 + (1 / 600 : ℝ) * h18
  · change x 19 = -(x 0)
    linear_combination (1 / 1250 : ℝ) * h6 + (1 / 1250 : ℝ) * h9 + (-1 / 1250 : ℝ) * h0 + (-1 / 1250 : ℝ) * h3 + (1 / 1250 : ℝ) * h14 + (1 / 1250 : ℝ) * h17

/-- The full optical kernel is exactly the constant-curvature ray. -/
theorem optical_kernel_iff (x : Fin 20 → ℝ) :
    (∀ i : Fin 27, opticalMap x i = 0) ↔
    x = curvatureRay (x 0) := by
  constructor
  · intro h
    exact funext (optical_kernel_reconstruct x h)
  · intro h i
    calc
      opticalMap x i = opticalMap (curvatureRay (x 0)) i :=
        congrArg (fun y => opticalMap y i) h
      _ = 0 := optical_constant_curvature_invisible (x 0) i

/-- Uniformly scaled screen measurements are linear under subtraction. -/
theorem optical_map_sub (x y : Fin 20 → ℝ) :
    ∀ i : Fin 27, opticalMap (fun j => x j - y j) i =
      opticalMap x i - opticalMap y i := by
  intro i
  have hc : ∀ i : Fin 27, i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 ∨ i = 5 ∨ i = 6 ∨ i = 7 ∨ i = 8 ∨ i = 9 ∨ i = 10 ∨ i = 11 ∨ i = 12 ∨ i = 13 ∨ i = 14 ∨ i = 15 ∨ i = 16 ∨ i = 17 ∨ i = 18 ∨ i = 19 ∨ i = 20 ∨ i = 21 ∨ i = 22 ∨ i = 23 ∨ i = 24 ∨ i = 25 ∨ i = 26 := by decide
  rcases hc i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> norm_num [opticalMap] <;> ring

/-- All twenty curvature coordinates are uniquely determined by the
27 screen components together with one scalar curvature coordinate. -/
theorem optical_reconstruction_unique (x y : Fin 20 → ℝ)
    (h : opticalMap x = opticalMap y) (h0 : x 0 = y 0) : x = y := by
  have hz : ∀ i : Fin 27, opticalMap (fun j => x j - y j) i = 0 := by
    intro i
    rw [optical_map_sub, congrFun h i, sub_self]
  have hk := optical_kernel_reconstruct (fun j => x j - y j) hz
  funext i
  have hi := hk i
  have h00 : x 0 - y 0 = 0 := sub_eq_zero.mpr h0
  change x i - y i = curvatureRay (x 0 - y 0) i at hi
  rw [h00] at hi
  have hc : ∀ j : Fin 20, j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 ∨ j = 4 ∨ j = 5 ∨ j = 6 ∨ j = 7 ∨ j = 8 ∨ j = 9 ∨ j = 10 ∨ j = 11 ∨ j = 12 ∨ j = 13 ∨ j = 14 ∨ j = 15 ∨ j = 16 ∨ j = 17 ∨ j = 18 ∨ j = 19 := by decide
  have hc0 : curvatureRay 0 i = 0 := by
    rcases hc i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> norm_num [curvatureRay]
  rw [hc0] at hi
  exact sub_eq_zero.mp hi

end
end BQG.V17
