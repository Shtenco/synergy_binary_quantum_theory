# Structural Jacobian decomposition and dominant relaxation mode

Date: 2026-11-30

## 1. Purpose

The previous note established a floating-point Lyapunov witness for the strongly nonuniform (n=16) fixed point. This follow-up identifies the structure of the full Jacobian and explains which subsystem controls its slowest local mode.

The result is still numerical at the selected fixed point. The block structure and the uniform-mode eigenvalue of the frozen metric resolvent are exact algebraic facts.

## 2. Exact block structure

Use coordinates
[
y=(psi,I,g,z),qquad z_i=log(ell_i/ell_n).
]
The complete Jacobian has the block form
[
J=
egin{pmatrix}
A_psi&A_I&A_g&A_z\
B_psi&rI&0&B_z\
C_psi&0&R&C_z\
D_psi&0&0&0
end{pmatrix}.
]

The zero blocks are structural, not numerical approximations:

- (I^+) depends on (psi,I,ell), but not on (g).
- (g^+) depends on (psi,g,ell), but not on (I).
- (ell^+=M(psi)) depends only on (psi).
- The next log-length vector has no direct dependence on (I,g,z).

The lower-left block (D_psi) is the exact KKT derivative derived in the preceding note, followed by the log-ratio coordinate transformation.

This sparsity provides an independent implementation invariant. A Jacobian routine that produces nonzero values in any of these structural zero blocks is incorrect.

## 3. The metric resolvent has an exact uniform mode

For every metric cycle,
[
Lmathbf 1=0.
]
Consequently,
[
Rmathbf1
=[I+eta(alpha L+mI)]^{-1}mathbf1
=rac{1}{1+eta m}mathbf1.
]
With (eta=0.1), (m=1.2):
[
oxed{ho_{m uniform}=rac1{1.12}=rac{25}{28}
approx0.8928571428571429.}
]

This is the uniform metric-field relaxation eigenvalue of the frozen-(ell) metric resolvent. It is not, by itself, an eigenvalue theorem for the complete coupled Jacobian, because perturbations in (g) feed into (psi^+) through the coefficient (c), and (psi) feeds back into (g^+) through (h(psi)).

## 4. Dominant eigenmode of the complete Jacobian

The complete analytic Jacobian at the strongly nonuniform fixed point has dominant eigenvalue
[
lambda_{max}approx0.8928571456766934.
]
Its difference from the frozen uniform relaxation value is
[
lambda_{max}-25/28approx2.81955\times10^{-9}.
]

Normalize the corresponding eigenvector to Euclidean norm one and split it into the four state blocks. The measured component norms are:

| Component | Norm fraction |
|---|---:|
| Field (psi) | 0.00850494 |
| Memory (I) | 0.00446726 |
| Metric response (g) | 0.99938476 |
| Log metric (z) | 0.03373145 |

Within the metric-response component, the normalized projection onto the constant vector is approximately
[
0.99999999935.
]

Thus the slowest local mode is almost entirely a spatially uniform perturbation of the positive metric-response field. The nonuniform geometry and the field/memory variables contribute only weakly to this particular eigenvector.

The other leading eigenvalue moduli are approximately
[
0.8035961,quad0.8019136,quad0.8002933,quad0.8002057.
]
They are separated from the dominant relaxation mode by a visible spectral gap.

## 5. Interpretation

The numerical stability margin is not primarily controlled by the strong geometric contrast. It is controlled by the slow restoring rate of the spatially uniform (g)-mode:
[
1-rac{25}{28}=rac3{28}approx0.1071428571.
]

The field-to-(g) and (g)-to-field feedback shifts this mode by only about (2.82\times10^{-9}) in the tested state. This explains why a metric contrast near 27.93 can coexist with a full Jacobian spectral radius close to, but slightly above, (25/28).

This is a local modal explanation, not a global theorem. It does not show that the feedback shift is always small, that all forcings are stable, or that the same spectral separation persists as (n), (q_0), or (chi) vary.

## 6. New executable diagnostic

`jacobian_mode_decomposition.py` computes the dominant eigenvalue, the component fractions of its eigenvector, and its alignment with the constant metric-field mode.

A useful follow-up is to continue this eigenpair as a function of coupling (chi/q_0), recording where the dominant mode ceases to be the uniform (g)-relaxation mode or crosses the unit circle. Such a parameter continuation would map the boundary of the locally stable strong-coupling regime, but would remain numerical until accompanied by interval bounds.
