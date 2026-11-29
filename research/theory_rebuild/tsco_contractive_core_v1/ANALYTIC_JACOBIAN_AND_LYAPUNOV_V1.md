# Analytic Jacobian and local Lyapunov diagnostic for strong metric coupling

Date: 2026-11-30

## 1. Scope and status

This note derives the exact Fréchet derivative of the existing finite-cycle coupled map at an interior state, evaluates it at the previously observed strongly nonuniform fixed point, and constructs a floating-point discrete Lyapunov witness.

The derivative formulas are exact. The reported fixed point, matrix entries, eigenvalues, and Lyapunov solve are floating-point computations. This is **not yet a computer-assisted proof**: interval enclosures for the fixed point, Jacobian, and Lyapunov inequality remain outstanding.

The model and parameters are unchanged:
[
n=16,quad q_0=0.01,quad chi=10,quad 	heta=0.05,
quad u_i=4sin(2pi i/16).
]
All field-core parameters are those in `coupled_metric_core.py`.

## 2. Exact derivative of the variational metric optimizer

Let
[
D_ipsi=psi_{i+1}-psi_i,qquad
q_i(psi)=q_0+chi(D_ipsi)^2,
]
and let (ell=M(psi)) be the unique minimizer of the separable metric functional with (sum_iell_i=1). Its KKT equations are
[
Lambda=rac{q_i}{2ell_i^2}+rac{	heta}{ell_i},
qquad sum_iell_i=1.
]

For a perturbation (v=deltapsi), define
[
delta q_i=2chi(D_ipsi)(D_iv),qquad
b_i=rac{delta q_i}{2ell_i^2},qquad
A_i=rac{q_i}{ell_i^3}+rac{	heta}{ell_i^2}>0.
]
Differentiating each KKT equation gives
[
deltaLambda=b_i-A_ideltaell_i,
qquad
deltaell_i=rac{b_i-deltaLambda}{A_i}.
]
The differentiated normalization (sum_ideltaell_i=0) fixes the common multiplier:
[
oxed{
deltaLambda=
rac{sum_i b_i/A_i}{sum_i1/A_i}.
}
]
Consequently the exact optimizer derivative is
[
oxed{
[DM(psi)v]_i=
rac{1}{A_i}left(
b_i-rac{sum_jb_j/A_j}{sum_j1/A_j}
ight).
}
]
It maps into the simplex tangent space because its components sum to zero. No numerical differentiation of the optimizer is required.

This formula also makes clear why the common Lagrange multiplier cannot be omitted: it is the rank-one correction that enforces the fixed-total-length constraint.

## 3. Exact derivative of the metric-cycle resolvents

Let
[

u_i=rac{ell_{i-1}+ell_i}{2},quad
B(ell)=sum_irac{b_ib_i^	op}{ell_i},quad
L(ell)=M_
u^{-1}B(ell),
]
where (b_i=e_i-e_{i+1}) and (M_
u=operatorname{diag}(
u)).

For a tangent perturbation (deltaell), define
[
delta
u_i=rac{deltaell_{i-1}+deltaell_i}{2},
qquad
delta B=-sum_irac{deltaell_i}{ell_i^2}b_ib_i^	op.
]
Then
[
oxed{
delta L=M_
u^{-1}delta B
-M_
u^{-1}operatorname{diag}(delta
u)L.
}
]
For
[
P=(I+sigma L)^{-1},qquad
R=[I+eta(alpha L+mI)]^{-1},
]
the inverse-operator identity gives
[
oxed{delta P=-P(sigmadelta L)P,qquad
delta R=-R(etaalphadelta L)R.}
]

The formula is valid in nodal coordinates even though (L) is self-adjoint in the weighted vertex-mass inner product rather than the ordinary Euclidean inner product.

## 4. Full one-step derivative

Write the field, memory, and metric-response updates as
[
psi^+=	anh(aPpsi+bI+c(g-1)+u),
]
[
I^+=rI+(1-r)(Ppsi+delta	anhpsi),
]
[
g^+=Rg+eta mR h(psi),qquad
h(psi)=1+rac{lambdakappa}{m}psi^{odot2}.
]
For an arbitrary state perturbation ((v_psi,v_I,v_g,deltaell)), the exact directional derivatives are
[
deltapsi^+=operatorname{diag}(operatorname{sech}^2 s)
left[a(Pv_psi+delta P,psi)+bv_I+cv_gight],
]
[
delta I^+=rv_I+(1-r)
left[P v_psi+delta P,psi+
deltaoperatorname{diag}(operatorname{sech}^2psi)v_psiight],
]
[
delta g^+=delta R,g+Rv_g+
eta mleft[delta R,h+Rrac{2lambdakappa}{m}
(psiodot v_psi)ight].
]
The length output depends only on (psi):
[
deltaell^+=DM(psi)v_psi.
]

The implementation uses simplex log-ratio coordinates
[
z_i=log(ell_i/ell_n),quad i<n.
]
Their input differential is
[
deltaell_i=ell_ileft(delta z_i-sum_jell_jdelta z_jight),
quad delta z_n=0,
]
and their output differential is
[
delta z_i^+=rac{deltaell_i^+}{ell_i^+}
-rac{deltaell_n^+}{ell_n^+}.
]
These expressions define the complete ((4n-1)	imes(4n-1)) Jacobian analytically.

## 5. Numerical evaluation

New implementation:
- `analytic_coupled_jacobian.py`
- `test_analytic_coupled_jacobian.py`

At the same strongly nonuniform stationary state:
[
ell_{max}/ell_{min}approx27.9289738624.
]
The analytic Jacobian gives
[
oxed{ho(J_{m analytic})approx0.89285714567669<1.}
]
Independent centered finite differences of the complete one-step map agree with the analytic Jacobian:
- maximum absolute entrywise discrepancy: approximately (1.89\times10^{-8});
- relative Frobenius discrepancy: approximately (1.67\times10^{-9}).

This is a strong implementation cross-check: the derivative includes the field resolvents, metric resolvent, simplex-coordinate transformation, and optimizer's common KKT multiplier.

## 6. Floating-point discrete Lyapunov witness

For the computed analytic Jacobian, solve
[
J^	op HJ-H=-I
]
using a standard discrete Lyapunov solver and symmetrize the result. The numerical diagnostics are:
[
lambda_{min}(H)approx1.0000000000000004,
]
[
lambda_{max}(H)approx285.5870274115,
qquad operatorname{cond}_2(H)approx285.5870274115,
]
[
|J^	op HJ-H+I|_2approx1.71\times10^{-12}.
]

Thus the floating-point matrix (H) is comfortably positive definite and the computed residual is very small. If these inequalities were established for exact enclosures of (J) and (H), they would imply strict local contraction in the (H)-norm and hence local asymptotic stability of the fixed point.

They are not yet such enclosures. The current result must therefore be stated as a **floating-point Lyapunov witness**, not a rigorous certificate.

## 7. What is now proved and what remains open

Established analytically:
1. The exact Fréchet derivative of the (	au=0) metric optimizer, including the normalization multiplier.
2. The exact derivative of the weighted cycle Laplacian with respect to edge lengths.
3. The exact inverse-resolvent derivative formulas for (P) and (R).
4. The full analytic Jacobian formula in the (4n-1) state coordinates.

Established numerically for the stated instance:
1. A stationary state with edge-length contrast about 27.93.
2. Analytic Jacobian spectral radius about 0.89285715.
3. Agreement with complete-map finite differences to relative Frobenius error about (1.67\times10^{-9}).
4. A well-conditioned positive-definite floating-point Lyapunov matrix with residual about (1.71\times10^{-12}).

Not yet established:
1. A rigorous enclosure of the fixed point.
2. Interval bounds on the analytic Jacobian over that enclosure.
3. An interval-verified positive-definite (H) and strict Lyapunov inequality.
4. Any global uniqueness or global convergence result for this strong-coupling parameter regime.

## 8. Next proof gate

The next task is a computer-assisted local stability proof:

1. Enclose the fixed point with interval Newton or a Krawczyk operator in log-ratio coordinates.
2. Enclose the analytic Jacobian over that box using outward-rounded interval arithmetic.
3. Freeze a rational or interval-enclosed approximation to (H).
4. Verify (lambda_{min}(H)>0) and (J^	op HJ-Hprec0) for every Jacobian in the enclosure, using a norm perturbation bound or interval Cholesky/LDL factorization.

Only after these steps may the strong-coupling result be promoted from numerical local stability evidence to a rigorous local stability theorem. No physical or emergent-spacetime interpretation follows from this finite-cycle result alone.
