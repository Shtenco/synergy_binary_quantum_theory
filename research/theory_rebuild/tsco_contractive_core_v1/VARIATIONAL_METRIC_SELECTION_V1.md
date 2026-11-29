# Internal metric selection on a fixed cycle — variational closure v1

Date: 2026-11-30

## 1. Scope and epistemic status

This note introduces a **candidate variational closure**, not a consequence already derived from the contractive TSCO field equations. Its purpose is narrower and testable: for a fixed cycle graph and a given bounded field, select positive edge lengths by a strictly convex optimization problem.

The cycle topology is fixed. No vertex embedding, ambient space, Lorentzian signature, causal order, or topology change is inferred. The field variables `psi, I, g` remain distinct from the geometric variables `ell, nu, c`.

The construction is motivated by the metric-graph Dirichlet energy and by established shape-optimization work on metric graphs. Those works justify variational study of graph lengths, but they do not derive the particular regularized functional below.

## 2. Variables and admissible metric space

Let the vertices be cyclically indexed by i=0,...,n-1, n>=3. Let
`ell_i > 0` be the length of edge (i,i+1), with fixed total circumference one:

```math
Delta_n = { ell in (0,infinity)^n : sum_i ell_i = 1 }.
```

The associated dual vertex masses and conductances are
```math
nu_i(ell) = (ell_{i-1}+ell_i)/2,   c_i(ell)=1/ell_i.
```
Thus `sum_i nu_i=1`. The corresponding reversible weighted cycle Laplacian is
```math
(L_ell f)_i = 1/nu_i [
  (f_i-f_{i-1})/ell_{i-1} + (f_i-f_{i+1})/ell_i
].
```
It satisfies `L_ell 1=0` and
```math
<f,L_ell f>_nu = sum_i (f_{i+1}-f_i)^2/ell_i >= 0.
```
This fixes the normalization convention for this note.

## 3. Candidate metric-selection functional

For a field `psi in [-1,1]^n`, define edge differences
```math
(D psi)_i = psi_{i+1}-psi_i,
```
with cyclic indexing, and positive edge loads
```math
q_i(psi) = q_0 + chi (D psi)_i^2,   q_0>0, chi>=0.
```

For parameters `theta>0` and `tau>=0`, define
```math
G_n(ell;psi) =
  sum_i q_i(psi)/(2 ell_i)
  - theta sum_i log(n ell_i)
  + (tau/2) sum_i (ell_i-ell_{i-1})^2,
  ell in Delta_n.
```

Interpretation:
- `q_i/(2 ell_i)` is a regularized edge Dirichlet load. Large field differences favor allocating more length to that edge under the fixed-total-length constraint.
- `-theta log(n ell_i)` is an interior barrier. It prevents edge collapse and makes the selection problem strongly convex.
- The cyclic quadratic term penalizes abrupt edge-length variation.
- The normalization `sum ell_i=1` removes the overall scale degree of freedom.

The parameter chi controls field-to-metric feedback; the implementation defaults to chi=1. The parameters and the functional are modeling choices. In particular, the barrier and smoothing term are not derived from the original TSCO equations. Any physical interpretation requires independent justification and calibration.

## 4. Theorem: unique positive metric for every fixed field

**Theorem 1.** For every n>=3, q_0>0, theta>0, tau>=0 and every `psi in [-1,1]^n`, the minimization problem
```math
ell^*(psi) = argmin_{ell in Delta_n} G_n(ell;psi)
```
has exactly one minimizer, and every component of the minimizer is strictly positive.

**Proof.**

First, `q_i(psi)>=q_0>0`. The closure of the simplex `{ell_i>=0, sum ell_i=1}` is compact. If any component `ell_i -> 0+`, then `-theta log(n ell_i) -> +infinity`; the other terms are bounded below, and the reciprocal term is also nonnegative and diverges. Therefore a minimizing sequence cannot approach the boundary. A minimizer exists in the interior.

For each i,
```math
d^2/d ell_i^2 [q_i/(2 ell_i)-theta log(n ell_i)]
  = q_i/ell_i^3 + theta/ell_i^2 > 0.
```
The smoothing Hessian is `tau D^T D`, positive semidefinite. Hence the full Hessian is positive definite on `R^n`; in particular, `G_n` is strictly convex on the convex simplex. A strictly convex function has at most one minimizer. Existence and uniqueness follow. `QED`

## 5. Strong convexity and local metric sensitivity

Because `0<ell_i<1` on `Delta_n`,
```math
q_i/ell_i^3 + theta/ell_i^2 >= theta.
```
The smoothing Hessian is positive semidefinite, so `G_n(.;psi)` is `theta`-strongly convex in the Euclidean norm.

For sensitivity, restrict attention to a common truncated simplex
```math
Delta_n^delta = {ell : sum_i ell_i=1, ell_i>=delta},
  0<delta<1/n.
```
Suppose the two selected minimizers for fields `psi,phi in [-1,1]^n` both lie in this set. Since `||D||_{2->2}<=2` and `||Dpsi+Dphi||_infinity<=4`,
```math
||q(psi)-q(phi)||_2
 = ||(Dpsi+Dphi) odot D(psi-phi)||_2
 <= 8 ||psi-phi||_2.
```
The difference of the length-gradients at a common `ell in Delta_n^delta` therefore obeys
```math
||grad_ell G(ell;psi)-grad_ell G(ell;phi)||_2
 <= 4 chi delta^{-2} ||psi-phi||_2.
```
The variational inequalities for the two minimizers, combined with `theta`-strong monotonicity, give
```math
||ell^*(psi)-ell^*(phi)||_2
 <= 4 chi/(theta delta^2) ||psi-phi||_2.
```
This is a conditional Lipschitz estimate: it is uniform only while both minimizers stay above the same positive floor `delta`. No n-uniform estimate is claimed.

## 6. Euler–Lagrange/KKT equations

At the unique interior minimizer there is a scalar multiplier `Lambda` such that
```math
-q_i/(2 ell_i^2) - theta/ell_i
 + tau(2 ell_i-ell_{i-1}-ell_{i+1}) + Lambda = 0,
```
for all i, together with `sum_i ell_i=1`.

These equations are necessary and sufficient because the objective is strictly convex. They give a direct numerical certificate: the components of the length-gradient must all agree up to the multiplier.

## 7. Symmetry checks

The objective is invariant under cyclic relabeling and reflection of the cycle, provided the field is transformed by the same graph automorphism. Uniqueness then implies equivariance of the selected metric.

If `psi` is constant, every `q_i=q_0`. The objective is invariant under every cyclic shift. By uniqueness, the minimizer must be shift-invariant, hence
```math
ell_i^* = 1/n.
```
Thus a homogeneous field selects the uniform metric. Nonconstant fields can select nonuniform edge lengths.

## 8. What this does and does not establish

Established mathematically:
1. For each finite cycle and fixed bounded field, the proposed functional has one and only one positive normalized metric.
2. The minimizer satisfies the displayed KKT system.
3. The minimizer respects cycle automorphisms.
4. A quantitative field-to-metric sensitivity bound holds on any common positive-floor region.

Not established:
- that this functional follows from the original TSCO equations or a deeper physical principle;
- that the coupled map `psi -> ell^*(psi) -> T_ell` is contractive;
- that the coupled field–geometry dynamics has a unique fixed point;
- that the floor `delta` can be chosen independently of n;
- compactness or convergence as n tends to infinity;
- topology selection, embedding, dimension, curvature, Lorentzian signature, Einstein equations, or quantum dynamics.

The coupled small-gain condition and its current conservative constants are derived in `COUPLED_FIELD_GEOMETRY_SMALL_GAIN_V1.md`. The field contraction alone is insufficient: the dependence of the field map on `ell` must be bounded explicitly.

## 9. Literature context

- Buttazzo, Ruffini & Velichkov, *Shape optimization problems for metric graphs*, ESAIM: COCV 20 (2014), 1–22. This studies graph-shape optimization under prescribed total length and Dirichlet-energy criteria. It supports the legitimacy of variational metric-graph optimization as a mathematical subject, not the specific functional proposed here: https://doi.org/10.1051/cocv/2013050
- Post, *Approximations of Metric Graphs by Thick Graphs and Their Laplacians*, Symmetry 11 (2019), 369. This concerns operator convergence between thick graph neighborhoods and metric-graph Laplacians, relevant to later continuum-limit questions: https://doi.org/10.3390/sym11030369
- Hun, Moës & Olbermann, *Asymptotic meshes from r-variational adaptation methods for static problems in one dimension* (2025 preprint). It treats mesh positions as optimization variables and uses Gamma-convergence to study optimal mesh limits. This is adjacent methodology, not a theorem for the present functional: https://arxiv.org/abs/2510.26375
