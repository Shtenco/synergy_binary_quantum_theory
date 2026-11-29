# Coupled field–geometry map: finite-cycle small-gain theorem

Date: 2026-11-30

## 1. Purpose and scope

The contractive field theorem applies when the graph metric is fixed. The variational metric theorem selects a unique metric when the field is fixed. Neither result alone proves that their feedback composition is stable.

This note supplies a finite-dimensional sufficient condition for a genuinely coupled fixed point. The condition is explicit but conservative. It also identifies why a direct global estimate is currently too weak for a useful coupling strength.

The graph topology remains a fixed cycle of n>=3 vertices. No continuum or physical interpretation is claimed.

## 2. Metric class and operators

Fix delta>0 with n delta<1 and use
```math
Delta_n^delta={ell in R^n: sum_i ell_i=1, ell_i>=delta}.
```
For ell in this set, define
```math
nu_i=(ell_{i-1}+ell_i)/2,  c_i=1/ell_i,
(L_ell f)_i=1/nu_i [
 (f_i-f_{i-1})/ell_{i-1}+(f_i-f_{i+1})/ell_i].
```
Then nu_i>=delta, L_ell is a reversible weighted graph Laplacian, and
```math
P_ell=(I+sigma L_ell)^(-1),
R_ell=[I+eta(alpha L_ell+mI)]^(-1).
```
Both are positive. P_ell is row-stochastic; R_ell has row sum 1/(1+eta m).

Use the finite TSCO field map from the contractive-core note, with the same state domain and parameters. Denote it by T_ell(X). Its contraction factor in the weighted state norm is q<0.893, uniformly in ell, because the comparison proof uses only the Markov/resolvent bounds and not a particular graph metric.

## 3. Metric minimizer with tunable feedback

Introduce a coupling parameter chi>=0 and replace the edge load by
```math
q_i(psi)=q_0+chi(psi_{i+1}-psi_i)^2.
```
Let M_delta(psi) be the unique minimizer of the same strictly convex metric functional over Delta_n^delta:
```math
G(ell;psi)=sum_i q_i(psi)/(2ell_i)
 -theta sum_i log(n ell_i)
 +(tau/2)sum_i(ell_i-ell_{i-1})^2.
```
The feasible set is compact and convex, and the Hessian is bounded below by theta I. Thus the constrained minimizer exists and is unique. Its variational inequality is sufficient for the sensitivity argument below, including when some floor constraints are active.

The coupled one-step map is
```math
F(X,ell)=(T_ell(X), M_delta(psi)).
```

## 4. Lemma: metric-to-Laplacian perturbation

For ell,k in Delta_n^delta, set d=||ell-k||_infinity. Since
```math
|nu_i(ell)-nu_i(k)|<=d,
```
and all edge lengths and vertex masses are at least delta, each conductance coefficient
`b_i(ell)=1/(nu_i ell_i)` satisfies
```math
|b_i(ell)-b_i(k)|<=2 delta^(-3) d.
```
Each row of L has one diagonal entry equal to the sum of two such coefficients and two off-diagonal entries. Therefore
```math
||L_ell-L_k||_(infinity->infinity)
 <= 8 delta^(-3)||ell-k||_infinity.
```

By the resolvent identity and positivity,
```math
||P_ell-P_k||_infinity
 <= 8 sigma delta^(-3)||ell-k||_infinity,
```
and
```math
||R_ell-R_k||_infinity
 <= [8 eta alpha/(1+eta m)^2] delta^(-3)
       ||ell-k||_infinity.
```

## 5. Lemma: field-map sensitivity to the metric

For two metrics ell,k and the same state X in the invariant box, tanh is 1-Lipschitz, ||psi||_infinity<=1, ||g||_infinity<=1.2, and
`h(psi)=1+(lambda kappa/m)psi^2` obeys
`||h(psi)||_infinity<=h_max=1+lambda kappa/m`.

Define
```math
C_P=8 sigma delta^(-3),
C_R=8 eta alpha delta^(-3)/(1+eta m)^2,
```
and
```math
C_T=max{
 a C_P,
 (1-r)C_P/2.3661,
 C_R[1.2+eta m h_max]/28.7339
}.
```
Then
```math
||T_ell(X)-T_k(X)||_w
 <= C_T ||ell-k||_infinity.
```

For two different states and two different metrics, combine this estimate with the fixed-metric contraction:
```math
||T_ell(X)-T_k(Y)||_w
 <= q||X-Y||_w+C_T||ell-k||_infinity.
```

## 6. Lemma: field-to-metric sensitivity

For psi,phi in [-1,1]^n,
```math
||q(psi)-q(phi)||_2<=8 chi ||psi-phi||_2.
```
On Delta_n^delta, the length-gradient difference is bounded by
```math
||grad_ell G(ell;psi)-grad_ell G(ell;phi)||_2
 <=4 chi delta^(-2)||psi-phi||_2.
```
The objective is theta-strongly convex. Applying the two constrained variational inequalities gives
```math
||M_delta(psi)-M_delta(phi)||_2
 <=4 chi/(theta delta^2)||psi-phi||_2.
```
Since ||z||_infinity<=||z||_2<=sqrt(n)||z||_infinity,
```math
||M_delta(psi)-M_delta(phi)||_infinity
 <= C_M||psi-phi||_infinity,
C_M=4 chi sqrt(n)/(theta delta^2).
```

## 7. Theorem: coupled contraction under a small-gain condition

**Theorem.** Suppose the finite TSCO field map has fixed-metric contraction factor q<1 on its invariant state domain. Suppose all metric states lie in Delta_n^delta, and use the variational metric update M_delta above. If
```math
boxed(C_T C_M < 1-q),
```
then the joint map F has a unique fixed point in the product domain and every iteration converges to it geometrically.

**Proof.** For two product states define
`x=||X-Y||_w` and `e=||ell-k||_infinity`. The two sensitivity estimates give
```math
x_new<=q x+C_T e,
e_new<=C_M x.
```
Choose beta>0 and define the equivalent product norm
```math
||(X,ell)||_beta=max(||X||_w,beta||ell||_infinity).
```
Its one-step Lipschitz factor is at most
```math
Q_beta=max(q+C_T/beta,beta C_M).
```
The condition `C_T C_M<1-q` is exactly what guarantees a nonempty interval
```math
C_T/(1-q)<beta<1/C_M.
```
For any beta in this interval, Q_beta<1. Banach's fixed-point theorem gives existence, uniqueness, and global geometric convergence. `QED`

## 8. Numerical scale of the crude sufficient condition

Use the current core parameters
`sigma=.3, eta=.1, alpha=.2, m=1.2, a=.2, r=.8`,
`lambda=.2, kappa=.1`, and the current state weights 2.3661 and 28.7339.

For n=16, delta=.01, theta=.05 and chi=1, the above conservative estimates give approximately
```text
C_T = 4.80e5
C_M = 3.20e6
C_T*C_M = 1.536e12
1-q > 0.107
```
Thus this particular sufficient condition would require chi below approximately 6.97e-14. This is not evidence that stronger coupling is unstable. It shows that the present worst-case infinity-norm perturbation estimate is far too coarse to certify a useful coupling.

The delta^(-3) factor comes from bounding every local coefficient independently and discarding the structure of the reversible Dirichlet form. The next mathematical improvement should use relative edge perturbations and energy/resolvent norms adapted to the varying vertex measure, rather than treating L_ell as an arbitrary matrix in the unweighted infinity norm.

## 9. Consequences and unresolved gates

What is now proved conditionally:
1. The finite field subsystem is contractive for every fixed admissible metric.
2. The metric optimizer is unique for every fixed field.
3. The full coupled field–metric iteration is contractive whenever the explicit small-gain inequality holds.

What is not yet proved:
- that the condition holds for a practically meaningful chi with current estimates;
- an n-uniform positive lower bound on selected edge lengths;
- a useful continuum limit of the coupled optimizer and field;
- topology selection or any relativistic/quantum physical law.

The immediate next target is a sharper relative-form perturbation estimate. It must preserve the cycle's reversible structure and avoid constants growing like delta^(-3).
