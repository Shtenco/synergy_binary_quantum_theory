# A sharp contrast bound and the stability–heterogeneity trade-off

Date: 2026-11-30

## 1. Purpose

The preceding coupled Banach theorem proves global convergence when
\[
\frac{60\chi}{q_0}<1-q.
\tag{1}
\]
The parameter choice used there has \(q_0=1000\), \(\chi=1\). It is therefore important to quantify what this sufficient condition permits the selected metric to look like.

This note proves that, for the current separable metric functional with \(\tau=0\), the same condition forces every selected edge metric to be very close to uniform. This is a limitation of the present global small-gain certificate and optimizer, not a theorem that stronger coupling is unstable.

## 2. Exact optimizer contrast theorem

Let \(\psi\in[-1,1]^n\), \(q_0>0\), \(\chi\ge0\), and \(\theta>0\). Set
\[
q_i=q_0+\chi(\psi_{i+1}-\psi_i)^2.
\]
Let \(\ell=M(\psi)\) be the unique minimizer of
\[
G(\ell;\psi)=\sum_{i=1}^n\frac{q_i}{2\ell_i}
-\theta\sum_{i=1}^n\log(n\ell_i),
\qquad
\ell_i>0,\quad \sum_i\ell_i=1.
\]
The KKT equations are
\[
\Lambda=\frac{q_i}{2\ell_i^2}+\frac{\theta}{\ell_i}.
\tag{2}
\]

**Theorem 1 (sharp square-root contrast bound).**
For every bounded field,
\[
\boxed{
\frac{\max_i\ell_i}{\min_i\ell_i}
\le
\sqrt{\frac{q_0+4\chi}{q_0}}
=
\sqrt{1+\frac{4\chi}{q_0}}.
}
\tag{3}
\]
The estimate is independent of \(n\) and \(\theta\).

### Proof

Regard the right side of (2) as a function of a positive length:
\[
q(\ell)=2\Lambda\ell^2-2\theta\ell
=2\ell(\Lambda\ell-\theta).
\]
At every optimizer coordinate, \(q_i>0\), so \(\Lambda\ell_i-\theta>0\). On this range \(q(\ell)\) is strictly increasing.

Let \(\ell_+=\max_i\ell_i\), \(\ell_-=\min_i\ell_i\), and \(R=\ell_+/\ell_-\ge1\). Put \(t=\Lambda\ell_-/\theta>1\). Then
\[
\frac{q(\ell_+)}{q(\ell_-)}
=R\frac{Rt-1}{t-1}
\ge R^2,
\]
because \(Rt-1-R(t-1)=R-1\ge0\). Hence
\[
R\le\sqrt{\frac{\max_iq_i}{\min_iq_i}}.
\]
Since \(|\psi_{i+1}-\psi_i|\le2\), we have
\[
q_0\le q_i\le q_0+4\chi.
\]
Combining the two estimates proves (3). \(\square\)

The bound is asymptotically sharp in the barrier-free limit \(\theta\downarrow0\): the optimizer approaches \(\ell_i\propto\sqrt{q_i}\). For every fixed \(\theta>0\), the theorem remains valid.

## 3. Consequence of the global small-gain certificate

The field comparison matrix has the certified maximum row ratio
\[
q_* = 0.892983,
\qquad
1-q_*=0.107017.
\]
Use \(q=q_*\) in the coupled theorem. Its sufficient condition is
\[
\frac{60\chi}{q_0}<0.107017,
\]
or
\[
\frac{\chi}{q_0}<\frac{0.107017}{60}
\approx 0.0017836167.
\tag{4}
\]
Substitution into (3) gives
\[
\boxed{
\frac{\ell_{\max}}{\ell_{\min}}
<
\sqrt{1+\frac{4(0.107017)}{60}}
\approx1.0035609.
}
\tag{5}
\]
Thus the presently proved global contraction regime permits less than about \(0.3561\%\) max-to-min edge-length contrast.

This is stronger than saying the worked example happens to be weakly nonuniform: it is a uniform analytic obstruction for this particular sufficient certificate and this particular optimizer.

## 4. What this does and does not establish

**Established:**
1. The \(\tau=0\) metric optimizer has a dimension-independent contrast bound.
2. The existing global small-gain condition implies a very small upper bound on metric heterogeneity.
3. The current proof architecture cannot certify strongly nonuniform geometry.

**Not established:**
1. Stronger coupling causes divergence or multiple fixed points.
2. The coupled system has no stable strongly nonuniform fixed point.
3. The factor 60 is optimal.
4. The square-root contrast estimate is the only possible estimate for a different variational functional.
5. The selected edge lengths represent a physical spatial metric.

The distinction is essential: a failed sufficient condition is not a necessary-condition obstruction.

## 5. Next mathematical targets

The next development should attack the conservatism at its source rather than merely lower \(q_0\):

1. Replace the global field-to-metric Lipschitz estimate by a state-dependent derivative bound evaluated on the invariant attracting set.
2. Use the fact that the field update contains resolvents \(P_\ell\), and prove a bound on edge differences \(D\psi^*\), not only on \(\|\psi^*\|_\infty\).
3. Analyze the exact Jacobian of the coupled fixed-point equations and seek a block Lyapunov norm that can certify stability even when the crude small-gain product exceeds one.
4. If introducing \(\tau>0\), derive a mesh-uniform Hessian estimate for the smoothed metric optimizer before asserting an \(n\)-independent coupling bound.

Until one of these routes succeeds, the correct conclusion is limited: the present model has a rigorously unique stable coupled state in a weakly heterogeneous regime.
