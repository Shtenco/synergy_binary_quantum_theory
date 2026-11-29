# Findings 035 — finite-time collapse of the source metric to its hard lower clip

Date: 2026-11-30  
External source: \`homoastricus/emergent_graph_theory@cef073201bb087d02f292243a9fe8400dc6d6e57\`  
File: \`draft/tsco.py\`

## Main result

The metric evolution in the public simulator has a source-independent finite-time collapse theorem. For the stated defaults and the source's initialized metric interval, every metric coordinate becomes exactly \(0.5\) after at most 232 outer updates, regardless of the TSCO field trajectory. In the seeded \(N=120\) audit run, the entire metric vector reached \(0.5\) already at update 172.

This is not an emergent nontrivial stationary metric. It is absorption at the hard-coded lower clipping boundary.

## 1. Exact source update

The source uses

\[
L=D-A,\qquad M=(I+cL)^{-1},\qquad c=\Delta t\,\alpha_s,
\]

and

\[
g^+=\Pi_{[0.5,2]}
M\left[g-\Delta t\left(
\lambda\psi^{\odot2}+\beta_s g+\gamma_s g^{\odot3}
\right)\right].
\]

Defaults:

\[
\Delta t=0.005,\quad \alpha_s=0.2,\quad
\beta_s=0.8,\quad \gamma_s=0.1,\quad\lambda=0.05.
\]

The initial metric is explicitly clipped into \([0.7,1.3]\).

For an undirected graph, \(L\) is a symmetric graph Laplacian. Since \(I+cL\) is a nonsingular M-matrix, its inverse is entrywise nonnegative. Also

\[
M\mathbf1=\mathbf1.
\]

Therefore \(M\) is row-stochastic and

\[
\max_i(Mz)_i\le\max_i z_i.
\]

No regularity or vertex-transitivity assumption is needed.

## 2. Uniform maximum-norm decay

For every source state, \(g_i\ge0.5\) after clipping and \(\psi_i^2\ge0\). Hence

\[
\begin{aligned}
y_i
&=g_i-\Delta t(\lambda\psi_i^2+\beta_sg_i+\gamma_sg_i^3)\\
&\le g_i[1-\Delta t(\beta_s+\gamma_s g_i^2)]\\
&\le qg_i,
\end{aligned}
\]

where

\[
q=1-\Delta t(\beta_s+\gamma_s\,0.5^2)
=1-0.005(0.8+0.025)
=\boxed{0.995875}.
\]

Using positivity and row-stochasticity of \(M\),

\[
\max_i(My)_i\le q\|g\|_\infty.
\]

After clipping,

\[
\boxed{\|g_{t+1}\|_\infty
\le\max(0.5,q\|g_t\|_\infty).}
\]

Since the source initialization ensures \(\|g_0\|_\infty\le1.3\),

\[
1.3q^{231}=0.5003329703>0.5,
\]
\[
1.3q^{232}=0.4982690968<0.5.
\]

Thus after at most 232 updates, every raw metric coordinate is below \(0.5\), and projection sets the entire vector exactly to

\[
\boxed{g_{232}=0.5\,\mathbf1.}
\]

The same argument from the wider post-clipping box \([0.5,2]^N\) gives absorption in at most 336 updates.

## 3. The lower-bound state is absorbing

If \(g=0.5\mathbf1\), then

\[
y_i=0.5-\Delta t\left(
\lambda\psi_i^2+0.8(0.5)+0.1(0.5)^3
\right)
\le0.5-0.005(0.4125)
=0.4979375.
\]

Since \(M\) is row-stochastic, every component of \(My\) is at most \(0.4979375\). The final clipping therefore returns \(0.5\mathbf1\) again. This holds for every \(\psi\), not merely for a particular trajectory.

Thus the metric floor is an absorbing state of the exact source update.

## 4. Numerical reproduction

For the seeded \(N=120\), Watts–Strogatz \(K=6,p=0.05\) run:

- all 120 metric coordinates reached exactly \(0.5\) at update 172;
- at update 150 the metric range was approximately \([0.5079706,0.5499669]\);
- at update 200 and thereafter the metric was exactly constant at \(0.5\);
- the theorem's graph-independent upper bound is 232 updates.

The numerical result is consistent with, and earlier than, the analytic bound.

## 5. Consequence for the claimed emergent geometry

After at most 232 steps, the metric field no longer carries spatial information:

\[
g_i(t)=0.5\quad\text{for every vertex }i.
\]

The diffusion resolvent does not prevent this collapse. It only averages the strictly dissipative right-hand side. The source contains no compensating positive metric source, constraint, conserved mean, or potential minimum in the interior of \([0.5,2]\).

Therefore the long-time metric is selected by the lower clipping constant, not by a derived geometric equilibrium. Any interpretation of this simulator as producing a persistent nonuniform emergent metric is contradicted by its own update rule.

This finding does not invalidate the separate TSCO field recurrence; it identifies a decisive degeneracy in the metric subsystem.

## 6. Regression

\`test_tsco_metric_floor_absorption.py\` verifies:
- positivity and row-stochasticity of \((I+cL)^{-1}\) on connected undirected cycle graphs;
- the maximum-norm decay inequality;
- the exact 232-update bound from the source initialization interval;
- the 336-update bound from the wider \([0.5,2]\) interval;
- absorption and invariance of \(g=0.5\mathbf1\) under arbitrary test fields.

The proof itself is graph-independent within the stated undirected-graph assumptions.
