# Findings 033 — metric resolvent, full 3N comparison system, and the dominant memory mode

Date: 2026-11-30  
External source: \`homoastricus/emergent_graph_theory@cef073201bb087d02f292243a9fe8400dc6d6e57\`  
File: \`draft/tsco.py\`

## 1. The metric solver is an averaging resolvent

The source constructs

\[
L=D-A_{\rm graph},\qquad
M=(I+\Delta t\,\alpha_{\rm space}L)^{-1},
\]

with \(\alpha_{\rm space}=0.2\). For an undirected graph, \(L\) is symmetric positive semidefinite and \(L\mathbf1=0\). The matrix \(I+cL\), \(c>0\), is a nonsingular M-matrix. Its inverse is entrywise nonnegative. Also

\[
M\mathbf1=\mathbf1.
\]

Thus \(M\) is row-stochastic. In particular,

\[
\|M\|_\infty=1,\qquad \|Mv\|_\infty\le\|v\|_\infty.
\]

This establishes a nonexpansive spatial smoothing step for the metric solve, not a strict contraction: constant vectors are preserved exactly. The source fallback solver is not activated for the stated connected undirected graph because \(I+cL\) is positive definite.

## 2. Uniform bounds on the full reachable box

The source clips the field after each TSCO update, so \(\|\psi_t\|_\infty\le1\). The normalized kernel \(P\) is row-stochastic and nonnegative. On \([-1,1]\),

\[
\|F(\psi)\|_\infty\le0.85,\qquad
\|P\psi+F(\psi)\|_\infty\le1.85.
\]

For the exact memory recurrence \(I_{t+1}=rI_t+\Delta t\,rG(\psi_t)\), \(I_0=0\),

\[
\|I_t\|_\infty
\le \Delta t\,r\,1.85\frac{1-r^t}{1-r}
<3.683043601.
\]

Consequently

\[
\|b_t\|_\infty=\|\psi_0+0.3I_t\|_\infty
\le 2.104913081.
\]

The metric projection gives \(g_t\in[0.5,2]^N\) after every successful metric update. Hence the box

\[
\mathcal B=\{(\psi,I,g):\|\psi\|_\infty\le1,\ 
\|I\|_\infty\le3.683044,\ g\in[0.5,2]^N\}
\]

is forward invariant for the exact compressed recurrence, provided the source update completes without exception and uses the normal metric solver.

## 3. Metric derivative bounds

The metric update is

\[
g^+=\Pi_{[0.5,2]}
M\left[g-\Delta t\left(
\lambda\psi^{\odot2}+\beta_sg+\gamma_sg^{\odot3}
\right)\right].
\]

Inside the unclipped region, its direct metric derivative is

\[
M R,\qquad
R=\operatorname{diag}
\left(1-\Delta t[\beta_s+3\gamma_sg_i^2]\right).
\]

For \(\beta_s=0.8,\gamma_s=0.1,\Delta t=0.005\), and \(g_i\in[0.5,2]\),

\[
0.990\le R_{ii}\le0.995625.
\]

The derivative of the metric update with respect to \(\psi\) is \(M S D\cdots\), where

\[
S=-2\Delta t\lambda\operatorname{diag}(\psi),\qquad
\|S\|_\infty\le0.0005.
\]

Projection has derivative 0 on strictly saturated coordinates and 1 on interior coordinates; at the clipping thresholds use a generalized derivative in \([0,1]\). Thus metric clipping cannot increase the local infinity-norm derivative bound.

## 4. Explicit 3-by-3 positive comparison matrix

This section refines the full Jacobian analysis in FINDINGS_032. It bounds the three block sensitivities in the infinity norm, with component order \((\delta\psi,\delta I,\delta g)\).

For the source inner loop, \(q_{\max}=0.90005\), \(m\le15\), and

\[
C=q_{\max}^{15}=0.2060627747781,\quad
B=(1-\lambda\Delta t\,2)^{-1}=1.000500250125,
\]
\[
H=(1-C)B=0.7943343924181.
\]

The derivative of the finite inner iterate with respect to \(g\) is bounded by

\[
\|E_g\|_\infty\le E=0.000719189489.
\]

This uses the exact diagonal derivative
\[
C_g=mq^{m-1}(0.1\lambda\Delta t),\qquad
B_g=\lambda\Delta t B^2,
\]
maximized over \(m=1,\ldots,15\), together with \(\|b_t\|_\infty\le2.104913081\).

On each smooth branch of the source map, \(\|D\tanh\|_\infty\le1\) and \(\|P+\operatorname{diag}F'(\psi)\|_\infty\le1.9\). Combining the TSCO, memory, and metric rows gives the componentwise comparison inequality

\[
\begin{pmatrix}
\|\delta\psi^+\|_\infty\\
\|\delta I^+\|_\infty\\
\|\delta g^+\|_\infty
\end{pmatrix}
\le K_3
\begin{pmatrix}
\|\delta\psi\|_\infty\\
\|\delta I\|_\infty\\
\|\delta g\|_\infty
\end{pmatrix},
\]

where

\[
K_3\approx
\begin{pmatrix}
0.206062775&0.238300318&0.000719189\\
0.001952692&0.999752964&0.000006815\\
0.000103031&0.000119150&0.995625360
\end{pmatrix}.
\]

Its eigenvalues are approximately

\[
0.205476831,\quad1.000339087,\quad0.995625180,
\]

so

\[
\boxed{\rho(K_3)=1.000339087>1.}
\]

The third mode is a metric relaxation mode below one. The dominant obstruction remains the slow memory/field feedback mode. Adding the metric state barely changes its eigenvalue, because the metric-to-field derivative is small under these parameter bounds.

This is a failure of the chosen uniform contraction certificate, not a proof that any particular trajectory grows. The bound uses simultaneous worst cases and ignores correlations between \(D\tanh\), the field amplitude, and \(F'\). The exact source also has a tiny discontinuity at zero and branch changes at the stopping threshold; the derivative comparison applies only on smooth branches.

## 5. A useful diagnostic consequence

The memory decay factor is \(r=0.9974947821\), corresponding to a memory e-folding time of approximately

\[
\tau_{\rm mem}=\frac{h}{-\ln r}=2
\]

in the source's time units. The memory alone is therefore a slow mode. Its decay is not enough to guarantee decay of the coupled \((\psi,I)\) mode because the memory continuously feeds the field through the coefficient \(\alpha_{\rm time}=0.3\).

A next proof attempt should exploit the actual state-dependent derivative

\[
D_t=\operatorname{diag}(\operatorname{sech}^2 x_t)
\]

rather than replace it by \(I\), and should evaluate the products \(J_{t+n-1}\cdots J_t\) along reproducibly seeded trajectories. Such products are diagnostic evidence about those trajectories, not a universal theorem. A global theorem still requires a uniform bound over the entire invariant box or a Lyapunov function.

## 6. Regression

\`test_tsco_metric_resolvent_and_3x3_bound.py\` checks:
- \(M\mathbf1=\mathbf1\), nonnegativity and \(\|M\|_\infty=1\) on representative connected undirected graphs;
- memory and \(b_t\) invariant bounds;
- the metric derivative range;
- the finite inner-step derivative bound \(E_g\);
- the full \(3\times3\) comparison matrix and its spectral radius.

The regression validates the derived algebra and representative matrix properties. It does not establish global contraction or physical validity.
