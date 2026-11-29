# Findings 032 — full simulator state, exact TSCO recurrence, and a non-contraction certificate gap

Date: 2026-11-30  
External source: \`homoastricus/emergent_graph_theory@cef073201bb087d02f292243a9fe8400dc6d6e57\`  
File: \`draft/tsco.py\`

## Executive result

The source-level recheck confirms that the affine inner recurrence analyzed in FINDINGS_031 is in fact the recurrence implemented by \`evolve_TSCO\`: the history integral is frozen during the inner loop, while \`psi_prev\` is updated after each iteration. With damping \(d=0.1\),

\[
x_{m+1}=\underbrace{(0.9I+0.1\lambda\Delta t\,\mathrm{diag}(g))}_{A(g)}x_m
       +0.1(\psi_0+\alpha I_t).
\]

Thus the earlier scalar multiplier \(q_i=0.9+0.000025g_i\) is source-correct for \(\lambda=0.05,\Delta t=0.005\). The preliminary suspicion that the source used a different inner map is withdrawn.

A separate and more consequential correction is required: the complete simulator is not a closed \(2N\)-dimensional system when the metric is evolved. \`run_simulation\` calls \`evolve_metric\` after every TSCO update, and the next TSCO step uses the updated \(g\). The exact compressed full state is therefore \((\psi_{t-1},I_t,g_t)\), of dimension \(3N\), not \(2N\). The \(2N\) map is valid only with \(g\) frozen.

The exact exponential memory compression remains valid. A conservative two-variable comparison matrix for the \((\psi,I)\) feedback has spectral radius slightly above one under worst-case source bounds. This does **not** prove instability; it shows that the current coarse bounds do not establish a global contraction. A state-dependent Jacobian or sharper invariant-region analysis is required.

## 1. Source-faithful inner iteration

The source defaults are:

\[
\alpha_{\rm time}=0.3,\quad \beta_{\rm time}=0.9,\quad
\gamma_{\rm time}=0.05,\quad \lambda=0.05,\quad
d=0.1,\quad \Delta t=0.005.
\]

At outer time \(t\), the history integral is recomputed from stored \(\psi_\tau\), but it is independent of the current inner iterate. Write

\[
I_t=\Delta t\sum_{\tau<t}e^{-(t_t-t_\tau)/2}
       [P\psi_\tau+F(\psi_\tau)],\qquad b_t=\psi_0+\alpha_{\rm time}I_t.
\]

The source then computes

\[
\psi_{\rm candidate}=b_t+\lambda\Delta t\,g\odot x_m,
\]
\[
x_{m+1}=(1-d)x_m+d\psi_{\rm candidate}.
\]

Therefore

\[
A(g)=0.9I+0.1\lambda\Delta t\,\operatorname{diag}(g),
\qquad x_{m+1}=A(g)x_m+0.1b_t.
\]

The exact fixed point and finite-iteration solution are

\[
x_t^*=(I-\lambda\Delta t\,\operatorname{diag}(g))^{-1}b_t,
\]
\[
x_m=x_t^*+A(g)^m(\psi_{t-1}-x_t^*).
\]

For the source's clipped metric range \(g_i\in[0.5,2]\),

\[
0.9000125\le q_i\le0.90005.
\]

At the 15-step cap, \(q_{\max}^{15}=0.2060627748\). The inner fixed-point iteration is a contraction, but 15 iterations do not generally solve it to high relative accuracy. The source's early stopping test is data-dependent, so the outer map is piecewise-defined by the stopping count \(m\in\{1,\ldots,15\}\).

## 2. Exact memory compression survives

The source time grid is

\[
t_j=\operatorname{linspace}(0,T\Delta t,T),\qquad
h=\frac{T\Delta t}{T-1}.
\]

For \(T=300,\Delta t=0.005\), \(h=0.0050167224080\). Put \(r=e^{-h/2}=0.9974947821052\). Since all history indices satisfy \(\tau<t\), the absolute value in the exponential can be removed. The full history sum is represented exactly by

\[
I_0=0,\qquad
I_{t+1}=rI_t+\Delta t\,r[P\psi_t+F(\psi_t)].
\]

No approximation is introduced. The code can therefore replace repeated full-history summation with one \(N\)-vector memory state. This is an algebraic equivalence, not a new physical assumption.

The limiter ensures \(\|\psi_t\|_\infty\le1\). On that interval, the source nonlinearity satisfies \(\|F(\psi_t)\|_\infty\le0.85\), because \(\beta=0.9,\gamma=0.05\) and the cubic is monotone on \([0,1]\) outside the tiny sign-floor interval. Since \(P\) is row-stochastic,

\[
\|P\psi_t+F(\psi_t)\|_\infty\le1.85.
\]

Consequently, from \(I_0=0\),

\[
\|I_t\|_\infty\le
1.85\,\Delta t\,r\,\frac{1-r^t}{1-r}
<3.684.
\]

For the 299 outer updates in the default 300-point time grid, this bound is approximately \(1.94330\). These are rigorous but conservative bounds.

## 3. Why the complete state is 3N, not 2N

After \`evolve_TSCO\`, the source calls \`evolve_metric\`. In source notation,

\[
L=D-A_{\rm graph},\qquad
M=(I+\Delta t\,\alpha_{\rm space}L)^{-1},
\]

\[
g_{t+1}=
\Pi_{[0.5,2]}
M\left[
g_t-\Delta t\left(
\lambda\psi_t^{\odot2}
+\beta_{\rm space}g_t
+\gamma_{\rm space}g_t^{\odot3}
\right)
\right],
\]

with \(\alpha_{\rm space}=0.2,\beta_{\rm space}=0.8,\gamma_{\rm space}=0.1\). The next TSCO update uses this new \(g_{t+1}\).

Thus, for a fixed inner iteration count \(m\), the exact autonomous augmented state is

\[
X_t=(\psi_{t-1},I_t,g_t)\in\mathbb R^{3N},
\]

with \(\psi_0\), \(P\), and graph Laplacian held as fixed parameters. If \(m\) is selected by the source stopping test, this is a piecewise-smooth \(3N\)-dimensional map. The earlier \(2N\) formulation is the TSCO subsystem with \(g\) held fixed; it is not the complete simulator.

## 4. Full block Jacobian

For a region where the stopping count \(m\) is fixed and no clipping boundary is active, define

\[
G=\operatorname{diag}(g),\quad
A=0.9I+0.1\lambda\Delta tG,\quad C=A^m,
\]
\[
B=(I-\lambda\Delta tG)^{-1},\quad H=(I-C)B,
\]
\[
x=C\psi_{t-1}+H(\psi_0+\alpha I_t),\quad
D=\operatorname{diag}(\operatorname{sech}^2x).
\]

The metric sensitivity of \(x\) is diagonal. Let

\[
C_g=\operatorname{diag}\!\left(
m a_i^{m-1}\,0.1\lambda\Delta t
\right),\quad
B_g=\operatorname{diag}(\lambda\Delta t\,B_i^2),
\]
\[
E_g=C_g\operatorname{diag}(\psi_{t-1})
+\left[-C_gB+(I-C)B_g\right]
 \operatorname{diag}(\psi_0+\alpha I_t).
\]

Then

\[
J_\psi=[DC,\ \alpha DH,\ DE_g].
\]

Write \(Q=P+\operatorname{diag}(F'(\psi_t))\),
\(r=e^{-h/2}\), and \(M=(I+\Delta t\alpha_{\rm space}L)^{-1}\).
For the metric update, put

\[
R=\operatorname{diag}\left(
1-\Delta t[\beta_{\rm space}+3\gamma_{\rm space}g^2]
\right),\qquad
S=-2\Delta t\lambda\operatorname{diag}(\psi_t).
\]

If \(Z\) is the diagonal derivative mask of the projection \(\Pi_{[0.5,2]}\) (one in the interior, zero on a strictly saturated coordinate), the remaining block rows are

\[
J_I=[\Delta t\,rQDC,\quad
rI+\Delta t\,r\alpha QDH,\quad
\Delta t\,rQDE_g],
\]

\[
J_g=Z M[SDC,\quad S\alpha DH,\quad R+SDE_g].
\]

These formulas make explicit the cross-feedback that the \(2N\) model omits. At stopping-count boundaries and clipping boundaries the classical Jacobian may fail to exist; use one-sided/generalized derivatives or analyze each region separately.

## 5. A quantitative obstruction to a crude global contraction proof

On the reachable interval \(|\psi|\le1\), away from the zero-floor discontinuity,

\[
0\le F'(\psi)=0.9-0.15\psi^2\le0.9.
\]

Since \(P\) is row-stochastic, \(\|Q\|_\infty\le1.9\). Taking the conservative bounds \(D\le I\), \(g\le2\), \(m=15\), the positive comparison matrix for the \((\psi,I)\) subsystem is

\[
K=
\begin{pmatrix}
C & \alpha H\\
\Delta t\,r(1.9)C &
r+\Delta t\,r\alpha(1.9)H
\end{pmatrix},
\]

where \(C=0.2060627748\), \(H=0.7943343924\). Numerically,

\[
K\approx
\begin{pmatrix}
0.206062775 & 0.238300318\\
0.001952692 & 0.999752964
\end{pmatrix},
\qquad \rho(K)\approx1.000338814.
\]

The comparison bound is just above one. This does **not** show that a realized trajectory is unstable: the estimate simultaneously takes worst-case values \(D=I\) and \(F'=0.9\), ignores state correlations, and does not exploit metric feedback or saturation. It does show that the current simple uniform majorant cannot certify a global contraction. A sharper state-dependent invariant-region bound, an actual trajectory Jacobian product, or a different Lyapunov norm is needed.

## 6. Zero-floor discontinuity: exact source behavior and minimal repair

For \(\varepsilon=10^{-8}\), the source defines

\[
F(x)=0.9\,\operatorname{clip}(|x|,\varepsilon,10)\operatorname{sign}(x)
-0.05[\operatorname{clip}(|x|,\varepsilon,10)\operatorname{sign}(x)]^3.
\]

At zero, \(F(0)=0\), while the one-sided limits are

\[
F(0^\pm)=\pm(0.9\varepsilon-0.05\varepsilon^3)
\approx\pm9\times10^{-9}.
\]

The jump is approximately \(1.8\times10^{-8}\). On \(0<|x|<\varepsilon\), the function is constant on each side; on \(\varepsilon<|x|\le1\), its derivative is \(0.9-0.15x^2\). Therefore the map is not globally continuous as written, even though the jump is numerically small.

A mathematically clean repaired model is \(F_{\rm smooth}(x)=0.9x-0.05x^3\) on the reachable interval \([-1,1]\). This removes the artificial sign-floor discontinuity. It is a repair, not the exact public source, and any theorem using it must be labeled accordingly.

## 7. Regression scope

\`test_tsco_full_augmented_map.py\` checks:
- source-default time-grid and memory-decay constants;
- direct-history sum against the exact one-vector recurrence;
- inner affine closed form and source multiplier range;
- finite-horizon memory bound;
- the zero-floor jump;
- the \(3N\) state accounting and the worst-case comparison-matrix spectral radius.

The test is an algebraic regression for the formulas above. It does not certify stability of the full nonlinear simulator or prove any physical interpretation of TSCO.
