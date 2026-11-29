# Findings 029 — TSCO spatial kernel is a positive Markov operator; iteration cap and time-grid defects

Date: 2026-11-30  
External source commit: `homoastricus/emergent_graph_theory@cef073201bb087d02f292243a9fe8400dc6d6e57`  
Files: `draft/tsco.py`, `draft/tsco_6.py`  
Scope: derive exact operator properties of the spatial kernel and the actual finite-iteration solver.

## Executive result

The TSCO code constructs a symmetric, strictly positive distance-weight matrix
\[
W_{ij}=e^{-d(i,j)/3}\bigl(1+0.2\cos(0.3d(i,j))\bigr)
\]
on a connected graph, then row-normalizes it:
\[
P=D_r^{-1}W,\qquad r_i=\sum_jW_{ij}.
\]
Because \(1+0.2\cos x\ge0.8\), every entry of W is strictly positive. P is therefore a strictly positive row-stochastic matrix. Perron–Frobenius implies eigenvalue 1 is simple and every other eigenvalue has modulus strictly below 1. Thus P is a mixing/averaging operator, not a unitary spatial transport operator.

The inner loop is also simpler than a genuine nonlinear Picard solve: its history integral and nonlinear values depend only on already stored past states, so they are constant during the loop. The only dependence on the current iterate is a diagonal affine term. Its contraction factor is exactly
\[
q_i=0.9+0.1\lambda_{coupling}g_i\Delta t.
\]
With the source defaults, \(q_i\in[0.9000175,0.9000325]\). Fifteen iterations leave as much as 20.6% of the initial fixed-point error; 132 iterations are required to reduce that error by a factor of \(10^{-6}\) under the worst-case q bound.

Finally, the source time grid has a spacing different from the declared dt: for T=300 and dt=0.005 it uses 0.0050167224, while the history integral still multiplies by 0.005.

## 1. Exact spatial-kernel structure

For a connected graph every shortest-path distance is finite. The source defines
\[
W_{ij}=e^{-d(i,j)/3}(1+0.2\cos(0.3d(i,j))).
\]
Since \(e^{-d/3}>0\) and
\[
1+0.2\cos(0.3d)\ge0.8>0,
\]
we have \(W_{ij}>0\) for every pair i,j. Also \(d(i,j)=d(j,i)\), so W is symmetric.

Let \(D_r=\operatorname{diag}(r_i)\), \(r_i=\sum_jW_{ij}>0\). The code sets
\[
P=D_r^{-1}W.
\]
Consequently:
- \(P_{ij}>0\) for all i,j;
- \(\sum_jP_{ij}=1\), hence \(P\mathbf1=\mathbf1\);
- \(P\) is generally not symmetric when the graph is irregular and the row sums differ;
- \(D_rP=W=P^TD_r\), so P is reversible/self-adjoint in the weighted inner product \(\langle x,y\rangle_{D_r}=x^*D_ry\).

Moreover,
\[
D_r^{1/2}PD_r^{-1/2}=D_r^{-1/2}WD_r^{-1/2}
\]
is real symmetric. Hence P is diagonalizable with real eigenvalues.

By Perron–Frobenius for a strictly positive stochastic matrix, eigenvalue 1 is algebraically simple and every other eigenvalue satisfies \(|\lambda_j|<1\). For N>1 this excludes unitarity: a unitary matrix has all eigenvalues on the unit circle. The kernel preserves the constant mode but strictly damps every other spectral mode under repeated application.

This does not mean one isolated application necessarily decreases the Euclidean norm of every vector: P need not be normal in the Euclidean inner product. The rigorous statement is spectral mixing and contraction in the appropriate weighted norm on the complement of the stationary mode.

## 2. The inner iteration is an affine diagonal fixed-point iteration

For a fixed outer time index t, define the already-known history term
\[
b_t=\psi(0)+\alpha_{time}\,I_t,
\]
where
\[
I_t=\sum_{\tau<t}e^{-|t-\tau|/2}
\left(P\psi(\tau)+F(\psi(\tau))\right)\Delta t.
\]
All states in this sum are stored past states. Therefore b_t is constant throughout the inner loop.

The source update before the final tanh limiter is
\[
x_{m+1}
=(1-d)x_m+d\left(b_t+\lambda\Delta t\,Gx_m\right),
\]
where \(G=\operatorname{diag}(g_i)\) and d=0.1. Equivalently,
\[
x_{m+1}=A x_m+d b_t,
\qquad
A=(1-d)I+d\lambda\Delta t G.
\]
Thus the inner iteration is affine and diagonal; the spatial kernel and cubic nonlinearity do not enter its derivative because they are evaluated only on past stored states.

Its exact coordinatewise multiplier is
\[
q_i=1-d+d\lambda\Delta t g_i.
\]
For \(\lambda=0.05\), \(\Delta t=0.005\), \(g_i\in[0.7,1.3]\):
\[
0.9000175\le q_i\le0.9000325.
\]
The fixed point of the inner affine map is
\[
x_i^*=\frac{(b_t)_i}{1-\lambda\Delta t g_i},
\]
provided \(1-\lambda\Delta t g_i\ne0\), which holds for the source defaults. The damping parameter changes the convergence rate but not this fixed point.

The exact iteration error is
\[
x_m-x^*=A^m(x_0-x^*).
\]
At the worst-case q:
\[
q_{max}^{15}=0.2060026847.
\]
Therefore the hard cap of 15 iterations does not guarantee a relative error reduction to 10^{-6}; in the worst case it only reduces the initial error to about 20.6%. To guarantee a factor 10^{-6} reduction using this q bound requires
\[
m\ge\left\lceil\frac{\ln(10^{-6})}{\ln(q_{max})}\right\rceil=132.
\]
The code does check successive-iterate differences against 10^{-6}, so it may stop earlier when the initial residual is already small. But if it reaches the 15-step cap, it returns without establishing that tolerance.

The final componentwise tanh limiter is applied only after the loop. It is not part of the fixed-point iteration and changes the returned value away from the affine fixed point.

## 3. Time-grid inconsistency

The source sets
\[
t_n=\operatorname{linspace}(0,T\Delta t,T),
\]
which gives actual spacing
\[
h=\frac{T\Delta t}{T-1}
=\Delta t\frac{T}{T-1}.
\]
For T=300 and declared \(\Delta t=0.005\):
\[
h=0.0050167224080,
\]
which is 0.334448% larger than dt. However, the history sum multiplies every term by the declared dt, not h. Thus the time-decay factor uses one grid spacing while the quadrature weight uses another.

A consistent endpoint convention would be either:
- \(t_n=n\Delta t\), with \(n=0,\ldots,T-1\), e.g. \(\operatorname{arange}(T)\Delta t\); or
- \(\operatorname{linspace}(0,(T-1)\Delta t,T)\).

The appropriate choice depends on whether T denotes the number of samples or the number of intervals; the code must state that convention.

## 4. Physical interpretation and limits

The code's spatial kernel is a positive Markov averaging operator. Its use may be reasonable in a dissipative or stochastic coarse-graining model, but it cannot be identified with a unitary edge transport operator without an additional construction.

The current inner loop is a numerical affine fixed-point solver with diagonal coupling. It does not solve a nonlinear current-state equation involving the spatial kernel, because the spatial and nonlinear history terms are frozen during each inner solve.

These observations do not rule out a different TSCO construction. They establish properties of the inspected public implementation at the pinned commit.

## 5. Verdict

**Proved from source formulas:**
1. W is symmetric and strictly positive on a connected graph.
2. P is strictly positive and row-stochastic.
3. P is reversible and similar to a symmetric matrix.
4. Eigenvalue 1 is simple; all other eigenvalues have modulus below 1.
5. P is not unitary for N>1.
6. The inner iteration is affine diagonal, with q_i as derived above.
7. Fifteen iterations do not guarantee a 10^{-6} relative error reduction; worst-case q requires 132 iterations.
8. The time-grid spacing and quadrature dt are inconsistent for T>1.

**Not established by this finding:** whether the article's intended theoretical TSCO should be a Markov/dissipative operator, a unitary operator, or a two-map system. That remains a model-definition question.

**Next gate:** formulate the exact augmented-state map for the stored history, derive its spectrum/stability bounds, and compare it against any proposed unitary physical layer. Do not conflate the Markov kernel, the affine inner solver, and the outer time evolution.
