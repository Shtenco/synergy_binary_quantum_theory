# TSCO Contractive Core v1 — a mathematically closed replacement model

Status: formal finite-dimensional model and proof, 2026-11-30  
Parent audit: \`audit/habr-emergent-graph-independent-control-20261111\`  
Purpose: replace the non-contracting / clipping-driven source dynamics with a well-posed finite-graph dynamical system. This is a new model, not a claim that the original equations already imply these results.

## 1. Design requirements

The replacement must have:
1. a declared finite-dimensional state space;
2. a globally defined update map;
3. an invariant state domain;
4. a nontrivial, non-clipping-selected metric equilibrium;
5. a unique fixed point and global convergence under explicit parameters;
6. transparent graph assumptions and a reproducible numerical implementation.

The model is deliberately modest: the theorem establishes a stable graph-coupled field-memory-metric system. It does not derive Lorentzian spacetime, Einstein equations, quantum mechanics, or empirical physical constants.

## 2. Graph and state space

Let \(G=(V,E)\) be any finite, connected, undirected graph with \(N\ge1\). Let \(L=D-A\) be its combinatorial Laplacian. Let \(P\in\mathbb R^{N\times N}\) be any nonnegative row-stochastic matrix:

\[
P_{ij}\ge0,\qquad P\mathbf1=\mathbf1.
\]

The state is \(X=(\psi,I,g)\in\mathbb R^{3N}\), with invariant domain

\[
\mathcal X=[-1,1]^N\times[-1.1,1.1]^N\times[0.8,1.2]^N.
\]

The forcing \(u\in\mathbb R^N\) is fixed during an evolution.

## 3. Replacement dynamics

Use the fixed parameters

\[
\begin{gathered}
a=0.2,\quad b=0.05,\quad c=0.02,\quad
r=0.8,\quad \delta=0.1,\\
\eta=0.1,\quad \alpha=0.2,\quad
\mu=1,\quad \lambda=0.2,\quad \kappa=0.1.
\end{gathered}
\]

The field update is

\[
\boxed{\psi^+=\tanh(aP\psi+bI+c(g-\mathbf1)+u).}
\tag{1}
\]

The memory update is

\[
\boxed{I^+=rI+(1-r)(P\psi+\delta\tanh\psi).}
\tag{2}
\]

The metric update is an implicit strongly convex relaxation:

\[
\boxed{
[I+\eta(\alpha L+(\mu+\lambda)I_N)]g^+
=
g+\eta\{\mu\mathbf1+\lambda(\mathbf1+\kappa\psi^{\odot2})\}.
}
\tag{3}
\]

Here \(I_N\) is the identity matrix; the unbolded \(I\) in the state is the memory vector. The notation distinguishes them by context.

Equivalently, with \(m=\mu+\lambda\) and
\(h(\psi)=\mathbf1+(\lambda\kappa/m)\psi^{\odot2}\),

\[
g^+=R g+\eta m R h(\psi),\qquad
R=[I_N+\eta(\alpha L+mI_N)]^{-1}.
\]

Unlike the audited source update, (3) has a restoring term toward \(g=1\). The field couples back to the metric through the nonnegative source \(\psi^2\). No hard clipping is used.

## 4. Theorem: invariant domain, unique fixed point, global convergence

**Theorem.** For every finite connected undirected graph, every nonnegative row-stochastic \(P\), and every fixed \(u\in\mathbb R^N\), the map (1)–(3) maps \(\mathcal X\) into itself. With the stated parameter values, it is a strict contraction in an explicit weighted maximum norm. Consequently it has exactly one fixed point in \(\mathcal X\), and every initial state in \(\mathcal X\) converges geometrically to that fixed point.

### 4.1 Field invariance

Since \(\tanh:\mathbb R\to(-1,1)\), equation (1) gives \(\psi^+\in(-1,1)^N\).

### 4.2 Memory invariance

For \(\psi\in[-1,1]^N\), row-stochasticity and nonnegativity imply

\[
\|P\psi\|_\infty\le1,\qquad
\|\delta\tanh\psi\|_\infty\le0.1.
\]

Thus \(P\psi+\delta\tanh\psi\in[-1.1,1.1]^N\). Equation (2) is a convex combination of \(I\in[-1.1,1.1]^N\) and a vector in the same box. Hence \(I^+\) remains in that box.

### 4.3 Metric invariance and nontrivial equilibrium

Because \(L\) is a graph Laplacian, \(A_m=\alpha L+mI_N\) is a symmetric positive-definite M-matrix. Therefore \(R=(I_N+\eta A_m)^{-1}\) is entrywise nonnegative. Also

\[
R\mathbf1=\frac{1}{1+\eta m}\mathbf1.
\]

The metric update is a nonnegative weighted average of \(g\) and \(h(\psi)\), with total row weight one. Since

\[
1\le h_i(\psi)\le
1+\frac{\lambda\kappa}{m}
=1+\frac{0.02}{1.2}
=1.016\overline6,
\]

and both \(g\) and \(h(\psi)\) lie in \([0.8,1.2]^N\), the metric box is invariant.

The stationary metric for any fixed field is

\[
g^* = \mathbf1+\lambda\kappa(\alpha L+mI_N)^{-1}
(\psi^*)^{\odot2}.
\]

The inverse is entrywise nonnegative and has infinity norm \(1/m\), so

\[
1\le g_i^*\le1+\frac{\lambda\kappa}{m}
=1.016\overline6.
\]

For a spatially constant field \(\psi_i=s\), this reduces to

\[
g_i^*=1+\frac{\lambda\kappa}{m}s^2.
\]

If \((\psi^*)^{\odot2}\) is nonconstant, then \(g^*\) is nonconstant: a constant \(g^*\) would make the left side of the stationary elliptic equation constant, contradicting its nonconstant right side. The metric is therefore not selected by a clipping boundary.

### 4.4 Lipschitz comparison matrix

Let two states in \(\mathcal X\) differ by
\((\Delta\psi,\Delta I,\Delta g)\). In infinity norm, equations (1)–(3) imply

\[
\begin{pmatrix}
\|\Delta\psi^+\|_\infty\\
\|\Delta I^+\|_\infty\\
\|\Delta g^+\|_\infty
\end{pmatrix}
\le
K
\begin{pmatrix}
\|\Delta\psi\|_\infty\\
\|\Delta I\|_\infty\\
\|\Delta g\|_\infty
\end{pmatrix},
\]

where

\[
K=
\begin{pmatrix}
a&b&c\\
(1-r)(1+\delta)&r&0\\
\dfrac{2\eta\lambda\kappa}{1+\eta m}&0&
\dfrac{1}{1+\eta m}
\end{pmatrix}
=
\begin{pmatrix}
0.2&0.05&0.02\\
0.22&0.8&0\\
0.0035714286&0&0.8928571429
\end{pmatrix}.
\]

Explanation of the third row: \(\|R\|_\infty=1/(1+\eta m)\), and on \([-1,1]\), the map \(\psi\mapsto\psi^2\) is 2-Lipschitz. Thus the field-to-metric gain is at most \(2\eta\lambda\kappa/(1+\eta m)\).

### 4.5 Explicit weighted norm

Choose

\[
w=(1,\ 2.3661,\ 28.7339).
\]

All entries are terminating decimals, so this check can be made with exact rational arithmetic. The three ratios are

\[
\frac{892983}{10^6},\qquad
\frac{9604}{10755},\qquad
\frac{7184475}{8045492}.
\]

Each is strictly less than \(893/1000\). Therefore

\[
\max_i\frac{(Kw)_i}{w_i}<\frac{893}{1000}=0.893.
\]

Define

\[
\|X\|_w=
\max\left\{
\|\psi\|_\infty,\
\frac{\|I\|_\infty}{2.3661},\
\frac{\|g\|_\infty}{28.7339}
\right\}.
\]

The comparison inequality then gives

\[
\boxed{\|T(X)-T(Y)\|_w\le0.893\|X-Y\|_w.}
\]

This is a direct weighted-norm estimate; it does not depend on trusting a floating-point eigenvalue calculation.

Since \(\mathcal X\) is a nonempty closed subset of finite-dimensional Euclidean space, it is complete. Banach's fixed-point theorem therefore gives:
- existence of a fixed point \(X^*\in\mathcal X\);
- uniqueness of that fixed point in \(\mathcal X\);
- global convergence from every \(X_0\in\mathcal X\);
- geometric error bound
  \[
  \|X_t-X^*\|_w\le0.893^t\|X_0-X^*\|_w.
  \]

This proves the stated theorem.


### 4.6 Fixed-point equations and forcing sensitivity

At the unique fixed point, the memory equation can be solved exactly:

\[
I^*=P\psi^*+\delta\tanh\psi^*.
\]

The metric is the unique solution of the positive-definite linear system

\[
(\alpha L+mI_N)g^*
=\mu\mathbf1+\lambda(\mathbf1+\kappa(\psi^*)^{\odot2}).
\]

The remaining field equation is

\[
\psi^*=\tanh(aP\psi^*+bI^*+c(g^*-\mathbf1)+u).
\]

These three equations are an exact characterization of the unique stationary state.

Let \(X_u^*\) and \(X_v^*\) be the fixed points corresponding to two forcing vectors \(u,v\). Since tanh is 1-Lipschitz, changing the forcing changes only the first output block by at most \(\|u-v\|_\infty\). The contraction estimate gives

\[
\|X_u^*-X_v^*\|_w
\le \|u-v\|_\infty
+0.893\|X_u^*-X_v^*\|_w.
\]

Therefore

\[
\boxed{
\|X_u^*-X_v^*\|_w
\le\frac{1000}{107}\|u-v\|_\infty
<9.346\|u-v\|_\infty.
}
\]

Thus the stationary state depends continuously and quantitatively stably on the external forcing.

### 4.7 Uniformity over graph size and topology

No bound above depends on \(N\), the graph diameter, the degree distribution, or the spectral gap. The proof uses only:
- \(P\ge0\) and \(P\mathbf1=\mathbf1\);
- \(L\) being a symmetric weighted graph Laplacian;
- the fixed scalar parameters.

Consequently the same contraction factor \(0.893\) holds uniformly for every finite graph in this class, including graph sequences with increasing size. This does **not** by itself prove convergence to a continuum spacetime; it proves a uniform finite-graph dynamical estimate.

## 5. What this theorem does and does not establish

**Established:** a globally well-posed, graph-coupled, nonlinear finite-dimensional field-memory-metric model with an invariant domain, a nontrivial metric response, a unique stationary state, and a uniform contraction rate.

**Not established:** that this model is physically correct; that its graph continuum limit is a smooth manifold; that its metric has Lorentzian signature; that it reproduces Einstein's equations, quantum field theory, observed particle masses, or cosmological data.

Those are separate theorem and empirical-validation programs. They must not be inferred from the Banach fixed-point result.

## 6. Required next proofs

1. Replace the abstract row-stochastic \(P\) by kernels derived from graph distance and prove uniform bounds as \(N\to\infty\).
2. Establish graph-sequence convergence and identify a continuum operator limit.
3. Define a metric tensor with signature and coordinate/gauge transformation laws; a positive scalar \(g_i\) is not a spacetime metric.
4. Derive conserved currents from an explicit action or symmetry, not by naming a current.
5. Compare model observables with independently specified physical data and uncertainty.

## 7. Provenance

This is a replacement model created in a separate branch. It intentionally does not claim equivalence to the source equations in \`homoastricus/emergent_graph_theory/draft/tsco.py\`. Findings 001–036 remain the audit record of the original article/code and are not overwritten.
