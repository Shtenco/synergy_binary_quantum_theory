# Irregular weighted graphs and abstract continuum transfer theorem

Date: 2026-11-30  
Status: proved contraction theorem + conditional convergence theorem  
Depends on: \`THEORY_TSCO_CONTRACTIVE_CORE_V1.md\` and \`CONTINUUM_LIMIT_PERIODIC_LATTICE_V1.md\`

## 1. Objective

The periodic-grid result fixes a flat torus in advance. This note removes the regular-grid assumption from the **finite-graph well-posedness and contraction theorem**, then states a precise transfer principle for graph sequences with changing state spaces.

It does not claim that every graph sequence has a continuum limit. A limiting space and compatible identifications must still be established.

## 2. Irregular reversible weighted graph

Let \(G=(V,E,c,\mu)\) be a finite connected undirected weighted graph:
- \(c_{ij}=c_{ji}\ge0\), with \(c_{ij}>0\) only on edges;
- vertex masses \(\mu_i>0\);
- \(\sum_i\mu_i=1\).

Define the weighted graph Laplacian
\[
(Lf)_i=\frac1{\mu_i}\sum_jc_{ij}(f_i-f_j).
\]
On \(H=\ell^2(V,\mu)\), with
\[
\langle f,g\rangle_\mu=\sum_i\mu_i f_i g_i,
\]
the operator \(L\) is self-adjoint, nonnegative, and \(L\mathbf1=0\), because
\[
\langle f,Lf\rangle_\mu
=\frac12\sum_{i,j}c_{ij}(f_i-f_j)^2\ge0.
\]

It is also a Markov generator: its resolvent is positivity preserving and preserves constants.

Set
\[
P=(I+\sigma L)^{-1},\qquad
R=[I+\eta(\alpha L+mI)]^{-1},\quad m=\mu_0+\lambda,
\]
where \(\mu_0\) denotes the scalar model parameter previously called \(\mu\); it is not the vertex measure \((\mu_i)\).

The Markov property gives
\[
P\ge0,\quad P\mathbf1=\mathbf1,\quad
\|P\|_{\infty\to\infty}=1.
\]
Spectral calculus gives
\[
\|P\|_{2,\mu\to2,\mu}\le1,\qquad
\|R\|_{2,\mu\to2,\mu}\le\frac1{1+\eta m}.
\]
The resolvent \(R\) is also positive and
\[
R\mathbf1=\frac1{1+\eta m}\mathbf1.
\]

## 3. Theorem 1 — contraction on every finite reversible weighted graph

Use exactly the field, memory, and metric updates of the contractive core, replacing the stochastic matrix by \(P=(I+\sigma L)^{-1}\) and the metric resolvent by \(R\).

Let the state domain be
\[
\mathcal X_G=
\{(\psi,I,g): |\psi_i|\le1,\ |I_i|\le1.1,\ 0.8\le g_i\le1.2\}.
\]

**Theorem 1.** For every finite reversible weighted graph above and every bounded forcing \(u\), the update preserves \(\mathcal X_G\) and is a strict contraction in the weighted maximum of the three \(L^2(V,\mu)\) norms, with factor \(q<0.893\). It has exactly one fixed point in \(\mathcal X_G\), and all initial states in that domain converge geometrically to it.

### Proof

**Invariance.** The Markov resolvent \(P\) maps the interval \([-1,1]\) into itself. Thus the memory target \(P\psi+0.1\tanh\psi\) lies in \([-1.1,1.1]\), and the memory update is a convex combination. The metric update is a positive resolvent average of \(g\) and
\[
1+\frac{\lambda\kappa}{m}\psi^2
\in[1,1.016\overline6],
\]
so the metric interval is invariant. The field update lies in \((-1,1)\) by the range of tanh.

**L2 comparison.** The pointwise tanh map is 1-Lipschitz in \(L^2(\mu)\). On the invariant field interval,
\[
\|\psi^2-\phi^2\|_{2,\mu}
\le2\|\psi-\phi\|_{2,\mu}.
\]
Together with the two resolvent norm bounds, the three component differences obey the same comparison matrix
\[
K=\begin{pmatrix}
0.2&0.05&0.02\\
0.22&0.8&0\\
0.0035714286&0&0.8928571429
\end{pmatrix}.
\]
With \(w=(1,2.3661,28.7339)\), the induced weighted block norm has factor
\[
q=\max_i\frac{(Kw)_i}{w_i}<0.893.
\]
The domain is closed in the finite-dimensional Hilbert space and therefore complete. Banach's fixed-point theorem proves existence, uniqueness, and global convergence. \(\square\)

**Important:** this is stronger than a test on selected graphs. It is an analytic theorem for every finite graph satisfying the reversible weighted assumptions. It does not require bounded degree, a uniform spectral gap, or regular vertex masses.

## 4. Theorem 2 — fixed-point transfer between changing graph spaces

Let \(H_n\) be the weighted \(L^2\) spaces of a sequence of finite graphs and \(H\) a candidate limiting Hilbert space. Let \(T_n\) and \(T\) be the corresponding TSCO update maps, each a contraction with the same factor \(q<0.893\), and let \(X_n^*,X^*\) be their unique fixed points.

Suppose there are identification maps
\[
J_n:H^3\to H_n^3,\qquad I_n:H_n^3\to H^3
\]
with uniformly bounded operator norms. Define the one-step consistency defect
\[
\varepsilon_n=
\|T_n(J_nX^*)-J_n(TX^*)\|_{w,n}.
\]

**Theorem 2.** If \(\varepsilon_n\to0\), then
\[
\boxed{
\|X_n^*-J_nX^*\|_{w,n}
\le\frac{\varepsilon_n}{1-q}.
}
\]
If, additionally, \(I_nJ_nX^*\to X^*\) strongly in \(H^3\), then
\[
I_nX_n^*\longrightarrow X^*
\quad\text{strongly in }H^3.
\]

### Proof

Using the two fixed-point identities and contraction of \(T_n\),
\[
\begin{aligned}
\|X_n^*-J_nX^*\|_{w,n}
&=\|T_nX_n^*-J_nX^*\|_{w,n}\\
&\le \|T_nX_n^*-T_n(J_nX^*)\|_{w,n}\\
&\quad+\|T_n(J_nX^*)-J_n(TX^*)\|_{w,n}\\
&\le q\|X_n^*-J_nX^*\|_{w,n}+\varepsilon_n,
\end{aligned}
\]
since \(TX^*=X^*\). Rearrangement proves the first estimate. For the second,
\[
\|I_nX_n^*-X^*\|
\le \|I_n\|\|X_n^*-J_nX^*\|
+\|I_nJ_nX^*-X^*\|\to0.
\]
\(\square\)

This is the key nonlinear bridge: once a graph sequence has a controlled one-step consistency defect, the stationary states inherit the same convergence rate divided by \(1-q\).

## 5. How Mosco/resolvent convergence enters — and what it does not give automatically

For each graph, the Dirichlet form is
\[
\mathcal E_n(f,f)=\frac12\sum_{i,j}c_{ij}(f_i-f_j)^2.
\]
A candidate limit is a closed Markovian form \((\mathcal E,D(\mathcal E))\) on \(H=L^2(X,\nu)\).

Generalized Mosco convergence in varying Hilbert spaces is a natural route to strong convergence of the associated resolvents. In the present model the relevant operators are
\[
P_n=(I+\sigma L_n)^{-1},
\]
\[
R_n=\frac1{1+\eta m}
\left(I+\frac{\eta\alpha}{1+\eta m}L_n\right)^{-1}.
\]
Thus convergence of the Dirichlet forms gives the linear resolvent part of the one-step consistency defect, under the appropriate identification framework.

However, Mosco convergence alone is **not** a complete proof that the nonlinear TSCO maps converge. One must additionally verify:
1. compatibility of \(I_n,J_n\) with pointwise nonlinearities \(\tanh\) and \(f\mapsto f^2\);
2. convergence of the sampled/identified forcing;
3. boundedness and domain invariance under the identifications;
4. convergence of all cross-space sums and compositions in the chosen norm.

Theorem 2 isolates precisely the missing quantity: \(\varepsilon_n\). A future graph-specific proof must estimate it rather than merely cite Mosco convergence.

## 6. What this establishes

**Proved analytically:**
- the finite-graph contractive core works on arbitrary finite reversible weighted graphs under the stated Markov-resolvent assumptions;
- the contraction factor is uniform in graph size, topology, degree, and vertex-mass distribution;
- any graph sequence whose one-step maps are consistent with a limiting contractive map has convergent fixed points, with the explicit error amplification \(1/(1-q)<9.346\).

**Not yet proved:**
- that an arbitrary sequence of irregular graphs has a continuum limit;
- that a limit metric measure space is uniquely selected by TSCO;
- that the limit has a differentiable manifold structure;
- that the positive scalar response field becomes a Lorentzian tensor;
- that Einstein or quantum field equations follow.

## 7. Research references

- K. Kuwae and T. Shioya, *Convergence of spectral structures: a functional analytic theory and its applications to spectral geometry*, Communications in Analysis and Geometry 11 (2003), 599–673. The framework includes locally finite graphs, metric spaces with Dirichlet forms, varying Hilbert spaces, and spectral convergence.
- J. M. Tölle, *Convergence of non-symmetric forms with changing reference measures*, arXiv:2611.00975 (2026). This develops generalized convergence for non-symmetric forms and changing reference measures. Our graph Laplacians are symmetric/reversible, so this is adjacent context rather than a needed assumption.

These references motivate the convergence framework; the contraction and fixed-point transfer estimates above are proved directly here.


## 8. Explicit bound for the nonlinear consistency defect

The abstract defect in Theorem 2 can be reduced to two linear resolvent defects plus the forcing error, provided the identification maps preserve the pointwise algebra on the limiting fixed-point profiles.

Assume for the fixed limiting solution that
\[
J_n(f+g)=J_nf+J_ng,\quad J_n(cf)=cJ_nf,\quad
J_n\mathbf1=\mathbf1,
\]
and
\[
J_n(\tanh f)=\tanh(J_nf),\qquad
J_n(f^2)=(J_nf)^2
\]
for \(f=\psi^*,I^*,g^*\) and the compositions appearing below. This is exact for point-sampling identifications on continuous profiles; for cell averages it is generally not exact and must instead be estimated.

Define
\[
d_{P,n}=\|P_nJ_n\psi^*-J_nP\psi^*\|_{2,n},
\]
\[
d_{R,n}^{(g)}=\|R_nJ_ng^*-J_nRg^*\|_{2,n},
\]
\[
h^*=1+\frac{\lambda\kappa}{m}(\psi^*)^2,\qquad
d_{R,n}^{(h)}=\|R_nJ_nh^*-J_nRh^*\|_{2,n},
\]
and
\[
d_{u,n}=\|u_n-J_nu\|_{2,n}.
\]

Using that tanh is 1-Lipschitz, the three residual blocks satisfy
\[
e_{\psi,n}\le a\,d_{P,n}+d_{u,n},
\]
\[
e_{I,n}\le(1-r)d_{P,n},
\]
\[
e_{g,n}\le d_{R,n}^{(g)}+\eta m\,d_{R,n}^{(h)}.
\]
Consequently,
\[
\boxed{
\varepsilon_n\le
\max\left\{
a d_{P,n}+d_{u,n},\
\frac{(1-r)d_{P,n}}{2.3661},\
\frac{d_{R,n}^{(g)}+\eta m d_{R,n}^{(h)}}{28.7339}
\right\}.
}
\]

Combining this with Theorem 2 gives an explicit stationary-state estimate. In particular, if the three resolvent/forcing defects are \(O(\rho_n)\), then
\[
\|X_n^*-J_nX^*\|_{w,n}=O(\rho_n),
\]
with amplification at most \(1/(1-q)<9.346\).

This is the useful operational criterion for an irregular graph sequence: prove convergence of the two resolvents on the limiting fixed-point profiles, prove forcing convergence, and verify compatibility (or quantify the defect) of the nonlinear identification. A generic Mosco-convergence citation is not a substitute for these checks.
