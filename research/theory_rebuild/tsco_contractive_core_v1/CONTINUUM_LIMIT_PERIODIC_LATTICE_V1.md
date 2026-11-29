# Continuum limit theorem — periodic lattice TSCO v1

Date: 2026-11-30  
Status: theorem under an explicit regular-grid graph sequence  
Depends on: \`THEORY_TSCO_CONTRACTIVE_CORE_V1.md\`

## 1. Purpose and scope

We now specify a graph sequence for which the finite-graph contractive core has a continuum limit. This is not a claim about arbitrary small-world graphs. The graph sequence is the periodic nearest-neighbour lattice approximating the flat torus \(\mathbb T^d=(\mathbb R/\mathbb Z)^d\).

The result proves convergence of the unique discrete stationary states to the unique stationary state of a continuum nonlocal/elliptic system. It does not derive a Lorentzian spacetime metric or general relativity.

## 2. Periodic lattice and discrete operators

Let \(n\ge3\), \(h=1/n\), and
\[
V_h=(h\mathbb Z/\mathbb Z)^d.
\]
For a grid function \(f:V_h\to\mathbb R\), define the positive finite-difference Laplacian
\[
(L_hf)(x)=h^{-2}\sum_{j=1}^d
[2f(x)-f(x+he_j)-f(x-he_j)].
\]
It is the combinatorial Laplacian of the periodic nearest-neighbour graph with edge weights \(h^{-2}\), hence is symmetric, positive semidefinite, and \(L_h\mathbf1=0\).

Fix \(\sigma>0\) and set
\[
P_h=(I+\sigma L_h)^{-1}.
\]
The matrix \(I+\sigma L_h\) is a nonsingular M-matrix. Its inverse is entrywise nonnegative, and
\[
P_h\mathbf1=\mathbf1.
\]
Thus \(P_h\) is nonnegative and row-stochastic, exactly as required by the finite-dimensional theorem.

Keep the metric resolvent
\[
R_h=[I+\eta(\alpha L_h+mI)]^{-1},\qquad m=\mu+\lambda.
\]
It too is nonnegative, and
\[
\|P_h\|_{\infty\to\infty}=1,\qquad
\|R_h\|_{\infty\to\infty}=\frac{1}{1+\eta m}.
\]

## 3. Continuum operators and equations

Let
\[
P=(I-\sigma\Delta)^{-1},\qquad
R=[I+\eta(-\alpha\Delta+m)]^{-1}
\]
on the periodic torus. These are the unique periodic elliptic resolvents. They preserve positivity and constants, with
\[
\|P\|_{C\to C}\le1,\qquad
\|R\|_{C\to C}\le\frac{1}{1+\eta m}.
\]

For fixed \(u\in C(\mathbb T^d)\), the continuum update is
\[
\psi^+=\tanh(aP\psi+bI+c(g-1)+u),
\]
\[
I^+=rI+(1-r)(P\psi+\delta\tanh\psi),
\]
\[
g^+=R g+\eta mR\left(1+\frac{\lambda\kappa}{m}\psi^2\right).
\]
All nonlinear operations are pointwise.

The continuum invariant set is
\[
\mathcal X_C=
\{(\psi,I,g)\in C(\mathbb T^d)^3:
\|\psi\|_\infty\le1,\ \|I\|_\infty\le1.1,\
0.8\le g(x)\le1.2\}.
\]

## 4. Theorem A — continuum well-posedness and unique equilibrium

**Theorem A.** For every \(u\in C(\mathbb T^d)\), the continuum update maps \(\mathcal X_C\) into itself and is a contraction in the same weighted maximum norm as the finite graph model, with contraction factor \(q<0.893\). It therefore has a unique fixed point \(X^*=(\psi^*,I^*,g^*)\in\mathcal X_C\), and every initial state in \(\mathcal X_C\) converges uniformly and geometrically to it.

**Proof.** The continuum resolvents \(P,R\) are positive and preserve constants. Their operator norms in \(C(\mathbb T^d)\) are at most 1 and \(1/(1+\eta m)\), respectively. Therefore every estimate in Sections 4.1–4.5 of the finite-dimensional theorem applies verbatim with vector infinity norms replaced by function supremum norms. The weighted comparison matrix \(K\) and weights \(w\) are unchanged. The space \(C(\mathbb T^d)^3\), with the weighted supremum norm, is complete; \(\mathcal X_C\) is closed and nonempty. Banach's theorem proves existence, uniqueness, and global geometric convergence. \(\square\)

## 5. Theorem B — convergence of discrete stationary states

Let \(S_hf\) denote sampling of a continuous function on \(V_h\), and let \(X_h^*\) be the unique fixed point of the finite-grid system with forcing \(u_h=S_hu\).

Assume \(u\in C^4(\mathbb T^d)\). Then the continuum fixed point has enough elliptic regularity for the resolvent consistency estimates below. There is a constant \(C\), independent of \(h\), such that for all sufficiently small \(h\),

\[
\boxed{
\|X_h^*-S_hX^*\|_{w,\infty}\le C h^2.
}
\]

Here the left side is the maximum over grid vertices, using the same weighted norm.

### Proof structure

**Step 1 — second-order consistency.** For every periodic \(f\in C^4\),
\[
\|L_hS_hf-S_h(-\Delta f)\|_\infty
\le C_dh^2\|f\|_{C^4}.
\]
This follows by applying the one-dimensional centered Taylor expansion in each coordinate; the odd terms cancel and the fourth derivatives bound the remainder.

**Step 2 — resolvent consistency for \(P_h\).** Let \(z=Pf\), so \((I-\sigma\Delta)z=f\). Then
\[
(I+\sigma L_h)S_hz=S_hf+\sigma(L_hS_hz-S_h(-\Delta z)).
\]
Since \(\|(I+\sigma L_h)^{-1}\|_\infty=1\),
\[
\|P_hS_hf-S_hPf\|_\infty
\le C\sigma h^2\|Pf\|_{C^4}.
\]

**Step 3 — metric resolvent consistency.** Let \(z=Rf\), so
\([I+\eta(-\alpha\Delta+m)]z=f\). The same residual argument and
\(\|R_h\|_\infty=1/(1+\eta m)\) yield
\[
\|R_hS_hf-S_hRf\|_\infty
\le C\eta\alpha h^2\|Rf\|_{C^4}.
\]

**Step 4 — one-step map consistency.** Apply Steps 2–3 to the smooth continuum fixed-point components and their nonlinear compositions. Since tanh is 1-Lipschitz, products and squares are bounded on the invariant domain, and the forcing is sampled exactly, there is a constant \(C_0\) with
\[
\|T_h(S_hX^*)-S_hT(X^*)\|_{w,\infty}\le C_0h^2.
\]
Because \(T(X^*)=X^*\), this is the one-step residual of the sampled continuum fixed point.

**Step 5 — transfer by uniform contraction.** The discrete map has the same contraction factor \(q<0.893\), independent of \(h\). Thus
\[
\begin{aligned}
\|X_h^*-S_hX^*\|_w
&=\|T_h(X_h^*)-S_hX^*\|_w\\
&\le q\|X_h^*-S_hX^*\|_w+C_0h^2.
\end{aligned}
\]
Rearranging gives
\[
\|X_h^*-S_hX^*\|_w
\le\frac{C_0}{1-q}h^2
<9.346\,C_0h^2.
\]
This proves Theorem B. \(\square\)

## 6. Explicit stationary continuum equations

At equilibrium,
\[
I^*=P\psi^*+\delta\tanh\psi^*,
\]
\[
(\alpha(-\Delta)+m)g^*
=\mu+\lambda(1+\kappa(\psi^*)^2),
\]
and
\[
\psi^*=\tanh(aP\psi^*+bI^*+c(g^*-1)+u).
\]

Equivalently,
\[
g^*=1+\lambda\kappa(\alpha(-\Delta)+m)^{-1}(\psi^*)^2.
\]

The continuum metric response is nonlocal and elliptically smoothed. It is a positive scalar field, not a Lorentzian metric tensor.

## 7. Important limitation: why this is not yet emergent spacetime

The limit space in this theorem is the flat torus chosen in advance. The construction recovers elliptic operators on that specified background; it does not make the background geometry emerge from the dynamics.

Moreover, a positive scalar \(g(x)>0\) cannot by itself encode Lorentzian signature. Multiplying a pre-existing Lorentzian metric by a positive scalar preserves its signature, but that assumes the Lorentzian metric in advance. A genuine emergent-relativity extension needs an independent tensor or causal-cone variable, a coordinate-covariant transformation law, and a proof that the limiting equations preserve the Lorentzian cone structure.

## 8. External mathematical context

Discrete-to-continuum convergence of lattice Laplacians and their resolvents is an established mathematical topic. For example, Mikami, Nakamura, and Tadano study generalized norm-resolvent convergence of graph/lattice Laplacians to elliptic continuum operators. The present theorem is a specialized periodic-grid proof using an explicit maximum-norm consistency estimate and the uniform contraction already proved for this model. See:
- Mikami, Nakamura, Tadano, *Continuum limits of Laplace operators on lattices*, arXiv:2307.08894.
- Tadano's 2023 seminar abstract on continuum limits for Laplace and elliptic operators on lattices.

The cited literature provides context, not a substitute for the proof above.
