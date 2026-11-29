# Smoothly graded irregular cycle: continuum convergence theorem

Date: 2026-11-30  
Status: analytic theorem for a concrete nonuniform graph sequence + numerical regression  
Depends on: \`THEORY_TSCO_CONTRACTIVE_CORE_V1.md\`, \`IRREGULAR_GRAPHS_AND_FIXED_POINT_TRANSFER_V1.md\`

## 1. Why this construction matters

This note gives an explicit sequence of irregular weighted graphs whose vertex coordinates are not equally spaced. Unlike a random graph experiment, the edge weights and vertex masses are derived from a smooth, nonuniform partition of the circle. The resulting graph Laplacian is a reversible finite-volume discretization of the continuum Laplacian.

The limiting circle is still specified in this theorem. Therefore this is a rigorous irregular-mesh continuum limit, not yet a theorem that the geometry itself emerges from graph dynamics.

## 2. Smoothly graded periodic mesh

Let
\[
F(s)=s+\frac{\varepsilon}{2\pi}\sin(2\pi s),
\qquad 0<\varepsilon<1,
\]
and for \(n\ge3\) set
\[
h=n^{-1},\qquad x_i=F(ih)\pmod 1,\quad i=0,\ldots,n-1.
\]
Since
\[
F'(s)=1+\varepsilon\cos(2\pi s)\ge1-\varepsilon>0,
\]
\(F\) is an orientation-preserving smooth diffeomorphism of the circle. The mesh is nonuniform unless \(\varepsilon=0\), but quasi-uniform:
\[
(1-\varepsilon)h\le\ell_i\le(1+\varepsilon)h,
\]
where
\[
\ell_i=x_{i+1}-x_i
\]
uses the periodic lift for the final edge.

Define dual vertex masses and edge conductances by
\[
\nu_i=\frac{\ell_{i-1}+\ell_i}{2},\qquad
c_{i,i+1}=c_{i+1,i}=\frac1{\ell_i}.
\]
Then \(\nu_i>0\), \(\sum_i\nu_i=1\), and the graph is connected and reversible.

The weighted graph Laplacian is
\[
(L_nf)_i=\frac1{\nu_i}
\left[
\frac{f_i-f_{i-1}}{\ell_{i-1}}
+\frac{f_i-f_{i+1}}{\ell_i}
\right].
\]
It is self-adjoint and nonnegative in \(\ell^2(V_n,\nu)\), and \(L_n\mathbf1=0\).

## 3. Theorem 1 — second-order consistency of the irregular graph Laplacian

Let \(S_nf=(f(x_i))_{i=0}^{n-1}\) be point sampling. For every periodic \(f\in C^4(\mathbb T)\), there is a constant \(C_F\), independent of \(n\), such that
\[
\boxed{
\|L_nS_nf-S_n(-f'')\|_\infty
\le C_Fh^2\|f\|_{C^4}.
}
\]

### Proof

Taylor expansion at \(x_i\) gives
\[
\frac{f_i-f_{i-1}}{\ell_{i-1}}
=f'(x_i)-\frac{\ell_{i-1}}2f''(x_i)
+\frac{\ell_{i-1}^2}{6}f'''(x_i)
-\frac{\ell_{i-1}^3}{24}f''''(x_i)+O(h^4),
\]
and
\[
\frac{f_i-f_{i+1}}{\ell_i}
=-f'(x_i)-\frac{\ell_i}2f''(x_i)
-\frac{\ell_i^2}{6}f'''(x_i)
-\frac{\ell_i^3}{24}f''''(x_i)+O(h^4).
\]
Adding and dividing by \(\nu_i=(\ell_{i-1}+\ell_i)/2\) yields
\[
(L_nS_nf)_i
=-f''(x_i)
+\frac{\ell_{i-1}-\ell_i}{3}f'''(x_i)
-\frac{\ell_{i-1}^3+\ell_i^3}
{12(\ell_{i-1}+\ell_i)}f''''(x_i)
+O(h^3).
\]
Because \(F\in C^\infty\) and its derivative is bounded above and below, adjacent edge lengths satisfy
\[
|\ell_{i-1}-\ell_i|\le C_Fh^2,
\qquad \ell_i\asymp h.
\]
Both displayed correction terms are therefore \(O(h^2)\), uniformly in \(i,n\). The Taylor remainder after division by \(\nu_i\asymp h\) is \(O(h^3)\). This proves the estimate. \(\square\)

## 4. Theorem 2 — second-order resolvent consistency

Define
\[
P_n=(I+\sigma L_n)^{-1},\qquad
R_n=[I+\eta(\alpha L_n+mI)]^{-1},
\]
and on the circle
\[
P=(I-\sigma\partial_x^2)^{-1},\qquad
R=[I+\eta(-\alpha\partial_x^2+m)]^{-1}.
\]

For sufficiently smooth \(f\), specifically whenever \(Pf,Rf\in C^4(\mathbb T)\), Theorem 1 and the maximum-norm stability of the positive resolvents give
\[
\boxed{
\|P_nS_nf-S_nPf\|_\infty
\le C\sigma h^2\|Pf\|_{C^4},
}
\]
\[
\boxed{
\|R_nS_nf-S_nRf\|_\infty
\le C\eta\alpha h^2\|Rf\|_{C^4}.
}
\]

### Proof

Let \(z=Pf\), so \(z-\sigma z''=f\). Then
\[
(I+\sigma L_n)S_nz-S_nf
=\sigma[L_nS_nz-S_n(-z'')].
\]
Apply \(P_n\), use \(\|P_n\|_{\infty\to\infty}=1\), and invoke Theorem 1. The \(R_n\) estimate follows identically from
\[
[I+\eta(\alpha L_n+mI)]R f=f
\]
and
\[
\|R_n\|_{\infty\to\infty}=(1+\eta m)^{-1}.
\]
\(\square\)

## 5. Theorem 3 — \(O(h^2)\) convergence of the TSCO fixed points

Use the same TSCO coefficients and nonlinearities as the contractive core. On each irregular graph, use \(P_n,R_n\) above and forcing \(u_n=S_nu\). Let \(X_n^*\) be its unique fixed point and \(X^*\) the unique continuum fixed point on \(\mathbb T\).

Assume the continuum fixed-point profiles have the regularity needed for Theorem 2 when applied to
\[
\psi^*,\quad g^*,\quad
h^*=1+\frac{\lambda\kappa}{m}(\psi^*)^2,
\]
and that the corresponding resolvent outputs have bounded \(C^4\) norms. Then there exists \(C_{\rm TSCO}\), independent of \(n\), such that
\[
\boxed{
\|X_n^*-S_nX^*\|_{w,\infty}
\le C_{\rm TSCO}h^2.
}
\]

### Proof

Point sampling commutes exactly with the pointwise operations used here:
\[
S_n(\tanh f)=\tanh(S_nf),\qquad
S_n(f^2)=(S_nf)^2,\qquad S_n\mathbf1=\mathbf1.
\]
Thus the only one-step consistency errors arise from \(P_n\) and \(R_n\). By Theorem 2, each is \(O(h^2)\) on the specified smooth fixed-point profiles. The tanh map is 1-Lipschitz. Therefore the one-step defect satisfies
\[
\varepsilon_n=
\|T_n(S_nX^*)-S_n(TX^*)\|_{w,\infty}
\le C_0h^2.
\]
Both finite and continuum maps have contraction factor \(q<0.893\). The fixed-point transfer theorem gives
\[
\|X_n^*-S_nX^*\|_{w,\infty}
\le\frac{C_0}{1-q}h^2
<9.346C_0h^2.
\]
This proves the assertion. \(\square\)

The regularity hypothesis is explicit. A complete regularity theorem for the nonlinear fixed point is a separate technical task; no unstated smoothness is being assumed.

## 6. Manufactured-solution regression

Choose
\[
\psi^*(x)=0.25+0.12\cos(2\pi x).
\]
The continuum memory and metric are evaluated analytically by Fourier modes:
\[
I^*=P\psi^*+0.1\tanh\psi^*,
\]
\[
g^*=1+0.02(-0.2\partial_x^2+1.2)^{-1}(\psi^*)^2.
\]
The forcing is manufactured from the stationary field equation:
\[
u=\operatorname{arctanh}(\psi^*)-0.2P\psi^*
-0.05I^*-0.02(g^*-1).
\]
This makes the stated profile an exact continuum fixed point.

For \(\varepsilon=0.35\), the irregular graph system was solved by iteration on successively refined meshes. The weighted maximum error was:

| Vertices \(n\) | Error |
|---:|---:|
| 16 | \(3.2374056762\cdot10^{-4}\) |
| 32 | \(8.1382500639\cdot10^{-5}\) |
| 64 | \(2.0373682114\cdot10^{-5}\) |
| 128 | \(5.0951756004\cdot10^{-6}\) |
| 256 | \(1.2739035378\cdot10^{-6}\) |

Successive error ratios are approximately \(3.978\), \(3.995\), \(3.998\), consistent with second-order convergence. These values are numerical evidence, not a substitute for Theorems 1–3.

## 7. What is now genuinely established

1. The graph is nonuniform: its edge lengths vary with \(i\).
2. Vertex masses and edge conductances are derived from that irregular geometry.
3. The weighted graph Laplacian is reversible and Markovian.
4. Its pointwise consistency with the circle Laplacian is second order.
5. The two resolvents inherit second-order consistency on smooth profiles.
6. The uniform TSCO contraction transfers that consistency to stationary states.

The target circle is still specified through \(F\). This result does not yet show that TSCO selects \(F\), a topology, or a metric from internal dynamics.

## 8. Next theorem gate

The next genuinely new step is to remove the known coordinate map \(F\). One possible route is to define graph-internal edge lengths and vertex masses through a variational principle, then prove compactness and identify every subsequential limit. Uniqueness of the limiting geometry would require an additional selection principle; it does not follow from contraction of the field dynamics alone.
