# Relative-form resolvent stability and a nontrivial coupled field–geometry contraction

Date: 2026-11-30

## 1. Why this is a stronger result

The earlier small-gain note bounded the matrix difference \(L_\ell-L_k\) in an unweighted matrix norm. That estimate introduced a factor \(\delta^{-3}\), where \(\delta\) is a lower bound on every edge length. It was mathematically valid but far too pessimistic.

This note compares the **Dirichlet forms** instead. On a one-dimensional metric cycle, the comparison is uniform in the number of vertices and does not require a positive lower edge-length floor. A discrete one-dimensional Sobolev estimate then upgrades the resolvent bound to the supremum norm needed by the field dynamics.

A second improvement is to set the smoothing parameter \(\tau=0\) in the variational metric functional. In this separable case, its KKT equations give a dimension-independent logarithmic sensitivity estimate. This yields an actual coupled contraction for an explicit, nonzero field-to-geometry coupling.

This is a finite-cycle theorem. The cycle topology is still prescribed.

## 2. Metric cycle, mass and energy forms

Let \(n\ge3\), \(\ell_i>0\), and \(\sum_i\ell_i=1\). Define
\[
\nu_i(\ell)=\frac{\ell_{i-1}+\ell_i}{2},
\qquad
m_\ell(f,v)=\sum_i\nu_i(\ell)f_iv_i,
\]
and the symmetric Dirichlet form
\[
\mathcal E_\ell(f,v)
=\sum_i\frac{(f_{i+1}-f_i)(v_{i+1}-v_i)}{\ell_i}.
\]
The associated weighted Laplacian satisfies
\[
m_\ell(f,L_\ell v)=\mathcal E_\ell(f,v).
\]
Also \(\sum_i\nu_i=1\).

For two metrics \(\ell,k\), assume a relative edge comparison
\[
1-\rho\le\frac{\ell_i}{k_i}\le1+\rho,
\qquad 0\le\rho\le\frac12.
\tag{1}
\]
Because vertex masses are averages of adjacent edge lengths, the same comparison holds for vertex masses:
\[
(1-\rho)\nu_i(k)\le\nu_i(\ell)\le(1+\rho)\nu_i(k).
\tag{2}
\]
The energy forms obey
\[
|\mathcal E_\ell(f,v)-\mathcal E_k(f,v)|
\le\frac{\rho}{1-\rho}
\mathcal E_k(f,f)^{1/2}\mathcal E_k(v,v)^{1/2}.
\tag{3}
\]

## 3. Theorem 1 — relative-form resolvent perturbation

For \(A\ge1\), \(s>0\), define \(S_\ell^{A,s}f=u\) as the unique solution of
\[
A m_\ell(u,v)+s\mathcal E_\ell(u,v)=m_\ell(f,v)
\quad\text{for every }v.
\tag{4}
\]
Let
\[
C(\rho)=\rho\left[
\sqrt{\frac{1+\rho}{1-\rho}}
+\frac{1+\rho}{1-\rho}+1
\right].
\tag{5}
\]

**Theorem 1.** Under (1), for every vector \(f\),
\[
\boxed{
\|S_\ell^{A,s}f-S_k^{A,s}f\|_{a_k}
\le C(\rho)\|f\|_{m_k},
}
\tag{6}
\]
where
\[
\|v\|_{a_k}^2=A\|v\|_{m_k}^2+s\mathcal E_k(v,v).
\]

The constant is independent of \(n\), the minimum edge length, \(A\), and \(s\).

### Proof

Write \(u=S_\ell^{A,s}f\), \(z=S_k^{A,s}f\). Coercivity and (4) give
\[
A\|u\|_{m_\ell}^2+s\mathcal E_\ell(u,u)
=m_\ell(f,u)
\le\|f\|_{m_\ell}\|u\|_{m_\ell}.
\]
Consequently
\[
\|u\|_{m_\ell}\le A^{-1}\|f\|_{m_\ell},
\qquad
\sqrt{s\mathcal E_\ell(u,u)}
\le A^{-1/2}\|f\|_{m_\ell}.
\tag{7}
\]
Using (2), (3), and \(\|f\|_{m_\ell}\le\sqrt{1+\rho}\|f\|_{m_k}\), we obtain
\[
\|u\|_{m_k}
\le A^{-1}\sqrt{\frac{1+\rho}{1-\rho}}\|f\|_{m_k},
\]
and
\[
\sqrt{s\mathcal E_k(u,u)}
\le A^{-1/2}(1+\rho)\|f\|_{m_k}.
\tag{8}
\]

Subtract the variational equations for \(u\) and \(z\):
\[
\begin{aligned}
&A m_k(u-z,v)+s\mathcal E_k(u-z,v)\\
&=A(m_k-m_\ell)(u,v)
+s(\mathcal E_k-\mathcal E_\ell)(u,v)
+(m_\ell-m_k)(f,v).
\end{aligned}
\]
The three terms on the right are bounded, respectively, by
\[
\rho\sqrt{\frac{1+\rho}{1-\rho}}\|f\|_{m_k}\|v\|_{a_k},
\]
\[
\rho\frac{1+\rho}{1-\rho}\|f\|_{m_k}\|v\|_{a_k},
\]
and
\[
\rho\|f\|_{m_k}\|v\|_{a_k}.
\]
Taking \(v=u-z\) and dividing by \(\|u-z\|_{a_k}\) proves (6). \(\square\)

For \(0\le\rho\le1/2\),
\[
C(\rho)\le6\rho,
\tag{9}
\]
because the bracket in (5) is at most \(\sqrt3+3+1<6\).

## 4. Corollary — supremum-norm resolvent stability on a metric cycle

Interpolate a vertex vector \(v\) linearly along each edge of the unit-length metric circle. Its continuous interpolation \(\widetilde v\) satisfies
\[
\int_{\mathbb S^1}|\widetilde v|^2\,dx
\le\sum_i\frac{\ell_{i-1}+\ell_i}{2}v_i^2
=\|v\|_{m_\ell}^2,
\]
and
\[
\int_{\mathbb S^1}|\widetilde v'|^2\,dx
=\mathcal E_\ell(v,v).
\]
For every periodic absolutely continuous function on a circle of length one,
\[
\|\widetilde v\|_\infty
\le\|\widetilde v\|_{L^2}+\|\widetilde v'\|_{L^2}.
\]
Therefore
\[
\|v\|_\infty
\le\|v\|_{m_\ell}+\mathcal E_\ell(v,v)^{1/2}.
\tag{10}
\]

Combining (6) and (10), for \(A\ge1\),
\[
\boxed{
\|S_\ell^{A,s}f-S_k^{A,s}f\|_\infty
\le\left(1+s^{-1/2}\right)C(\rho)\|f\|_{m_k}.
}
\tag{11}
\]
Since the vertex masses sum to one, \(\|f\|_{m_k}\le\|f\|_\infty\).

Apply (11) to
\[
P_\ell=(I+\sigma L_\ell)^{-1}
\quad(A=1,s=\sigma),
\]
and
\[
R_\ell=[I+\eta(\alpha L_\ell+mI)]^{-1}
\quad(A=1+\eta m,s=\eta\alpha).
\]
For the parameters \(\sigma=0.3\), \(\eta=0.1\), \(\alpha=0.2\), \(m=1.2\), define
\[
H_P=1+\sigma^{-1/2}<2.826,
\qquad
H_R=1+(\eta\alpha)^{-1/2}<8.072.
\tag{12}
\]

## 5. Theorem 2 — dimension-independent logarithmic sensitivity of the separable metric optimizer

Now set \(\tau=0\) in the variational functional and use
\[
q_i(\psi)=q_0+\chi(\psi_{i+1}-\psi_i)^2,
\qquad q_0>0,\quad\chi\ge0.
\]
The objective is
\[
G(\ell;\psi)
=\sum_i\frac{q_i(\psi)}{2\ell_i}
-\theta\sum_i\log(n\ell_i),
\quad \ell_i>0,\quad\sum_i\ell_i=1.
\tag{13}
\]
It has the unique positive minimizer already established in the variational-selection note.

**Theorem 2.** Let \(M(\psi)\) denote this minimizer. Then, for all \(\psi,\phi\in[-1,1]^n\),
\[
\boxed{
\|\log M(\psi)-\log M(\phi)\|_\infty
\le\frac{12\chi}{q_0}\|\psi-\phi\|_\infty.
}
\tag{14}
\]
The bound is independent of \(n\), \(\theta\), and the minimum edge length.

### Proof

At the minimizer, the KKT equations are
\[
\Lambda=\frac{q_i}{2\ell_i^2}+\frac{\theta}{\ell_i},
\qquad \sum_i\ell_i=1.
\tag{15}
\]
Along a differentiable path of positive edge loads, put
\[
z_i=d\log q_i,\quad y_i=d\log\ell_i,
\]
and define
\[
p_i=\frac{q_i/(2\ell_i^2)}
{2q_i/(2\ell_i^2)+\theta/\ell_i},
\qquad
r_i=\frac{q_i/(2\ell_i^2)+\theta/\ell_i}
{2q_i/(2\ell_i^2)+\theta/\ell_i}.
\]
Then \(0<p_i\le1/2\), \(1/2\le r_i<1\), and differentiating (15) gives
\[
y_i=p_i z_i-r_i\,d\log\Lambda.
\]
Differentiating the normalization \(\sum_i\ell_i=1\) yields
\[
d\log\Lambda
=\frac{\sum_i\ell_i p_i z_i}{\sum_i\ell_i r_i}.
\]
Hence
\[
|d\log\Lambda|
\le\|z\|_\infty,
\qquad
\|y\|_\infty\le\frac32\|z\|_\infty.
\tag{16}
\]

Finally,
\[
|q_i(\psi)-q_i(\phi)|
\le8\chi\|\psi-\phi\|_\infty,
\]
because each edge difference is at most twice the vertex supremum difference and \(|D\psi_i+D\phi_i|\le4\). Since \(q_i\ge q_0\),
\[
\|\log q(\psi)-\log q(\phi)\|_\infty
\le\frac{8\chi}{q_0}\|\psi-\phi\|_\infty.
\]
Integrating (16) along the straight path between the two positive load vectors proves (14). \(\square\)

## 6. Theorem 3 — coupled field–geometry contraction at explicit nonzero coupling

For each metric \(\ell\), define the TSCO field map \(T_\ell\) using the same equations and scalar parameters as the contractive-core note, but with \(P_\ell\) and \(R_\ell\). The Markov and resolvent properties imply that the original weighted supremum-norm comparison matrix is unchanged. Thus
\[
\|T_\ell(X)-T_\ell(Y)\|_w\le q\|X-Y\|_w,
\qquad q<0.893,
\tag{17}
\]
uniformly over all positive normalized cycle metrics.

For a fixed state \(X=(\psi,I,g)\), compare \(T_\ell(X)\) and \(T_k(X)\). By (11), (12), and the invariant bounds \(\|\psi\|_\infty\le1\), \(\|g\|_\infty\le1.2\), and
\[
\|h(\psi)\|_\infty
\le h_{\max}=1+\frac{\lambda\kappa}{m}
=1.016\overline6,
\]
we have
\[
\|T_\ell(X)-T_k(X)\|_w
\le A_* C(\rho),
\]
where
\[
A_*=
\max\left\{
aH_P,\frac{(1-r)H_P}{2.3661},\frac{H_R(1.2+\eta m h_{\max})}{28.7339}
\right\}
<0.566.
\tag{18}
\]

Let
\[
d(\ell,k)=\|\log\ell-\log k\|_\infty.
\]
If \(d\le\log(1.5)\), then (1) holds with \(\rho=e^d-1\le1/2\), and
\[
e^d-1\le1.24d.
\]
Equations (9) and (18) imply
\[
\|T_\ell(X)-T_k(X)\|_w
\le4.22d.
\]
If \(d>\log(1.5)\), both field outputs lie in the invariant box, whose diameter in \(\|\cdot\|_w\) is at most 2. Since \(2/d<4.94<5), the two cases combine into the global estimate
\[
\boxed{
\|T_\ell(X)-T_k(Y)\|_w
\le q\|X-Y\|_w+5d(\ell,k).
}
\tag{19}
\]

Define the joint update
\[
F(X,\ell)=\big(T_\ell(X),M(\psi)\big).
\tag{20}
\]

**Theorem 3.** If
\[
\boxed{
\frac{60\chi}{q_0}<1-q,
}
\tag{21}
\]
then \(F\) is a strict contraction in a suitable product metric. It has one and only one fixed point in
\[
\mathcal X\times\Delta_n^\circ,
\]
and every initial state in this set converges geometrically to it.

**Proof.** For two product states let
\[
x=\|X-Y\|_w,\qquad d=\|\log\ell-\log k\|_\infty.
\]
Equations (14) and (19) give
\[
x^+\le qx+5d,
\qquad
d^+\le\frac{12\chi}{q_0}x.
\]
For \(\beta>0\), define
\[
\|(X,\ell)\|_\beta
=\max\{\|X\|_w,\beta\|\log\ell\|_\infty\}
\]
as the corresponding translation-invariant product distance. Its Lipschitz factor is bounded by
\[
Q_\beta=
\max\left\{q+\frac5\beta,\frac{12\beta\chi}{q_0}\right\}.
\]
Condition (21) is exactly what guarantees a nonempty interval
\[
\frac5{1-q}<\beta<\frac{q_0}{12\chi}.
\]
Choose any \(\beta\) in this interval. Then \(Q_\beta<1\).

The state box is complete. The open simplex is also complete in the logarithmic metric: a Cauchy sequence has each \(\log\ell_i\) Cauchy in \(\mathbb R\), hence each limiting length is strictly positive; continuity preserves the unit-sum constraint. Their product is complete. Banach's theorem proves the result. \(\square\)

### Explicit parameter instance

The old field-core estimate gives \(1-q>0.107\). Choose
\[
q_0=1000,\quad \chi=1,\quad \theta=0.05,\quad\tau=0.
\]
Then
\[
\frac{60\chi}{q_0}=0.06<0.107<1-q.
\]
Thus the coupled map is rigorously contractive with a nonzero field-to-geometry coupling. Taking the conservative value \(q=0.893\), the balancing weight is approximately \(\beta=79.65\), and the product contraction factor is bounded by
\[
Q_\beta<0.956.
\]

The selected geometry is not exactly uniform for a nonconstant field, but with \(q_0=1000\) and \(\chi=1\) its response is deliberately weak: \(q_i\) varies by at most 0.4% relative to the baseline. This is a real but weakly coupled mathematical example, not evidence for a strong physical metric response.

## 7. What is proved and what remains open

**Proved in this note:**
1. Relative comparison of metric-cycle mass and Dirichlet forms.
2. A resolvent perturbation bound independent of graph size and minimum edge length.
3. A one-dimensional supremum-norm resolvent bound.
4. A dimension-independent logarithmic sensitivity bound for the separable variational optimizer.
5. A joint Banach contraction for the field and internally selected edge lengths under the explicit small-gain condition (21).
6. An explicit nonzero-coupling parameter instance \((q_0,\chi)=(1000,1)\).

**Not proved:**
- joint contraction for the previous default \(q_0=10^{-3}\), \(\chi=1\);
- a useful strongly nonuniform metric response;
- a coupled continuum limit as \(n\to\infty\);
- topology selection or a dynamical law for changing graph connectivity;
- an emergent manifold, Lorentzian signature, Einstein equations, or quantum theory.

The large baseline \(q_0\) makes the proven example conservative and weakly coupled. The next challenge is to sharpen the field-to-metric sensitivity or alter the variational coupling in a mathematically justified way without losing convexity.

## 8. Literature context

The use of closed quadratic forms to compare graph Laplacians and their resolvents is standard in spectral theory on metric graphs. See:
- Pavel Kurasov, *Quadratic Forms and Spectral Estimates*, in **Spectral Geometry of Graphs**, Springer (2023), which develops form methods for self-adjoint graph operators: https://link.springer.com/chapter/10.1007/978-3-662-67872-5_11
- Olaf Post, *Approximations of Metric Graphs by Thick Graphs and Their Laplacians*, **Symmetry** 11 (2019), 369, which uses identification operators to compare resolvents on varying graph-like spaces: https://doi.org/10.3390/sym11030369

These references support the operator-theoretic method, not the specific TSCO coupling functional or its interpretation.
