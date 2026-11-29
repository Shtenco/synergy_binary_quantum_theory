# Repaired TSCO: finite-graph existence and uniqueness theorem

Status: **PROVED under explicit replacement hypotheses; original article theorem remains unproved as stated.**

This document does not claim that the article's under-specified operator has been proved. It gives a precise finite-graph TSCO equilibrium construction retaining local propagation, nonlocal coupling, finite-memory state, and a variational/meta term, and proves existence, uniqueness, and a computable convergence bound. It also states exactly what must be added before this theorem can be identified with the article's original TSCO.

## 1. State space and graph operators

Let G=(V,E) be a finite directed graph with N vertices. A vertex carries a spinor in C^2. Let
H_0 = direct_sum_{v in V} C^2 ~= C^(2N)
with its standard Hilbert norm.

Choose bounded finite-graph operators:
- L: H_0 -> H_0, the local edge propagation operator;
- Q: H_0 -> H_0, the nonlocal shortcut operator;
- R_j: H_0 -> H_0, j=1,...,m, the finite-memory channels.

The memory is not treated as an instantaneous function of the current field. It is included in the state:
H = H_0 direct_sum H_0^m.
An element is X=(psi,h_1,...,h_m). A finite-memory realization is encoded by a single bounded block operator C:H->H. For example, a causal shift register has
h_1(next)=psi, h_j(next)=h_{j-1}; a stable kernel is represented by a weighted sum of these channels. This is an exact finite-dimensional realization for finite-support kernels. Infinite-memory kernels require a separate weighted sequence-space argument and are not silently covered here.

Let f in H be a fixed source/boundary datum. Let Phi:H->(-infinity,+infinity] be proper, lower-semicontinuous, and mu-strongly convex for some mu>0. Strong convexity means
Phi(y) >= Phi(x) + Re<g,y-x> + (mu/2)||y-x||^2
for every g in partial Phi(x).

The variational/meta contribution is represented by the subdifferential partial Phi. If Phi is differentiable, this is grad Phi. This makes the variational term unambiguous and allows nonsmooth convex energies.

## 2. Repaired TSCO definition

For gamma>0 define
T(X) = prox_{gamma Phi}(C X + f),
where
prox_{gamma Phi}(z) = argmin_Y { Phi(Y) + ||Y-z||^2/(2 gamma) }.

The minimizer exists and is unique because Phi is proper, lower-semicontinuous, and strongly convex. Thus T is a well-defined self-map H->H.

This is an implicit/relaxed TSCO equilibrium operator. It is not the raw explicit expression L+Q+memory-eta grad(M) printed in the article. The proximal step is the mathematically necessary regularization that makes the claimed uniqueness theorem true under the hypotheses below.

## 3. Lemma: strong-convexity contraction of the proximal map

For all z,w in H,
||prox_{gamma Phi}(z)-prox_{gamma Phi}(w)||
<= (1/(1+gamma mu)) ||z-w||.

Proof. Put x=prox(z), y=prox(w). The optimality conditions are
(z-x)/gamma in partial Phi(x),
(w-y)/gamma in partial Phi(y).
Strong monotonicity of partial Phi gives
Re<[(z-x)-(w-y)]/gamma, x-y> >= mu ||x-y||^2.
Rearranging and applying Cauchy-Schwarz:
Re<z-w,x-y> >= (1+gamma mu)||x-y||^2.
Hence ||x-y|| <= ||z-w||/(1+gamma mu). QED.

## 4. Theorem: existence, uniqueness, and convergence

Assume C is bounded and
q := ||C||/(1+gamma mu) < 1.
Then T is a contraction with constant at most q. Consequently:
1. There exists exactly one X_* in H with X_*=T(X_*).
2. For every initial X_0, Picard iteration X_{n+1}=T(X_n) converges to X_*.
3. The error satisfies
||X_n-X_*|| <= q^n ||X_0-X_*||.
4. The a-posteriori bound is
||X_n-X_*|| <= q/(1-q) ||X_n-X_{n-1}||.
5. The fixed point depends continuously on f. For two sources f,g,
||X_*(f)-X_*(g)|| <= ||f-g||/(1+gamma mu-||C||).

Proof. By the proximal lemma,
||T(X)-T(Y)|| <= ||C(X-Y)||/(1+gamma mu) <= q||X-Y||.
The augmented state H is finite-dimensional and therefore complete. Banach's fixed-point theorem gives (1)-(4). For (5), compare the two fixed-point equations, use the proximal lemma and rearrange:
(1-q)||X_*(f)-X_*(g)|| <= ||f-g||/(1+gamma mu).
This is the displayed bound. QED.

The condition is sufficient, not necessary. It is directly checkable from a matrix norm bound and a lower bound on the strong-convexity modulus.

## 5. How to verify the operator bound from graph data

Write C in blocks for local, shortcut, and memory channels. A conservative bound is
||C||_2 <= ||C||_F = sqrt(sum_{i,j}|C_ij|^2).
A sharper bound is sqrt(||C||_1 ||C||_infinity). For a nonnegative weighted adjacency block W, the latter can be bounded by the maximum weighted row sum and maximum weighted column sum. The proof must use the actual normalized edge weights and the actual finite graph; the degree K alone is not a norm bound.

For a finite-memory kernel k_0,...,k_m, the induced convolution block must be included in C and its norm measured on the augmented state. A summable scalar kernel bound such as sum_j |k_j| is an upper bound for the scalar convolution on l2, but the full graph/spinor block weights must also be included.

## 6. Unitary dynamics: a necessary separation

If U is unitary on a Hilbert space, then
||U x-U y||=||x-y||.
Therefore a nontrivial unitary map cannot be a strict contraction in that same norm. It is mathematically inconsistent to claim both (i) that the exact TSCO update is unitary and (ii) that its derivative has norm strictly below one in the same Hilbert norm.

The repaired theorem avoids this contradiction by distinguishing:
- the physical one-step propagation U, which may be unitary after a Hermitian Hamiltonian and compatible link pairing are specified; and
- the equilibrium solver T, which is a proximal/relaxed map and is contractive.

Uniqueness of an equilibrium does not imply dissipative physical time evolution. Conversely, unitary time evolution does not by itself select a unique stationary state.

## 7. Conditions required to recover the article's displayed operator

The article's displayed formula can be identified with this theorem only after all of the following are supplied:
1. An explicit finite graph, orientation, spinor inner product, and adjoint relation for reverse edges.
2. Explicit numerical matrices for local and shortcut channels, including normalization and boundary conditions.
3. A finite-memory realization or a rigorously specified weighted history space and bounded causal convolution.
4. An explicit functional M and proof that the chosen Phi is mu-strongly convex on the stated domain.
5. A proximal/implicit update (or another independently proved fixed-point theorem) and a verified inequality ||C|| < 1+gamma mu.
6. A proof that the chosen norm and gauge quotient are physically appropriate.
7. A separate proof of discrete continuity, continuum convergence, metric nondegeneracy, and Lorentzian signature.

Without these, the original article's existence/uniqueness/stability statement is **not established**. This document proves the repaired finite-N theorem, not the full emergent-universe claim.

## 8. Exact finite-graph facts that remain valid

For a connected finite graph Laplacian with eigenvalues 0=lambda_0<lambda_1<=...<=lambda_(N-1):
- zeta_Delta(0)=N-1 for zeta_Delta(s)=sum_{i=1}^{N-1} lambda_i^(-s);
- -zeta_Delta'(0)=log det'(Delta)=log(N tau(G)), where tau(G) is the spanning-tree count;
- K(t)=Tr exp(-t Delta) and K(0)=N.

These exact identities do not yield the article's claimed exponent ln N_zeta=K^(3/2+zeta(2)).

## 9. Verdict

- Repaired finite-graph proximal TSCO: **THEOREM PROVED** under the listed hypotheses.
- Unique fixed point of the raw article operator as printed: **NOT PROVED**.
- Global stability of article's raw update: **NOT PROVED**.
- Unitary physical evolution and contractive equilibrium solver: **compatible only as distinct maps**.
- Emergent Lorentzian spacetime and particle spectrum: **not implied by this fixed-point theorem**.
